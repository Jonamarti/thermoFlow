import test from "node:test";
import assert from "node:assert/strict";
import { scenarioBuildingKey } from "../../dist/packages/domain/src/index.js";
import {
  restrictFixedApertureFields,
  restrictFixedMultiApertureFields,
} from "../../dist/packages/experiments/src/index.js";
import {
  createFixedApertureMacGrid,
  createFixedMultiApertureMacGrid,
} from "../../dist/packages/mesh/src/index.js";

const axes = ["x", "y", "z"];
const plans = [
  ["low", "x:0:0:1000", 0, 0],
  ["high-a", "x:2000:0:1000", 0, 0.5],
  ["high-b", "x:2000:0:1000", 0, 1],
  ["side", "y:0:0:2000", 1.5, 1],
];

function fixture(h, active = plans.map((p) => p[0])) {
  const building = {
    schemaVersion: 1,
    id: "multi-restriction",
    heightM: 2,
    rooms: [{ id: "room", xM: 0, yM: 0, widthM: 2, depthM: 1 }],
    openings: plans.map(([id, wallId, offsetM, sillM]) => ({
      id,
      wallId,
      kind: "window",
      offsetM,
      widthM: 0.5,
      sillM,
      heightM: 0.5,
      operation: "casement",
      hinge: "start",
      swing: "positive",
      shutter: false,
    })),
  };
  const scenario = {
    schemaVersion: 1,
    buildingId: building.id,
    buildingKey: scenarioBuildingKey(building),
    roomTemperatures: [{ roomId: "room", temperatureK: 305 }],
    exteriorTemperatureK: 300,
    openingStates: plans.map(([id]) => ({
      openingId: id,
      mode: active.includes(id) ? "casement" : "closed",
      angleRad: active.includes(id) ? Math.PI / 2 : 0,
      shutter: null,
    })),
    mesh: { cellSizeM: h },
    time: { durationS: 0.5, maxStepS: 1 / 64 },
  };
  return { building, scenario, grid: createFixedMultiApertureMacGrid(building, scenario) };
}

function linear([x, y, z]) {
  return 2 * x - 3 * y + 4 * z;
}

function field(g) {
  return {
    temperatureK: Float64Array.from(
      { length: g.cellCount },
      (_, i) => 300 + linear(g.cellCenterM(i)),
    ),
    velocity: Object.fromEntries(
      axes.map((axis, a) => [
        axis,
        Float64Array.from({ length: g.faceCounts[axis] }, (_, i) => {
          const face = g.faceInfo(axis, i);
          return face.boundary === "solid" ? 0 : (a + 1) * linear(face.centerM);
        }),
      ]),
    ),
  };
}

// Independent geometric integration over the four explicit physical rectangles.
function fluxes(g, data) {
  const result = plans.map(() => ({ net: 0, inward: 0, outward: 0 }));
  for (const [normal, axis] of axes.entries()) {
    for (let i = 0; i < g.faceCounts[axis]; i++) {
      const face = g.faceInfo(axis, i);
      if (face.boundary !== "aperture") continue;
      const [x, y, z] = face.centerM;
      let j;
      if (axis === "x" && x === 0 && y < 0.5 && z < 0.5) j = 0;
      else if (axis === "x" && x === 2 && y < 0.5 && z >= 0.5 && z < 1) j = 1;
      else if (axis === "x" && x === 2 && y < 0.5 && z >= 1 && z < 1.5) j = 2;
      else if (axis === "y" && y === 0 && x >= 1.5 && z >= 1 && z < 1.5) j = 3;
      else assert.fail("Unexpected aperture face");
      const sign = face.centerM[normal] === 0 ? -1 : 1;
      const q = sign * face.areaM2 * data.velocity[axis][i];
      result[j].net += q;
      result[j].inward += Math.max(0, -q);
      result[j].outward += Math.max(0, q);
    }
  }
  return result;
}

test("nested multi-opening restriction preserves linear means and every signed opening flux", () => {
  const coarse = fixture(0.5).grid;
  const middle = fixture(0.25).grid;
  const fine = fixture(0.125).grid;
  assert.deepEqual(coarse.shape, [4, 2, 4]);
  assert.deepEqual(fine.shape, [16, 8, 16]);
  assert.equal(coarse.apertureFaceCount, 4);
  assert.equal(fine.apertureFaceCount, 64);
  const source = field(fine);
  const result = restrictFixedMultiApertureFields(coarse, fine, source);
  assert.deepEqual(result, field(coarse));
  const intermediate = restrictFixedMultiApertureFields(middle, fine, source);
  assert.deepEqual(intermediate, field(middle));
  assert.deepEqual(restrictFixedMultiApertureFields(coarse, middle, intermediate), result);
  const exactFlux = [
    -0.25 * linear([0, 0.25, 0.25]),
    0.25 * linear([2, 0.25, 0.75]),
    0.25 * linear([2, 0.25, 1.25]),
    -0.5 * linear([1.75, 0, 1.25]),
  ];
  for (const [g, f] of [
    [coarse, result],
    [middle, intermediate],
    [fine, source],
  ]) {
    assert.deepEqual(
      fluxes(g, f).map((v) => v.net),
      exactFlux,
    );
    assert.equal(
      g.cellVolumeM3 * f.temperatureK.reduce((sum, t) => sum + t, 0),
      4 * (300 + linear([1, 0.5, 1])),
    );
  }
  const copy = restrictFixedMultiApertureFields(fine, fine, source);
  assert.deepEqual(copy, source);
  assert.notEqual(copy.temperatureK, source.temperatureK);
  assert.notEqual(copy.velocity.x, source.velocity.x);
  result.temperatureK.fill(0);
  result.velocity.x.fill(0);
  assert.deepEqual(source, field(fine));
});

test("signed flux is conservative but unresolved opposite subfaces cancel on coarse support", () => {
  const coarse = fixture(0.5).grid;
  const fine = fixture(0.25).grid;
  const source = field(fine);
  for (const axis of axes) {
    source.velocity[axis].fill(0);
    for (let i = 0; i < fine.faceCounts[axis]; i++) {
      const face = fine.faceInfo(axis, i);
      if (face.boundary === "aperture") {
        source.velocity[axis][i] = face.coordinates[2] % 2 === 0 ? 2 : -2;
      }
    }
  }
  const result = restrictFixedMultiApertureFields(coarse, fine, source);
  for (const f of fluxes(fine, source)) {
    assert.deepEqual(f, { net: 0, inward: 0.25, outward: 0.25 });
  }
  for (const f of fluxes(coarse, result)) {
    assert.deepEqual(f, { net: 0, inward: 0, outward: 0 });
  }
});

test("restriction rejects different active owners, nonnested grids and invalid fields", () => {
  const coarse = fixture(0.5, ["high-a", "high-b"]).grid;
  const fine = fixture(0.25, ["high-a", "high-b"]).grid;
  const other = fixture(0.25, ["low", "side"]).grid;
  assert.equal(coarse.buildingKey, other.buildingKey);
  assert.throws(
    () => restrictFixedMultiApertureFields(coarse, other, field(other)),
    /identical geometry and aperture ownership/,
  );
  assert.throws(() => restrictFixedMultiApertureFields(fine, coarse, field(coarse)), /nested/);
  const source = field(fine);
  assert.throws(() =>
    restrictFixedMultiApertureFields(coarse, fine, {
      ...source,
      temperatureK: new Float64Array(1),
    }),
  );
  source.temperatureK[0] = NaN;
  assert.throws(() => restrictFixedMultiApertureFields(coarse, fine, source), /Nonfinite/);
  source.temperatureK[0] = 300;
  source.velocity.z[0] = 1;
  assert.throws(() => restrictFixedMultiApertureFields(coarse, fine, source), /solid normals/);
});

test("one active opening has exact singular and plural restriction parity", () => {
  const coarse = fixture(0.5, ["high-a"]);
  const fine = fixture(0.125, ["high-a"]);
  const oldCoarse = createFixedApertureMacGrid(coarse.building, coarse.scenario);
  const oldFine = createFixedApertureMacGrid(fine.building, fine.scenario);
  const source = field(fine.grid);
  assert.deepEqual(
    restrictFixedMultiApertureFields(coarse.grid, fine.grid, source),
    restrictFixedApertureFields(oldCoarse, oldFine, source),
  );
});
