import test from "node:test";
import assert from "node:assert/strict";
import { scenarioBuildingKey } from "../../dist/packages/domain/src/index.js";
import {
  restrictFixedApertureFields,
  runFixedApertureRefinement,
} from "../../dist/packages/experiments/src/index.js";
import { FixedApertureConvectionSimulation } from "../../dist/packages/simulation/src/index.js";

const axes = ["x", "y", "z"];

function grid(h, wall = "x:2000:0:1000") {
  const building = {
    schemaVersion: 1,
    id: "restriction-test",
    heightM: 2,
    rooms: [{ id: "room", xM: 0, yM: 0, widthM: 2, depthM: 1 }],
    openings: [
      {
        id: "window",
        wallId: wall,
        kind: "window",
        offsetM: 0,
        widthM: 0.5,
        sillM: 0.5,
        heightM: 1,
        operation: "casement",
        hinge: "start",
        swing: "positive",
        shutter: false,
      },
    ],
  };
  const scenario = {
    schemaVersion: 1,
    buildingId: building.id,
    buildingKey: scenarioBuildingKey(building),
    roomTemperatures: [{ roomId: "room", temperatureK: 305 }],
    exteriorTemperatureK: 300,
    openingStates: [
      { openingId: "window", mode: "casement", angleRad: Math.PI / 2, shutter: null },
    ],
    mesh: { cellSizeM: h },
    time: { durationS: 0.5, maxStepS: 1 / 64 },
  };
  const sim = new FixedApertureConvectionSimulation(building, scenario, {
    conductivityWmK: 8.616,
    viscosityM2S: 0.05,
    thermalExpansionPerK: 0.01,
    gravityMps2: 10,
  });
  return sim.grid;
}

function linearField(g) {
  const value = ([x, y, z]) => 2 * x - 3 * y + 4 * z;
  return {
    temperatureK: Float64Array.from(
      { length: g.cellCount },
      (_, i) => 300 + value(g.cellCenterM(i)),
    ),
    velocity: Object.fromEntries(
      axes.map((axis, a) => [
        axis,
        Float64Array.from({ length: g.faceCounts[axis] }, (_, i) => {
          const face = g.faceInfo(axis, i);
          return face.boundary === "solid" ? 0 : (a + 1) * value(face.centerM);
        }),
      ]),
    ),
  };
}

test("nested restriction preserves exact linear cell means and coincident face-area averages", () => {
  const coarse = grid(0.5);
  const middle = grid(0.25);
  const fine = grid(0.125);
  assert.deepEqual(coarse.shape, [4, 2, 4]);
  assert.deepEqual(fine.shape, [16, 8, 16]);
  const source = linearField(fine);
  const actual = restrictFixedApertureFields(coarse, fine, source);
  assert.deepEqual(actual, linearField(coarse));
  const intermediate = restrictFixedApertureFields(middle, fine, source);
  assert.deepEqual(intermediate, linearField(middle));
  assert.deepEqual(restrictFixedApertureFields(coarse, middle, intermediate), actual);
  const copy = restrictFixedApertureFields(fine, fine, source);
  assert.deepEqual(copy, source);
  assert.notEqual(copy.temperatureK, source.temperatureK);
  assert.notEqual(copy.velocity.x, source.velocity.x);
  actual.temperatureK.fill(0);
  assert.deepEqual(source, linearField(fine));
  // Temperature volume-integral and aperture signed-flow identities are independent sums.
  const aggregate = (g, field) => {
    let flux = 0;
    for (let i = 0; i < g.faceCounts.x; i++) {
      if (g.faceInfo("x", i).boundary === "aperture") {
        flux += field.velocity.x[i] * g.faceAreasM2.x;
      }
    }
    return {
      thermal: field.temperatureK.reduce((sum, value) => sum + value, 0) * g.cellVolumeM3,
      flux,
    };
  };
  assert.deepEqual(aggregate(coarse, linearField(coarse)), aggregate(fine, source));
});

test("restriction rejects nonnested and different aperture geometry, malformed data and solid leak", () => {
  const coarse = grid(0.5);
  const fine = grid(0.25);
  const field = linearField(fine);
  assert.throws(() => restrictFixedApertureFields(fine, coarse, linearField(coarse)), /nested/);
  const other = grid(0.25, "x:0:0:1000");
  assert.throws(
    () => restrictFixedApertureFields(coarse, other, linearField(other)),
    /identical geometry/,
  );
  assert.throws(() =>
    restrictFixedApertureFields(coarse, fine, { ...field, temperatureK: new Float64Array(1) }),
  );
  const invalid = linearField(fine);
  invalid.temperatureK[0] = NaN;
  assert.throws(() => restrictFixedApertureFields(coarse, fine, invalid), /Nonfinite/);
  field.velocity.x[0] = 1;
  assert.throws(() => restrictFixedApertureFields(coarse, fine, field), /solid normals/);
});

test("paired fixed-aperture refinement smoke measures common clocks, budgets and paired norms", () => {
  const result = runFixedApertureRefinement("smoke");
  assert.equal(result.durationS, 1 / 32);
  assert.equal(result.cases.length, 4);
  assert.equal(result.comparisons.length, 5);
  assert.equal(result.temporalToSpatialRatios.length, 1);
  assert.deepEqual(
    result.spatialRatios.map((x) => x.rows),
    [[], []],
  );
  for (const c of result.cases) {
    assert.equal(c.apertureAreaM2, 0.5);
    assert.deepEqual(
      c.rows.map((r) => r.elapsedS),
      [0, 1 / 64, 1 / 32],
    );
    assert.equal(c.rows[0].meanTemperatureK, 305);
    assert.equal(c.rows[0].kineticEnergyJ, 0);
    assert.equal(c.rows[0].inflowM3S, 0);
    const final = c.rows.at(-1);
    assert.equal(final.work.accepted, c.steps);
    assert.equal(final.work.attempts, c.steps);
    assert.ok(final.inflowM3S > 0 && final.outflowM3S > 0);
    assert.ok(final.balance.grossInflowM3 > 0);
    assert.ok(final.balance.apertureThermalEnergyJ < 0);
    assert.ok(final.meanTemperatureK < 305);
    assert.ok(Math.abs(final.balance.thermalRelativeError) <= 1e-10);
    assert.ok(
      Math.abs(final.balance.volumeBalanceErrorM3) <= final.balance.volumeRoundoffToleranceM3,
    );
    const profileIn = final.heightProfile.reduce((sum, row) => sum + row.inflowM3S, 0);
    const profileOut = final.heightProfile.reduce((sum, row) => sum + row.outflowM3S, 0);
    assert.ok(Math.abs(profileIn - final.inflowM3S) <= 1e-12);
    assert.ok(Math.abs(profileOut - final.outflowM3S) <= 1e-12);
    assert.ok(c.maxDivergencePerS < 1e-10);
  }
  for (const pair of result.comparisons) {
    assert.equal(pair.rows[0].temperatureRmsK, 0);
    assert.equal(pair.rows[0].velocityRmsMps, 0);
    assert.ok(pair.rows.at(-1).velocityRmsMps > 0);
    assert.ok(pair.rows.at(-1).temperatureRmsK > 0);
  }
  const contamination = result.temporalToSpatialRatios[0].rows;
  assert.equal(contamination[0].velocityRatio, null);
  assert.equal(contamination[0].temperatureRatio, null);
  assert.ok(Number.isFinite(contamination.at(-1).velocityRatio));
  assert.ok(Number.isFinite(contamination.at(-1).temperatureRatio));
  assert.throws(() => runFixedApertureRefinement("other"), /Unknown/);
});
