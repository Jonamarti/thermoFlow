import test from "node:test";
import assert from "node:assert/strict";
import { scenarioBuildingKey } from "../../dist/packages/domain/src/index.js";
import {
  createFixedApertureMacGrid,
  createFixedMultiApertureMacGrid,
} from "../../dist/packages/mesh/src/index.js";
import { createFixedMultiApertureMacOperators } from "../../dist/packages/physics/src/index.js";
import {
  diagnoseFixedApertureHeightProfile,
  diagnoseFixedMultiApertureHeightProfiles,
} from "../../dist/packages/simulation/src/index.js";

const plans = [
  ["left", "x:0:0:2000", 0, 0],
  ["right-a", "x:2000:0:2000", 0, 1],
  ["right-b", "x:2000:0:2000", 1, 1],
  ["front", "y:0:0:2000", 0, 0.5],
  ["back", "y:2000:0:2000", 1, 0.5],
];

function fixture(active = plans.map((p) => p[0])) {
  const building = {
    schemaVersion: 1,
    id: "multi-height",
    heightM: 2,
    rooms: [{ id: "room", xM: 0, yM: 0, widthM: 2, depthM: 2 }],
    openings: plans.map(([id, wallId, offsetM, sillM]) => ({
      id,
      wallId,
      kind: "window",
      offsetM,
      widthM: 1,
      sillM,
      heightM: 1,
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
    mesh: { cellSizeM: 0.5 },
    time: { durationS: 1, maxStepS: 0.125 },
  };
  return { building, scenario, grid: createFixedMultiApertureMacGrid(building, scenario) };
}

function prescribed(grid) {
  const velocity = createFixedMultiApertureMacOperators(grid).zeroFaceField();
  // Independent physical rectangles: normal sign, tangential offset and sill.
  for (const [id, wall, offset, sill] of plans) {
    if (!grid.apertures.some((a) => a.openingId === id)) continue;
    const axis = wall[0];
    const sign = wall.startsWith(axis + ":0:") ? -1 : 1;
    const plane = sign < 0 ? 0 : 4;
    for (let k = 0; k < 2; k++) {
      for (let j = 0; j < 2; j++) {
        const z = 2 * sill + k;
        const tangent = 2 * offset + j;
        const index =
          axis === "x"
            ? grid.faceIndex(axis, plane, tangent, z)
            : grid.faceIndex(axis, tangent, plane, z);
        const speed =
          id === "left"
            ? [
                [-2, 1],
                [-3, 1],
              ][k][j]
            : [
                [-2, 1],
                [-1, 2],
              ][k][j];
        velocity[axis][index] = sign * speed;
      }
    }
  }
  return velocity;
}

test("native height profiles retain independent gross and signed flow for each opening", () => {
  const { grid } = fixture();
  const velocity = prescribed(grid);
  const before = structuredClone(velocity);
  const result = diagnoseFixedMultiApertureHeightProfiles(grid, velocity);
  assert.deepEqual(
    result.map((p) => p.openingId),
    ["back", "front", "left", "right-a", "right-b"],
  );
  for (const p of result) {
    const sill = plans.find(([id]) => id === p.openingId)[3];
    const low = { inflowM3S: 0.5, outflowM3S: 0.25, netOutwardM3S: -0.25 };
    const high =
      p.openingId === "left"
        ? { inflowM3S: 0.75, outflowM3S: 0.25, netOutwardM3S: -0.5 }
        : { inflowM3S: 0.25, outflowM3S: 0.5, netOutwardM3S: 0.25 };
    assert.deepEqual(p.bands, [
      { zLowM: sill, zHighM: sill + 0.5, ...low },
      { zLowM: sill + 0.5, zHighM: sill + 1, ...high },
    ]);
    assert.equal(p.inflowM3S, low.inflowM3S + high.inflowM3S);
    assert.equal(p.outflowM3S, low.outflowM3S + high.outflowM3S);
    assert.equal(p.netOutwardM3S, low.netOutwardM3S + high.netOutwardM3S);
    assert.ok(Object.isFrozen(p));
    assert.ok(Object.isFrozen(p.bands));
    assert.ok(p.bands.every(Object.isFrozen));
  }
  assert.equal(
    result.reduce((sum, p) => sum + p.netOutwardM3S, 0),
    -0.75,
  );
  assert.ok(Object.isFrozen(result));
  assert.deepEqual(velocity, before);
});

test("zero fields and singular parity are preserved for every opening orientation", () => {
  for (const [id] of plans) {
    const { grid, building, scenario } = fixture([id]);
    const old = createFixedApertureMacGrid(building, scenario);
    const velocity = prescribed(grid);
    const [p] = diagnoseFixedMultiApertureHeightProfiles(grid, velocity);
    assert.deepEqual(p.bands, diagnoseFixedApertureHeightProfile(old, velocity));
    const zero = createFixedMultiApertureMacOperators(grid).zeroFaceField();
    const [rest] = diagnoseFixedMultiApertureHeightProfiles(grid, zero);
    assert.equal(rest.inflowM3S, 0);
    assert.equal(rest.outflowM3S, 0);
    assert.equal(rest.netOutwardM3S, 0);
    assert.ok(rest.bands.every((b) => b.inflowM3S === 0 && b.outflowM3S === 0));
  }
});

test("plural profile rejects invalid fields and solid leakage without changing input", () => {
  const { grid } = fixture();
  const velocity = prescribed(grid);
  assert.throws(() =>
    diagnoseFixedMultiApertureHeightProfiles(grid, { ...velocity, x: new Float64Array(1) }),
  );
  velocity.z[0] = NaN;
  assert.throws(() => diagnoseFixedMultiApertureHeightProfiles(grid, velocity), /Nonfinite/);
  velocity.z[0] = 1;
  assert.throws(() => diagnoseFixedMultiApertureHeightProfiles(grid, velocity), /solid boundary/);
  assert.equal(velocity.z[0], 1);
});
