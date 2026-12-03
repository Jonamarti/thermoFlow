import test from "node:test";
import assert from "node:assert/strict";
import { scenarioBuildingKey } from "../../dist/packages/domain/src/index.js";
import { createSealedMacGrid } from "../../dist/packages/mesh/src/index.js";
import { createSealedMacOperators } from "../../dist/packages/physics/src/index.js";
import { createSealedConvectionCosineCase } from "../../dist/packages/simulation/src/index.js";
import {
  createSliceVelocitySampler,
  sliceStreamlines,
} from "../../dist/apps/web/src/slice-streamlines.js";

function box() {
  const building = {
    schemaVersion: 1,
    id: "streamline-test",
    heightM: 2,
    rooms: [{ id: "room", xM: 3, yM: 5, widthM: 4, depthM: 2 }],
    openings: [],
  };
  const scenario = {
    schemaVersion: 1,
    buildingId: building.id,
    buildingKey: scenarioBuildingKey(building),
    roomTemperatures: [{ roomId: "room", temperatureK: 300 }],
    exteriorTemperatureK: 280,
    openingStates: [],
    mesh: { cellSizeM: 2 },
    time: { durationS: 1, maxStepS: 0.0625 },
  };
  return { building, scenario, grid: createSealedMacGrid(building, scenario) };
}

test("native staggered sampling preserves local coordinates, wall zeros and ownership", () => {
  const { grid } = box();
  const field = createSealedMacOperators(grid).zeroFaceField();
  field.x[grid.faceIndex("x", 1, 0, 0)] = 2;
  for (const plane of ["xy", "xz"]) {
    const sampler = createSliceVelocitySampler(grid, field, plane, 0);
    assert.deepEqual(sampler.sample(2, 1), [2, 0]);
    assert.deepEqual(sampler.sample(1, 1), [1, 0]);
    assert.deepEqual(sampler.sample(2, 0.5), [1, 0]);
    assert.deepEqual(sampler.sample(2, 0), [0, 0]);
    assert.deepEqual(sampler.sample(4, 1), [0, 0]);
    assert.equal(sampler.sample(-0.1, 1), null);
    assert.equal(sampler.sample(4.1, 1), null);
    const lines = sliceStreamlines(sampler);
    assert.equal(lines.length, 12);
    for (const line of lines) {
      assert.ok(line.length >= 2 && line.length <= 161);
      for (let i = 1; i < line.length; i++) {
        assert.ok(line[i][0] > line[i - 1][0]);
        assert.equal(line[i][1], line[i - 1][1]);
      }
      for (const [x, y] of line) assert.ok(x >= 0 && x <= 4 && y >= 0 && y <= 2);
    }
    assert.deepEqual(sliceStreamlines(sampler), lines);
  }
  const sampler = createSliceVelocitySampler(grid, field, "xz", 0);
  field.x.fill(0);
  assert.deepEqual(sampler.sample(2, 1), [2, 0]);
  assert.deepEqual(sliceStreamlines(createSliceVelocitySampler(grid, field, "yz", 0)), []);
  assert.throws(() => createSliceVelocitySampler(grid, field, "xz", 1), /layer/);
  assert.throws(() => sampler.sample(NaN, 1), /coordinate/);
  field.x[0] = 1;
  assert.throws(() => createSliceVelocitySampler(grid, field, "xz", 0), /sealed/);
});

test("manufactured 2x2 circulation has directed bounded nonstraight streamlines", () => {
  const { building, scenario } = box();
  const b = { ...building, rooms: [{ ...building.rooms[0], widthM: 2 }] };
  const s = { ...scenario, buildingKey: scenarioBuildingKey(b), mesh: { cellSizeM: 1 } };
  const g = createSealedMacGrid(b, s);
  const field = createSealedMacOperators(g).zeroFaceField();
  field.x[g.faceIndex("x", 1, 0, 0)] = 1;
  field.x[g.faceIndex("x", 1, 0, 1)] = -1;
  field.z[g.faceIndex("z", 0, 0, 1)] = -1;
  field.z[g.faceIndex("z", 1, 0, 1)] = 1;
  const sampler = createSliceVelocitySampler(g, field, "xz", 0);
  assert.equal(sampler.sample(1, 0.5)[0], 1);
  assert.equal(sampler.sample(1, 1.5)[0], -1);
  assert.equal(sampler.sample(0.5, 1)[1], -1);
  assert.equal(sampler.sample(1.5, 1)[1], 1);
  const lines = sliceStreamlines(sampler);
  assert.ok(lines.length > 0);
  assert.ok(lines.some((line) => line.length > 8 && line.some((p) => p[1] !== line[0][1])));
  for (const line of lines) {
    for (const [x, y] of line) assert.ok(x >= 0 && x <= 2 && y >= 0 && y <= 2);
  }
  const invalid = { ...field, z: new Float64Array(1) };
  assert.throws(() => createSliceVelocitySampler(g, invalid, "xz", 0), /field/);
});

test("real accepted circulation is display-only, rest has no lines in any plane", () => {
  const { building, scenario } = box();
  const simulation = createSealedConvectionCosineCase(
    building,
    { ...scenario, mesh: { cellSizeM: 0.7 } },
    {
      conductivityWmK: 8.616,
      viscosityM2S: 0.01,
      referenceTemperatureK: 300,
      thermalExpansionPerK: 1 / 300,
      gravityMps2: 9.81,
    },
    "x",
    5,
  );
  for (const plane of ["xy", "xz", "yz"]) {
    const sampler = createSliceVelocitySampler(
      simulation.grid,
      simulation.snapshot().velocity,
      plane,
      0,
    );
    assert.deepEqual(sliceStreamlines(sampler), []);
  }
  simulation.advanceTo(0.25);
  const before = simulation.snapshot();
  const sampler = createSliceVelocitySampler(simulation.grid, before.velocity, "xz", 1);
  assert.ok(sliceStreamlines(sampler).length > 0);
  assert.deepEqual(simulation.snapshot(), before);
});
