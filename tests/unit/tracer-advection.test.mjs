import test from "node:test";
import assert from "node:assert/strict";
import { scenarioBuildingKey } from "../../dist/packages/domain/src/index.js";
import { createSealedMacGrid } from "../../dist/packages/mesh/src/index.js";
import { createSealedMacOperators } from "../../dist/packages/physics/src/index.js";
import { createSealedConvectionCosineCase } from "../../dist/packages/simulation/src/index.js";
import {
  advanceTracers,
  createTracerVelocityFrame,
  seedTracers,
} from "../../dist/apps/web/src/tracer-advection.js";

function box() {
  const building = {
    schemaVersion: 1,
    id: "tracer-test",
    heightM: 2,
    rooms: [{ id: "room", xM: 3, yM: 5, widthM: 4, depthM: 3 }],
    openings: [],
  };
  const scenario = {
    schemaVersion: 1,
    buildingId: building.id,
    buildingKey: scenarioBuildingKey(building),
    roomTemperatures: [{ roomId: "room", temperatureK: 300 }],
    exteriorTemperatureK: 280,
    openingStates: [],
    mesh: { cellSizeM: 1 },
    time: { durationS: 1, maxStepS: 0.0625 },
  };
  return { building, scenario, grid: createSealedMacGrid(building, scenario) };
}

function manufactured(grid, components) {
  const field = createSealedMacOperators(grid).zeroFaceField();
  for (const [a, axis] of ["x", "y", "z"].entries()) {
    for (let i = 0; i < field[axis].length; i++) {
      if (grid.faceInfo(axis, i).boundary === "interior") field[axis][i] = components[a];
    }
  }
  return field;
}

test("tracer frames sample native signed velocities with no-slip walls and own their samples", () => {
  const { grid } = box();
  const field = manufactured(grid, [1, -2, 3]);
  const frame = createTracerVelocityFrame(grid, field, 0);
  assert.deepEqual(frame.sample([2, 1.5, 1]), [1, -2, 3]);
  assert.deepEqual(frame.sample([0.25, 1.5, 1]), [0.25, -1, 1.5]);
  assert.deepEqual(frame.sample([0, 1.5, 1]), [0, 0, 0]);
  assert.deepEqual(frame.sample([2, 3, 1]), [0, 0, 0]);
  assert.deepEqual(frame.sample([2, 1.5, 2]), [0, 0, 0]);
  assert.equal(frame.sample([-0.01, 1.5, 1]), null);
  assert.equal(frame.sample([4.01, 1.5, 1]), null);
  assert.equal(frame.speedBoundMps, Math.hypot(1, 2, 3));
  assert.deepEqual(grid.originM, [3, 5, 0]);
  field.x.fill(0);
  frame.sample([2, 1.5, 1])[0] = 100;
  assert.deepEqual(frame.sample([2, 1.5, 1]), [1, -2, 3]);
  assert.throws(() => frame.sample([NaN, 1, 1]), /coordinate/);
});

test("zero velocity preserves deterministic interior seeds without aliasing positions", () => {
  const { grid } = box();
  const field = manufactured(grid, [0, 0, 0]);
  const a = createTracerVelocityFrame(grid, field, 0);
  const b = createTracerVelocityFrame(grid, field, 0.25);
  const seeds = seedTracers(grid);
  assert.equal(seeds.length, 36);
  assert.deepEqual(seedTracers(grid), seeds);
  const moved = advanceTracers(a, b, seeds);
  assert.deepEqual(moved, seeds);
  assert.notEqual(moved, seeds);
  assert.notEqual(moved[0], seeds[0]);
});

test("midpoint tracer integration uses elapsed seconds and both endpoint velocities", () => {
  const { grid } = box();
  const a = createTracerVelocityFrame(grid, manufactured(grid, [1, 0, 0]), 0);
  const b = createTracerVelocityFrame(grid, manufactured(grid, [3, 0, 0]), 0.125);
  const seeds = [[1.5, 1.5, 1]];
  // A linearly accelerating manufactured display field has integral 2 * 0.125 m.
  const result = advanceTracers(a, b, seeds);
  assert.deepEqual(result, [[1.75, 1.5, 1]]);
  assert.deepEqual(advanceTracers(a, b, seeds), result);
  assert.deepEqual(seeds, [[1.5, 1.5, 1]]);
});

test("invalid tracer frames, geometry, positions and work fail explicitly", () => {
  const { grid } = box();
  const field = manufactured(grid, [0, 0, 0]);
  const a = createTracerVelocityFrame(grid, field, 0);
  const b = createTracerVelocityFrame(grid, field, 0.25);
  assert.throws(() => createTracerVelocityFrame(grid, field, -1), /time/);
  assert.throws(
    () => createTracerVelocityFrame(grid, { ...field, z: new Float64Array(1) }, 0),
    /field/,
  );
  field.x[0] = 1;
  assert.throws(() => createTracerVelocityFrame(grid, field, 0), /sealed/);
  assert.throws(() => advanceTracers(b, a, [[1, 1, 1]]), /time/);
  assert.throws(() => advanceTracers(a, b, [[0, 1, 1]]), /inside/);
  assert.throws(() => advanceTracers(a, b, Array(129).fill([1, 1, 1])), /count/);
  const other = box().grid;
  const c = createTracerVelocityFrame(other, manufactured(other, [0, 0, 0]), 0.25);
  assert.throws(() => advanceTracers(a, c, [[1, 1, 1]]), /grid/);
  const fast = createTracerVelocityFrame(grid, manufactured(grid, [1e6, 0, 0]), 0.25);
  assert.throws(() => advanceTracers(a, fast, [[1, 1, 1]]), /substeps/);
});

test("tracers follow real successive convection snapshots without modifying solver state", () => {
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
  const before = simulation.snapshot();
  const a = createTracerVelocityFrame(simulation.grid, before.velocity, before.elapsedS);
  const seeds = seedTracers(simulation.grid);
  simulation.advanceTo(0.25);
  const after = simulation.snapshot();
  const b = createTracerVelocityFrame(simulation.grid, after.velocity, after.elapsedS);
  const moved = advanceTracers(a, b, seeds);
  assert.ok(moved.some((p, i) => p.some((x, j) => x !== seeds[i][j])));
  for (const p of moved) {
    assert.ok(p.every((x, i) => x > 0 && x < simulation.grid.lengthsM[i]));
  }
  assert.deepEqual(simulation.snapshot(), after);
  assert.deepEqual(advanceTracers(a, b, seeds), moved);
});
