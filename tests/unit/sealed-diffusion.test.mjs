import test from "node:test";
import assert from "node:assert/strict";
import { scenarioBuildingKey } from "../../dist/packages/domain/src/index.js";
import { createSealedMacGrid } from "../../dist/packages/mesh/src/index.js";
import {
  createSealedDiffusion,
  DRY_AIR_CV_J_KG_K,
  DRY_AIR_DENSITY_KG_M3,
  sealedState,
} from "../../dist/packages/physics/src/index.js";
import { getTemplate } from "../../dist/packages/templates/src/index.js";

const sealed = getTemplate("sealed-room-v1");
const rhoCv = DRY_AIR_DENSITY_KG_M3 * DRY_AIR_CV_J_KG_K;
const alpha = 0.01;
const conductivity = rhoCv * alpha;

function roomGrid(h = 0.2) {
  return createSealedMacGrid(sealed.building, { ...sealed.scenario, mesh: { cellSizeM: h } });
}

function lineGrid(n) {
  const building = {
    schemaVersion: 1,
    id: "diffusion-line",
    heightM: 0.01,
    rooms: [{ id: "room", xM: 0, yM: 0, widthM: 1, depthM: 0.01 }],
    openings: [],
  };
  const scenario = {
    ...sealed.scenario,
    buildingId: building.id,
    buildingKey: scenarioBuildingKey(building),
    roomTemperatures: [{ roomId: "room", temperatureK: 293.15 }],
    openingStates: [],
    mesh: { cellSizeM: 1 / n },
  };
  const grid = createSealedMacGrid(building, scenario);
  assert.deepEqual(grid.shape, [n, 1, 1]);
  return grid;
}

function near(actual, expected, tolerance = 1e-10) {
  assert.ok(Math.abs(actual - expected) <= tolerance, actual + " != " + expected);
}

function relative(actual, expected, tolerance = 1e-12) {
  near(actual / expected, 1, tolerance);
}

function rms(actual, expected) {
  let sum = 0;
  for (let i = 0; i < actual.length; i++) sum += (actual[i] - expected[i]) ** 2;
  return Math.sqrt(sum / actual.length);
}

function cosine(n, amplitude) {
  const average = Math.sin(Math.PI / (2 * n)) / (Math.PI / (2 * n));
  return Float64Array.from(
    { length: n },
    (_, i) => 293.15 + amplitude * average * Math.cos((Math.PI * (i + 0.5)) / n),
  );
}

function evolve(operator, initial, steps, dtS) {
  let field = initial;
  for (let i = 0; i < steps; i++) field = operator.step(field, dtS).temperatureK;
  relative(operator.diagnose(field).internalEnergyJ, operator.diagnose(initial).internalEnergyJ);
  return field;
}

test("uniform sealed 3D field is invariant and matches independent 0D energy", () => {
  const grid = roomGrid();
  const op = createSealedDiffusion(grid, conductivity);
  const initial = new Float64Array(grid.cellCount).fill(293.15);
  const step = op.step(initial, op.maxStableStepS);
  assert.notEqual(step.temperatureK, initial);
  assert.deepEqual(step.temperatureK, initial);
  assert.equal(step.energyErrorJ, 0);
  assert.equal(step.diagnostics.boundaryThermalPowerW, 0);
  assert.equal(step.diagnostics.minTemperatureK, 293.15);
  assert.equal(step.diagnostics.maxTemperatureK, 293.15);
  near(step.diagnostics.meanTemperatureK, 293.15);
  relative(step.diagnostics.internalEnergyJ, sealedState(293.15, 31.2).internalEnergyJ);
  near(op.diffusivityM2S, alpha);
  near(op.maxStableStepS, 0.2 ** 2 / (6 * alpha));
  assert.ok(Object.isFrozen(op) && Object.isFrozen(step) && Object.isFrozen(step.diagnostics));
});

test("two cells exchange heat across one face with equal opposite increments", () => {
  const grid = lineGrid(2);
  const op = createSealedDiffusion(grid, conductivity);
  near(op.maxStableStepS, 0.5 ** 2 / alpha);
  const initial = new Float64Array([280, 320]);
  const step = op.step(initial, op.maxStableStepS / 4);
  near(step.temperatureK[0], 290);
  near(step.temperatureK[1], 310);
  assert.deepEqual([...initial], [280, 320]);
  relative(step.diagnostics.internalEnergyJ, op.diagnose(initial).internalEnergyJ);
  const swapped = op.step(initial, op.maxStableStepS).temperatureK;
  near(swapped[0], 320);
  near(swapped[1], 280);
});

test("zero conductivity, zero dt and a one-cell box preserve the field exactly", () => {
  const grid = lineGrid(3);
  const field = new Float64Array([280, 290, 300]);
  const disabled = createSealedDiffusion(grid, 0);
  assert.equal(disabled.maxStableStepS, Infinity);
  assert.deepEqual(disabled.step(field, 1e100).temperatureK, field);
  const active = createSealedDiffusion(grid, conductivity);
  assert.deepEqual(active.step(field, 0).temperatureK, field);
  const one = createSealedDiffusion(roomGrid(10), conductivity);
  assert.equal(one.maxStableStepS, Infinity);
  const initial = new Float64Array([293.15]);
  assert.deepEqual(one.step(initial, 100000).temperatureK, initial);
});

test("anisotropic 3D cosine eigenmode matches independent discrete Euler step", () => {
  const grid = roomGrid(0.7);
  const op = createSealedDiffusion(grid, conductivity);
  const [nx, ny, nz] = grid.shape;
  const initial = Float64Array.from({ length: grid.cellCount }, (_, index) => {
    const [i, j, k] = grid.cellCoordinates(index);
    return (
      293.15 +
      10 *
        Math.cos((Math.PI * (i + 0.5)) / nx) *
        Math.cos((Math.PI * (j + 0.5)) / ny) *
        Math.cos((Math.PI * (k + 0.5)) / nz)
    );
  });
  const lambda = grid.shape.reduce(
    (sum, n, a) => sum + (4 * alpha * Math.sin(Math.PI / (2 * n)) ** 2) / grid.spacingM[a] ** 2,
    0,
  );
  const dt = op.maxStableStepS * 0.5;
  const expected = initial.map((t) => 293.15 + (1 - dt * lambda) * (t - 293.15));
  const result = op.step(initial, dt);
  result.temperatureK.forEach((value, i) => near(value, expected[i]));
  relative(result.diagnostics.internalEnergyJ, op.diagnose(initial).internalEnergyJ);
});

test("nonuniform field conserves energy and obeys extrema at the stability bound", () => {
  const grid = roomGrid(0.7);
  const op = createSealedDiffusion(grid, conductivity);
  const initial = Float64Array.from({ length: grid.cellCount }, (_, i) => 275 + ((i * 17) % 42));
  const before = op.diagnose(initial);
  let field = initial;
  for (let i = 0; i < 50; i++) {
    const result = op.step(field, op.maxStableStepS);
    assert.ok(result.diagnostics.minTemperatureK >= before.minTemperatureK - 1e-10);
    assert.ok(result.diagnostics.maxTemperatureK <= before.maxTemperatureK + 1e-10);
    assert.ok(Math.abs(result.relativeEnergyError) <= 1e-12);
    field = result.temperatureK;
  }
  relative(op.diagnose(field).internalEnergyJ, before.internalEnergyJ);
  assert.ok(op.diagnose(field).maxTemperatureK < before.maxTemperatureK);
});

test("manufactured Neumann solution shows second-order spatial convergence", (t) => {
  const errors = [];
  for (const n of [8, 16, 32]) {
    const grid = lineGrid(n);
    const op = createSealedDiffusion(grid, conductivity);
    const steps = n * n;
    const actual = evolve(op, cosine(n, 10), steps, 1 / steps);
    const exact = cosine(n, 10 * Math.exp(-alpha * Math.PI ** 2));
    errors.push(rms(actual, exact));
  }
  const ratios = [errors[0] / errors[1], errors[1] / errors[2]];
  t.diagnostic(JSON.stringify({ kind: "spatial", n: [8, 16, 32], errorsK: errors, ratios }));
  for (const ratio of ratios) assert.ok(ratio >= 3.5 && ratio <= 4.5);
});

test("semi-discrete Neumann mode shows first-order temporal convergence", (t) => {
  const n = 16;
  const grid = lineGrid(n);
  const op = createSealedDiffusion(grid, conductivity);
  const lambda = 4 * alpha * n ** 2 * Math.sin(Math.PI / (2 * n)) ** 2;
  const exact = cosine(n, 10 * Math.exp(-lambda));
  const errors = [];
  for (const steps of [10, 20, 40]) {
    errors.push(rms(evolve(op, cosine(n, 10), steps, 1 / steps), exact));
  }
  const ratios = [errors[0] / errors[1], errors[1] / errors[2]];
  t.diagnostic(
    JSON.stringify({ kind: "temporal", dtS: [0.1, 0.05, 0.025], errorsK: errors, ratios }),
  );
  for (const ratio of ratios) assert.ok(ratio >= 1.8 && ratio <= 2.2);
});

test("invalid fields, coefficients and unstable steps are rejected without input mutation", () => {
  const grid = lineGrid(3);
  for (const k of [-1, NaN, Infinity, Number.MIN_VALUE]) {
    assert.throws(() => createSealedDiffusion(grid, k));
  }
  const op = createSealedDiffusion(grid, conductivity);
  const initial = new Float64Array([280, 290, 300]);
  for (const dt of [-1, Infinity, NaN, op.maxStableStepS * 1.00001]) {
    assert.throws(() => op.step(initial, dt));
  }
  for (const field of [
    [280, 290, 300],
    new Float32Array([280, 290, 300]),
    new Float64Array([280, 290]),
    new Float64Array([280, NaN, 300]),
    new Float64Array([280, Infinity, 300]),
    new Float64Array([280, 0, 300]),
    new Float64Array([280, -1, 300]),
  ]) {
    assert.throws(() => op.step(field, 0));
  }
  assert.deepEqual([...initial], [280, 290, 300]);
});
