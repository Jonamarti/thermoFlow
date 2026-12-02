import test from "node:test";
import assert from "node:assert/strict";
import { scenarioBuildingKey } from "../../dist/packages/domain/src/index.js";
import { createSealedMacGrid } from "../../dist/packages/mesh/src/index.js";
import {
  createSealedMacOperators,
  createSealedThermalAdvection,
} from "../../dist/packages/physics/src/index.js";

function box(widthM, depthM, heightM, cellSizeM) {
  const building = {
    schemaVersion: 1,
    id: "advection-box",
    heightM,
    rooms: [{ id: "room", xM: 0, yM: 0, widthM, depthM }],
    openings: [],
  };
  const scenario = {
    schemaVersion: 1,
    buildingId: building.id,
    buildingKey: scenarioBuildingKey(building),
    roomTemperatures: [{ roomId: "room", temperatureK: 293.15 }],
    exteriorTemperatureK: 278.15,
    openingStates: [],
    mesh: { cellSizeM },
    time: { durationS: 1, maxStepS: 1 },
  };
  return createSealedMacGrid(building, scenario);
}

function near(a, b, tolerance = 1e-10) {
  assert.ok(Math.abs(a - b) <= tolerance, a + " != " + b);
}

function circulation(grid) {
  assert.deepEqual(grid.shape, [2, 2, 1]);
  const u = createSealedMacOperators(grid).zeroFaceField();
  const [dx, dy] = grid.spacingM;
  u.x[grid.faceIndex("x", 1, 0, 0)] = dx;
  u.y[grid.faceIndex("y", 1, 1, 0)] = dy;
  u.x[grid.faceIndex("x", 1, 1, 0)] = -dx;
  u.y[grid.faceIndex("y", 0, 1, 0)] = -dy;
  return u;
}

function rms(a, b) {
  let sum = 0;
  for (let i = 0; i < a.length; i++) sum += (a[i] - b[i]) ** 2;
  return Math.sqrt(sum / a.length);
}

function evolve(op, initial, steps, dt) {
  let field = initial;
  let maxEnergyError = 0;
  for (let i = 0; i < steps; i++) {
    const result = op.step(field, dt);
    maxEnergyError = Math.max(maxEnergyError, Math.abs(result.diagnostics.relativeEnergyError));
    field = result.temperatureK;
  }
  assert.ok(maxEnergyError <= 1e-12);
  return { field, maxEnergyError };
}

test("closed four-cell cycle follows exact donor-cell weights and CFL=1 permutation", () => {
  for (const grid of [box(2, 2, 1, 1), box(2.4, 2, 0.4, 1.2)]) {
    const op = createSealedThermalAdvection(grid, circulation(grid));
    const input = new Float64Array([280, 290, 300, 310]);
    near(op.maxOutgoingRatePerS, 1);
    near(op.maxCflStepS, 1);
    const step = op.step(input, 0.25);
    assert.deepEqual([...step.temperatureK], [285, 287.5, 302.5, 305]);
    near(step.diagnostics.maxCourant, 0.25);
    assert.equal(step.diagnostics.boundaryThermalPowerW, 0);
    assert.ok(Math.abs(step.diagnostics.relativeEnergyError) <= 1e-12);
    assert.deepEqual([...op.step(input, 1).temperatureK], [300, 280, 310, 290]);
    assert.deepEqual([...input], [280, 290, 300, 310]);
  }
});

test("uniform, zero velocity, zero step and single-cell cases preserve temperature", () => {
  const grid = box(2, 2, 1, 1);
  const active = createSealedThermalAdvection(grid, circulation(grid));
  const constant = new Float64Array(4).fill(293.15);
  assert.deepEqual(active.step(constant, 0.5).temperatureK, constant);
  const input = new Float64Array([280, 290, 300, 310]);
  assert.deepEqual(active.step(input, 0).temperatureK, input);
  for (const g of [grid, box(2, 2, 1, 10)]) {
    const op = createSealedThermalAdvection(g, createSealedMacOperators(g).zeroFaceField());
    assert.equal(op.maxAllowedStepS, Infinity);
    const initial = Float64Array.from({ length: g.cellCount }, (_, i) => 280 + i);
    const result = op.step(initial, 1e100);
    assert.deepEqual(result.temperatureK, initial);
    assert.notEqual(result.temperatureK, initial);
    assert.equal(result.diagnostics.energyErrorJ, 0);
  }
});

test("closed transport conserves energy and obeys extrema over repeated steps", () => {
  const grid = box(2, 2, 1, 1);
  const op = createSealedThermalAdvection(grid, circulation(grid));
  let field = new Float64Array([270, 300, 290, 320]);
  const initialEnergy = op.step(field, 0).diagnostics.internalEnergyJ;
  // The slowest nonconstant cycle mode decays by sqrt(0.7^2 + 0.3^2) per step.
  for (let i = 0; i < 100; i++) {
    const result = op.step(field, 0.3);
    field = result.temperatureK;
    assert.ok(result.diagnostics.minTemperatureK >= 270 - 1e-10);
    assert.ok(result.diagnostics.maxTemperatureK <= 320 + 1e-10);
    near(result.diagnostics.internalEnergyJ / initialEnergy, 1, 1e-12);
  }
  assert.ok(Math.max(...field) - Math.min(...field) < 1e-8);
});

test("small numerical divergence is disclosed and imposes an additional step limit", () => {
  const grid = box(1, 0.3, 0.4, 0.5);
  const u = createSealedMacOperators(grid).zeroFaceField();
  u.x[1] = 1e-12;
  const op = createSealedThermalAdvection(grid, u);
  near(op.maxDivergencePerS, 2e-12, 1e-20);
  assert.ok(op.maxAllowedStepS < op.maxCflStepS);
  near(op.maxAllowedStepS, 50);
  const step = op.step(new Float64Array([293.15, 293.15]), 10);
  near(step.diagnostics.maxVolumeImbalanceFraction, 2e-11, 1e-20);
  assert.ok(step.temperatureK[0] < 293.15 && step.temperatureK[1] > 293.15);
  assert.ok(Math.abs(step.diagnostics.relativeEnergyError) <= 1e-12);
  assert.throws(() => op.step(step.temperatureK, 51), /time step/);
});

test("checkerboard circulation mode exhibits first-order temporal convergence", (t) => {
  const grid = box(2, 2, 1, 1);
  const op = createSealedThermalAdvection(grid, circulation(grid));
  const initial = new Float64Array([303.15, 283.15, 283.15, 303.15]);
  const exact = initial.map((value) => 293.15 + (value - 293.15) * Math.exp(-2));
  const errors = [];
  for (const steps of [10, 20, 40]) {
    errors.push(rms(evolve(op, initial, steps, 1 / steps).field, exact));
  }
  const ratios = [errors[0] / errors[1], errors[1] / errors[2]];
  t.diagnostic(JSON.stringify({ kind: "advection-temporal", errorsK: errors, ratios }));
  for (const ratio of ratios) assert.ok(ratio >= 1.8 && ratio <= 2.2);
});

test("steady manufactured isotherms converge under joint spatial and temporal refinement", (t) => {
  const errors = [];
  const energyErrors = [];
  for (const n of [8, 16, 32]) {
    const grid = box(1, 1, 0.01, 1 / n);
    assert.deepEqual(grid.shape, [n, n, 1]);
    const mac = createSealedMacOperators(grid);
    const u = mac.zeroFaceField();
    const h = 1 / n;
    const psi = (i, j) =>
      i === 0 || j === 0 || i === n || j === n
        ? 0
        : Math.sin((Math.PI * i) / n) * Math.sin((Math.PI * j) / n);
    for (let j = 0; j < n; j++) {
      for (let i = 1; i < n; i++) {
        u.x[grid.faceIndex("x", i, j, 0)] = (psi(i, j + 1) - psi(i, j)) / h;
      }
    }
    for (let j = 1; j < n; j++) {
      for (let i = 0; i < n; i++) {
        u.y[grid.faceIndex("y", i, j, 0)] = -(psi(i + 1, j) - psi(i, j)) / h;
      }
    }
    const op = createSealedThermalAdvection(grid, u);
    const average = Math.sin(Math.PI / (2 * n)) / (Math.PI / (2 * n));
    const initial = Float64Array.from({ length: grid.cellCount }, (_, index) => {
      const [x, y] = grid.cellCenterM(index);
      return 293.15 + 10 * average ** 2 * Math.sin(Math.PI * x) * Math.sin(Math.PI * y);
    });
    const result = evolve(op, initial, n, 0.1 / n);
    errors.push(rms(result.field, initial));
    energyErrors.push(result.maxEnergyError);
  }
  const ratios = [errors[0] / errors[1], errors[1] / errors[2]];
  t.diagnostic(
    JSON.stringify({ kind: "advection-joint-refinement", errorsK: errors, ratios, energyErrors }),
  );
  for (const ratio of ratios) assert.ok(ratio >= 1.6 && ratio <= 2.3);
});

test("invalid velocities, fields and unstable steps are rejected without mutation", () => {
  const grid = box(2, 2, 1, 1);
  const u = circulation(grid);
  const op = createSealedThermalAdvection(grid, u);
  const input = new Float64Array([280, 290, 300, 310]);
  for (const dt of [-1, NaN, Infinity, 1.001]) {
    assert.throws(() => op.step(input, dt));
  }
  for (const field of [
    new Float32Array(input),
    new Float64Array(1),
    new Float64Array([280, 290, 300, 0]),
    new Float64Array([280, 290, 300, NaN]),
  ]) {
    assert.throws(() => op.step(field, 0));
  }
  assert.deepEqual([...input], [280, 290, 300, 310]);
  const invalid = createSealedMacOperators(grid).zeroFaceField();
  invalid.x[0] = 0.01;
  assert.throws(() => createSealedThermalAdvection(grid, invalid), /sealed boundary/);
  invalid.x[0] = 0;
  invalid.x[1] = 1;
  assert.throws(() => createSealedThermalAdvection(grid, invalid), /near-solenoidal/);
  invalid.x[1] = NaN;
  assert.throws(() => createSealedThermalAdvection(grid, invalid), /Nonfinite/);
});

test("captured velocity and returned fields have independent ownership", () => {
  const grid = box(2, 2, 1, 1);
  const u = circulation(grid);
  const op = createSealedThermalAdvection(grid, u);
  const input = new Float64Array([280, 290, 300, 310]);
  const expected = op.step(input, 0.25);
  u.x.fill(0);
  u.y.fill(0);
  const result = op.step(input, 0.25);
  assert.deepEqual(result, expected);
  assert.ok(Object.isFrozen(op) && Object.isFrozen(result) && Object.isFrozen(result.diagnostics));
  result.temperatureK.fill(1);
  assert.deepEqual(op.step(input, 0.25), expected);
});
