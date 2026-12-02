import test from "node:test";
import assert from "node:assert/strict";
import { scenarioBuildingKey } from "../../dist/packages/domain/src/index.js";
import { createSealedMacGrid } from "../../dist/packages/mesh/src/index.js";
import {
  createSealedMacOperators,
  createSealedViscosity,
} from "../../dist/packages/physics/src/index.js";

const axes = ["x", "y", "z"];
const rho = 1.2;
const nu = 0.01;

function box(widthM, depthM, heightM, cellSizeM) {
  const building = {
    schemaVersion: 1,
    id: "viscosity-box",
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

function mode(grid) {
  const u = createSealedMacOperators(grid).zeroFaceField();
  for (const axis of axes) {
    for (let i = 0; i < u[axis].length; i++) {
      const face = grid.faceInfo(axis, i);
      if (face.boundary === "sealed") continue;
      u[axis][i] = face.centerM.reduce(
        (product, x, a) => product * Math.sin((Math.PI * x) / grid.lengthsM[a]),
        1,
      );
    }
  }
  return u;
}

function eigenvalue(grid) {
  return grid.shape.reduce(
    (sum, n, a) => sum + (4 * nu * Math.sin(Math.PI / (2 * n)) ** 2) / grid.spacingM[a] ** 2,
    0,
  );
}

function wallsAreZero(grid, velocity) {
  for (const axis of axes) {
    for (let i = 0; i < velocity[axis].length; i++) {
      if (grid.faceInfo(axis, i).boundary === "sealed") assert.equal(velocity[axis][i], 0);
    }
  }
}

function rmsError(grid, field, initial, factor) {
  let square = 0;
  let count = 0;
  for (const axis of axes) {
    for (let i = 0; i < field[axis].length; i++) {
      if (grid.faceInfo(axis, i).boundary === "sealed") continue;
      square += (field[axis][i] - factor * initial[axis][i]) ** 2;
      count++;
    }
  }
  return Math.sqrt(square / count);
}

test("single active face includes both tangential walls, with exact stationary wall normals", () => {
  const grid = box(2, 1, 1, 1);
  const u = createSealedMacOperators(grid).zeroFaceField();
  u.x[1] = 2;
  const op = createSealedViscosity(grid, 0.1, rho);
  near(op.maxStableStepS, 1);
  const result = op.step(u, 0.5);
  near(result.velocity.x[1], 1);
  near(result.diagnostics.initialKineticEnergyJ, 2.4);
  near(result.diagnostics.finalKineticEnergyJ, 0.6);
  near(result.diagnostics.kineticEnergyChangeJ, -1.8);
  near(op.step(u, op.maxStableStepS).velocity.x[1], 0);
  wallsAreZero(grid, result.velocity);
  assert.throws(() => op.step(u, 1.001), /time step/);
  assert.equal(u.x[1], 2);
});

test("zero viscosity or zero time and a one-cell enclosure preserve fields", () => {
  const grid = box(2, 2, 1, 1);
  const u = mode(grid);
  const disabled = createSealedViscosity(grid, 0, rho);
  assert.equal(disabled.maxStableStepS, Infinity);
  assert.deepEqual(disabled.step(u, 1e100).velocity, u);
  assert.deepEqual(createSealedViscosity(grid, nu, rho).step(u, 0).velocity, u);
  const single = box(1, 1, 1, 2);
  const zero = createSealedMacOperators(single).zeroFaceField();
  const op = createSealedViscosity(single, nu, rho);
  assert.equal(op.maxStableStepS, Infinity);
  assert.deepEqual(op.step(zero, 100).velocity, zero);
});

test("anisotropic staggered sine modes obey the discrete no-slip eigenvalue", () => {
  for (const grid of [box(4, 3, 2.6, 0.7), box(2, 2, 0.4, 1)]) {
    const u = mode(grid);
    const op = createSealedViscosity(grid, nu, rho);
    const dt = op.maxStableStepS / 3;
    const result = op.step(u, dt);
    const factor = 1 - dt * eigenvalue(grid);
    for (const axis of axes) {
      result.velocity[axis].forEach((value, i) => near(value, factor * u[axis][i]));
    }
    wallsAreZero(grid, result.velocity);
  }
});

test("stable viscous predictor dissipates energy and cannot increase maximum component", (t) => {
  const grid = box(4, 3, 2.6, 0.7);
  const u = createSealedMacOperators(grid).zeroFaceField();
  for (const axis of axes) {
    for (let i = 0; i < u[axis].length; i++) {
      if (grid.faceInfo(axis, i).boundary === "interior") u[axis][i] = ((i * 13) % 17) - 8;
    }
  }
  const op = createSealedViscosity(grid, nu, rho);
  let field = u;
  const diagnostics = [];
  for (let i = 0; i < 10; i++) {
    const result = op.step(field, op.maxStableStepS);
    const d = result.diagnostics;
    assert.ok(d.finalKineticEnergyJ <= d.initialKineticEnergyJ * (1 + 1e-10));
    assert.ok(d.maxFinalAbsComponentMps <= d.maxInitialAbsComponentMps + 1e-10);
    wallsAreZero(grid, result.velocity);
    field = result.velocity;
    diagnostics.push(d);
  }
  assert.ok(diagnostics[9].finalKineticEnergyJ < diagnostics[0].initialKineticEnergyJ);
  t.diagnostic(
    JSON.stringify({
      kind: "viscosity-dissipation",
      initialEnergyJ: diagnostics[0].initialKineticEnergyJ,
      finalEnergyJ: diagnostics[9].finalKineticEnergyJ,
      maxStableStepS: op.maxStableStepS,
    }),
  );
});

test("isolated viscous Laplacian converges at second order in space", (t) => {
  const errors = [];
  for (const n of [8, 16, 32]) {
    const grid = box(1, 1, 1, 1 / n);
    const u = mode(grid);
    const op = createSealedViscosity(grid, nu, rho);
    const dt = op.maxStableStepS / 2;
    const next = op.step(u, dt).velocity;
    const derivative = Object.fromEntries(
      axes.map((axis) => [axis, u[axis].map((value, i) => (next[axis][i] - value) / dt)]),
    );
    errors.push(rmsError(grid, derivative, u, -3 * nu * Math.PI ** 2));
  }
  const ratios = [errors[0] / errors[1], errors[1] / errors[2]];
  t.diagnostic(JSON.stringify({ kind: "viscosity-spatial", n: [8, 16, 32], errors, ratios }));
  for (const ratio of ratios) assert.ok(ratio >= 3.5 && ratio <= 4.5);
});

test("explicit viscosity converges at first order in time against semi-discrete decay", (t) => {
  const grid = box(1, 1, 1, 0.25);
  const u = mode(grid);
  const op = createSealedViscosity(grid, nu, rho);
  const exactFactor = Math.exp(-eigenvalue(grid));
  const errors = [];
  for (const steps of [10, 20, 40]) {
    let field = u;
    for (let i = 0; i < steps; i++) field = op.step(field, 1 / steps).velocity;
    errors.push(rmsError(grid, field, u, exactFactor));
  }
  const ratios = [errors[0] / errors[1], errors[1] / errors[2]];
  t.diagnostic(JSON.stringify({ kind: "viscosity-temporal", errorsMps: errors, ratios }));
  for (const ratio of ratios) assert.ok(ratio >= 1.8 && ratio <= 2.2);
});

test("invalid inputs and wall leakage are rejected without changing the predictor", () => {
  const grid = box(2, 2, 1, 1);
  const u = mode(grid);
  const original = Object.fromEntries(axes.map((axis) => [axis, new Float64Array(u[axis])]));
  for (const k of [-1, NaN, Infinity, Number.MAX_VALUE]) {
    assert.throws(() => createSealedViscosity(grid, k, rho));
  }
  for (const density of [0, -1, NaN, Infinity]) {
    assert.throws(() => createSealedViscosity(grid, nu, density));
  }
  const op = createSealedViscosity(grid, nu, rho);
  for (const dt of [-1, NaN, Infinity, op.maxStableStepS * 1.001]) {
    assert.throws(() => op.step(u, dt));
  }
  assert.throws(() => op.step({ ...u, x: new Float64Array(1) }, 0));
  assert.throws(() => op.step({ ...u, x: new Float32Array(u.x) }, 0));
  assert.deepEqual(u, original);
  const invalid = createSealedMacOperators(grid).zeroFaceField();
  invalid.x[0] = 0.1;
  assert.throws(() => op.step(invalid, 0), /sealed boundary/);
  invalid.x[0] = 0;
  invalid.x[1] = NaN;
  assert.throws(() => op.step(invalid, 0), /Nonfinite/);
});

test("repeated steps are deterministic and returned arrays do not alias input", () => {
  const grid = box(2, 2, 1, 1);
  const u = mode(grid);
  const op = createSealedViscosity(grid, nu, rho);
  const expected = op.step(u, 0.1);
  const result = op.step(u, 0.1);
  assert.deepEqual(result, expected);
  assert.ok(Object.isFrozen(op) && Object.isFrozen(result) && Object.isFrozen(result.diagnostics));
  result.velocity.x.fill(42);
  assert.deepEqual(op.step(u, 0.1), expected);
});
