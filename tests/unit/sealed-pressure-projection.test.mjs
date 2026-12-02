import test from "node:test";
import assert from "node:assert/strict";
import { scenarioBuildingKey } from "../../dist/packages/domain/src/index.js";
import { createSealedMacGrid } from "../../dist/packages/mesh/src/index.js";
import {
  createSealedMacOperators,
  projectSealedVelocity,
  MAX_PRESSURE_ITERATIONS,
  MAX_PRESSURE_FACE_VISITS,
} from "../../dist/packages/physics/src/index.js";

const axes = ["x", "y", "z"];
const rho = 1.2;
const dt = 0.1;

function box(widthM, depthM, heightM, cellSizeM) {
  const building = {
    schemaVersion: 1,
    id: "pressure-box",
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

function near(a, b, tolerance = 1e-8) {
  assert.ok(Math.abs(a - b) <= tolerance, a + " != " + b);
}

function fieldNear(a, b, tolerance = 1e-8) {
  for (const axis of axes) a[axis].forEach((value, i) => near(value, b[axis][i], tolerance));
}

function norm(values) {
  return values.reduce((m, v) => Math.max(m, Math.abs(v)), 0);
}

function circulation(op) {
  const u = op.zeroFaceField();
  const g = op.grid;
  u.x[g.faceIndex("x", 1, 0, 0)] = 1;
  u.y[g.faceIndex("y", 1, 1, 0)] = 1;
  u.x[g.faceIndex("x", 1, 1, 0)] = -1;
  u.y[g.faceIndex("y", 0, 1, 0)] = -1;
  return u;
}

function nonuniform(op) {
  const u = op.zeroFaceField();
  for (const axis of axes) {
    for (let i = 0; i < u[axis].length; i++) {
      if (op.grid.faceInfo(axis, i).boundary === "interior") {
        u[axis][i] = (((i * 13 + axis.charCodeAt(0)) % 23) - 11) / 7;
      }
    }
  }
  return u;
}

function checkProjection(op, input, result) {
  const d = result.diagnostics;
  const before = op.divergence(input);
  const after = op.divergence(result.velocity);
  const aq = op.negativeLaplacian(result.correctionPotentialM2S);
  const residual = before.map((v, i) => -v - aq[i]);
  near(norm(after), d.finalMaxDivergencePerS, 1e-12);
  near(norm(residual), d.maxTrueResidualPerS, 1e-12);
  after.forEach((v, i) => near(v, -residual[i], 1e-9));
  assert.ok(norm(after) <= d.tolerancePerS);
  assert.ok(norm(residual) <= d.tolerancePerS);
  near(d.pressureMeanPa, 0);
  near(d.volumeImbalanceM3S, 0, 1e-9);
  assert.ok(d.finalKineticEnergyJ <= d.initialKineticEnergyJ * (1 + 1e-10));
  for (const axis of axes) {
    for (let i = 0; i < result.velocity[axis].length; i++) {
      if (op.grid.faceInfo(axis, i).boundary === "sealed") {
        assert.equal(result.velocity[axis][i], 0);
      }
    }
  }
}

test("zero and already solenoidal fields need no pressure correction, including one cell", () => {
  for (const grid of [box(2, 2, 1, 1), box(2, 2, 1, 10)]) {
    const op = createSealedMacOperators(grid);
    const zero = op.zeroFaceField();
    const result = projectSealedVelocity(grid, zero, dt, rho);
    assert.deepEqual(result.velocity, zero);
    assert.deepEqual(result.pressurePa, new Float64Array(grid.cellCount));
    assert.equal(result.diagnostics.iterations, 0);
    assert.equal(result.diagnostics.finalMaxDivergencePerS, 0);
    assert.notEqual(result.velocity.x, zero.x);
  }
  const grid = box(2, 2, 1, 1);
  const op = createSealedMacOperators(grid);
  const u = circulation(op);
  const result = projectSealedVelocity(grid, u, dt, rho);
  assert.deepEqual(result.velocity, u);
  assert.equal(result.diagnostics.iterations, 0);
  assert.equal(result.diagnostics.initialKineticEnergyJ, result.diagnostics.finalKineticEnergyJ);
  checkProjection(op, u, result);
});

test("two-cell analytic predictor is removed with the correct pressure sign and scale", () => {
  const grid = box(1, 0.3, 0.4, 0.5);
  const op = createSealedMacOperators(grid);
  const u = op.zeroFaceField();
  u.x[grid.faceIndex("x", 1, 0, 0)] = 0.8;
  const result = projectSealedVelocity(grid, u, dt, rho);
  near(result.correctionPotentialM2S[0], -0.2);
  near(result.correctionPotentialM2S[1], 0.2);
  near(result.pressurePa[0], -2.4);
  near(result.pressurePa[1], 2.4);
  fieldNear(result.velocity, op.zeroFaceField());
  assert.equal(result.diagnostics.iterations, 1);
  checkProjection(op, u, result);
});

test("anisotropic three-dimensional manufactured pressure is recovered", (t) => {
  const grid = box(4, 3, 2.6, 0.7);
  const op = createSealedMacOperators(grid);
  const q = Float64Array.from({ length: grid.cellCount }, (_, index) => {
    const [i, j, k] = grid.cellCoordinates(index);
    const [nx, ny, nz] = grid.shape;
    return (
      Math.cos((Math.PI * (i + 0.5)) / nx) *
      Math.cos((Math.PI * (j + 0.5)) / ny) *
      Math.cos((Math.PI * (k + 0.5)) / nz)
    );
  });
  const u = op.gradient(q);
  const result = projectSealedVelocity(grid, u, dt, rho);
  result.pressurePa.forEach((v, i) => near(v, (rho / dt) * q[i]));
  fieldNear(result.velocity, op.zeroFaceField());
  checkProjection(op, u, result);
  t.diagnostic(JSON.stringify({ kind: "pressure-manufactured-3d", ...result.diagnostics }));
});

test("projection preserves circulation and removes only the gradient component", () => {
  const grid = box(3, 3, 1, 1);
  const op = createSealedMacOperators(grid);
  const v = circulation(op);
  const q = Float64Array.from({ length: grid.cellCount }, (_, i) => ((i * 7) % 9) - 4);
  const gradient = op.gradient(q);
  const u = op.zeroFaceField();
  for (const axis of axes) {
    for (let i = 0; i < u[axis].length; i++) u[axis][i] = v[axis][i] + gradient[axis][i];
  }
  const result = projectSealedVelocity(grid, u, dt, rho);
  fieldNear(result.velocity, v);
  result.correctionPotentialM2S.forEach((value, i) => near(value, q[i]));
  checkProjection(op, u, result);
});

test("nonuniform 3D projection verifies balance, residual, orthogonality and replay", (t) => {
  const grid = box(4, 3, 2.6, 0.7);
  const op = createSealedMacOperators(grid);
  const u = nonuniform(op);
  const original = Object.fromEntries(axes.map((axis) => [axis, new Float64Array(u[axis])]));
  const result = projectSealedVelocity(grid, u, dt, rho);
  const repeated = projectSealedVelocity(grid, u, dt, rho);
  assert.deepEqual(repeated, result);
  assert.deepEqual(u, original);
  checkProjection(op, u, result);
  const grad = op.gradient(result.correctionPotentialM2S);
  let inner = 0;
  for (const axis of axes) {
    for (let i = 0; i < grad[axis].length; i++) {
      inner += grid.cellVolumeM3 * result.velocity[axis][i] * grad[axis][i];
    }
  }
  near(inner, 0, 1e-9);
  const again = projectSealedVelocity(grid, result.velocity, dt, rho);
  fieldNear(again.velocity, result.velocity);
  checkProjection(op, result.velocity, again);
  assert.ok(
    Math.abs(again.diagnostics.rhsMeanCorrectionPerS) <=
      again.diagnostics.rhsCompatibilityTolerancePerS,
  );
  t.diagnostic(JSON.stringify({ kind: "pressure-reprojection", ...again.diagnostics }));
  t.diagnostic(JSON.stringify({ kind: "pressure-nonuniform-3d", ...result.diagnostics }));
});

test("time and density scale pressure but not the corrected velocity", () => {
  const grid = box(3, 2, 1, 0.5);
  const op = createSealedMacOperators(grid);
  const u = nonuniform(op);
  const a = projectSealedVelocity(grid, u, 0.1, 1);
  const b = projectSealedVelocity(grid, u, 0.2, 4);
  assert.deepEqual(a.velocity, b.velocity);
  assert.deepEqual(a.correctionPotentialM2S, b.correctionPotentialM2S);
  a.pressurePa.forEach((v, i) => near(b.pressurePa[i], 2 * v));
});

test("independent continuous predictor shows second-order pressure convergence", (t) => {
  const errors = [];
  for (const n of [8, 16, 32]) {
    const grid = box(1, 0.01, 0.01, 1 / n);
    const op = createSealedMacOperators(grid);
    const u = op.zeroFaceField();
    for (let j = 1; j < n; j++) u.x[j] = -Math.PI * Math.sin((Math.PI * j) / n);
    const result = projectSealedVelocity(grid, u, dt, rho);
    const factor = Math.PI / (2 * n * Math.sin(Math.PI / (2 * n)));
    let error = 0;
    result.correctionPotentialM2S.forEach((value, i) => {
      const exact = Math.cos((Math.PI * (i + 0.5)) / n);
      near(value, factor * exact);
      error += (value - exact) ** 2;
    });
    errors.push(Math.sqrt(error / n));
    checkProjection(op, u, result);
  }
  const ratios = [errors[0] / errors[1], errors[1] / errors[2]];
  t.diagnostic(JSON.stringify({ kind: "pressure-spatial", n: [8, 16, 32], errors, ratios }));
  for (const ratio of ratios) assert.ok(ratio >= 3.5 && ratio <= 4.5);
});

test("invalid inputs, leaks, nonconvergence and work exhaustion fail without mutation", () => {
  const grid = box(4, 3, 2.6, 0.7);
  const op = createSealedMacOperators(grid);
  const u = nonuniform(op);
  const original = Object.fromEntries(axes.map((axis) => [axis, new Float64Array(u[axis])]));
  for (const invalid of [0, -1, NaN, Infinity, Number.MIN_VALUE]) {
    assert.throws(() => projectSealedVelocity(grid, u, invalid, rho));
    assert.throws(() => projectSealedVelocity(grid, u, dt, invalid));
  }
  for (const options of [
    { maxIterations: 0 },
    { maxIterations: MAX_PRESSURE_ITERATIONS + 1 },
    { maxFaceVisits: MAX_PRESSURE_FACE_VISITS + 1 },
    { maxFaceVisits: NaN },
  ]) {
    assert.throws(() => projectSealedVelocity(grid, u, dt, rho, options));
  }
  assert.throws(
    () => projectSealedVelocity(grid, u, dt, rho, { maxIterations: 1 }),
    /did not converge/,
  );
  assert.throws(() => projectSealedVelocity(grid, u, dt, rho, { maxFaceVisits: 1 }), /budget/);
  assert.deepEqual(u, original);
  const leak = op.zeroFaceField();
  leak.x[0] = 0.01;
  assert.throws(() => projectSealedVelocity(grid, leak, dt, rho), /sealed boundary/);
  leak.x[0] = 0;
  leak.x[1] = NaN;
  assert.throws(() => projectSealedVelocity(grid, leak, dt, rho), /Nonfinite/);
});

test("result arrays are independent, with frozen records", () => {
  const grid = box(2, 2, 1, 1);
  const op = createSealedMacOperators(grid);
  const u = nonuniform(op);
  const a = projectSealedVelocity(grid, u, dt, rho);
  const expected = projectSealedVelocity(grid, u, dt, rho);
  assert.ok(Object.isFrozen(a) && Object.isFrozen(a.velocity) && Object.isFrozen(a.diagnostics));
  a.velocity.x.fill(999);
  a.pressurePa.fill(999);
  a.correctionPotentialM2S.fill(999);
  assert.deepEqual(projectSealedVelocity(grid, u, dt, rho), expected);
});
