import test from "node:test";
import assert from "node:assert/strict";
import { scenarioBuildingKey } from "../../dist/packages/domain/src/index.js";
import { createSealedMacGrid } from "../../dist/packages/mesh/src/index.js";
import {
  createSealedMacOperators,
  createSealedMomentumAdvection,
  createSealedThermalAdvection,
  projectSealedVelocity,
} from "../../dist/packages/physics/src/index.js";

const axes = ["x", "y", "z"];
const rho = 1.2;

function box(widthM, depthM, heightM, cellSizeM) {
  const building = {
    schemaVersion: 1,
    id: "momentum-box",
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

function fieldNear(a, b, factor = 1) {
  for (const axis of axes) a[axis].forEach((value, i) => near(value, factor * b[axis][i]));
}

function loop(grid) {
  const u = createSealedMacOperators(grid).zeroFaceField();
  const [dx, dy] = grid.spacingM;
  u.x[grid.faceIndex("x", 1, 0, 0)] = dx;
  u.x[grid.faceIndex("x", 1, 1, 0)] = -dx;
  u.y[grid.faceIndex("y", 1, 1, 0)] = dy;
  u.y[grid.faceIndex("y", 0, 1, 0)] = -dy;
  return u;
}

function wallsAreZero(grid, field) {
  for (const axis of axes) {
    for (let i = 0; i < field[axis].length; i++) {
      if (grid.faceInfo(axis, i).boundary === "sealed") assert.equal(field[axis][i], 0);
    }
  }
}

function vortex(grid) {
  const [nx, ny] = grid.shape;
  const [dx, dy] = grid.spacingM;
  function psi(i, j) {
    if (i === 0 || j === 0 || i === nx || j === ny) return 0;
    return Math.sin((Math.PI * i) / nx) ** 2 * Math.sin((Math.PI * j) / ny) ** 2;
  }
  const u = createSealedMacOperators(grid).zeroFaceField();
  for (const axis of ["x", "y"]) {
    for (let l = 0; l < u[axis].length; l++) {
      const {
        coordinates: [i, j],
        boundary,
      } = grid.faceInfo(axis, l);
      if (boundary === "sealed") continue;
      u[axis][l] =
        axis === "x" ? (psi(i, j + 1) - psi(i, j)) / dy : -(psi(i + 1, j) - psi(i, j)) / dx;
    }
  }
  return u;
}

function exactRate(axis, x, y) {
  const p = Math.PI;
  const sx2 = Math.sin(p * x) ** 2;
  const sy2 = Math.sin(p * y) ** 2;
  const sx = Math.sin(2 * p * x);
  const sy = Math.sin(2 * p * y);
  const u = p * sx2 * sy;
  const v = -p * sx * sy2;
  return axis === "x"
    ? -(u * p ** 2 * sx * sy + v * 2 * p ** 2 * sx2 * Math.cos(2 * p * y))
    : -(-u * 2 * p ** 2 * Math.cos(2 * p * x) * sy2 - v * p ** 2 * sx * sy);
}

test("four-cell circulation has analytic dual rates and dissipates under self-advection", () => {
  for (const grid of [box(2, 2, 1, 1), box(2, 1.6, 0.4, 1)]) {
    const u = loop(grid);
    const op = createSealedMomentumAdvection(grid, u, rho);
    near(op.maxPrimalDivergencePerS, 0);
    near(op.maxDualDivergencePerS, 0);
    near(op.maxOutgoingRatePerS, 0.5);
    near(op.maxAllowedStepS, 2);
    const result = op.step(u, 0.1);
    fieldNear(result.velocity, u, 0.95);
    near(result.diagnostics.finalKineticEnergyJ / result.diagnostics.initialKineticEnergyJ, 0.9025);
    wallsAreZero(grid, result.velocity);
    fieldNear(op.step(u, 2).velocity, u, 0);
    assert.throws(() => op.step(u, 2.001), /time step/);
  }
});

test("signed transport to constrained normal nodes accounts for active momentum exchange", () => {
  const grid = box(2, 2, 1, 1);
  const u = loop(grid);
  const w = createSealedMacOperators(grid).zeroFaceField();
  w.x[grid.faceIndex("x", 1, 0, 0)] = 2;
  w.x[grid.faceIndex("x", 1, 1, 0)] = -3;
  const result = createSealedMomentumAdvection(grid, u, rho).step(w, 0.5);
  fieldNear(result.velocity, w, 0.75);
  const d = result.diagnostics;
  near(d.initialMomentumKgMps[0], -1.2);
  near(d.finalMomentumKgMps[0], -0.9);
  near(d.constraintExchangeKgMps[0], 0.3);
  d.momentumErrorKgMps.forEach((v) => near(v, 0));
  assert.ok(d.finalKineticEnergyJ < d.initialKineticEnergyJ);
  wallsAreZero(grid, result.velocity);
});

test("zero carrier, zero time and one-cell cases preserve valid transported fields", () => {
  const grid = box(2, 2, 1, 1);
  const mac = createSealedMacOperators(grid);
  const u = loop(grid);
  const zeroCarrier = createSealedMomentumAdvection(grid, mac.zeroFaceField(), rho);
  assert.equal(zeroCarrier.maxAllowedStepS, Infinity);
  assert.deepEqual(zeroCarrier.step(u, 100).velocity, u);
  assert.deepEqual(createSealedMomentumAdvection(grid, u, rho).step(u, 0).velocity, u);
  const one = box(1, 1, 1, 2);
  const zero = createSealedMacOperators(one).zeroFaceField();
  const op = createSealedMomentumAdvection(one, zero, rho);
  assert.equal(op.maxAllowedStepS, Infinity);
  assert.deepEqual(op.step(zero, 100).velocity, zero);
});

test("frozen momentum transport converges at first order in time", (t) => {
  const grid = box(2, 2, 1, 1);
  const u = loop(grid);
  const op = createSealedMomentumAdvection(grid, u, rho);
  const errors = [];
  for (const n of [10, 20, 40]) {
    let w = u;
    for (let i = 0; i < n; i++) w = op.step(w, 1 / n).velocity;
    errors.push(Math.abs(w.x[1] - Math.exp(-0.5)));
  }
  const ratios = [errors[0] / errors[1], errors[1] / errors[2]];
  t.diagnostic(JSON.stringify({ kind: "momentum-temporal", errorsMps: errors, ratios }));
  for (const ratio of ratios) assert.ok(ratio >= 1.8 && ratio <= 2.2);
});

test("manufactured staggered vortex advection converges to the continuous rate", (t) => {
  const errors = [];
  for (const n of [8, 16, 32]) {
    const grid = box(1, 1, 0.01, 1 / n);
    const u = vortex(grid);
    const op = createSealedMomentumAdvection(grid, u, rho);
    assert.ok(op.maxPrimalDivergencePerS < 1e-10);
    assert.ok(op.maxDualDivergencePerS < 1e-10);
    const dt = 0.2 * op.maxAllowedStepS;
    const next = op.step(u, dt).velocity;
    let sum = 0;
    let count = 0;
    for (const axis of ["x", "y"]) {
      for (let i = 0; i < next[axis].length; i++) {
        const face = grid.faceInfo(axis, i);
        if (face.boundary === "sealed") continue;
        const [x, y] = face.centerM;
        const derivative = (next[axis][i] - u[axis][i]) / dt;
        sum += (derivative - exactRate(axis, x, y)) ** 2;
        count++;
      }
    }
    errors.push(Math.sqrt(sum / count));
  }
  const ratios = [errors[0] / errors[1], errors[1] / errors[2]];
  t.diagnostic(JSON.stringify({ kind: "momentum-spatial", n: [8, 16, 32], errors, ratios }));
  for (const ratio of ratios) assert.ok(ratio >= 1.6 && ratio <= 2.4);
});

test("3D carrier from superposed planar loops respects the dual energy and balance bounds", (t) => {
  const grid = box(2, 1.6, 1.4, 1);
  const mac = createSealedMacOperators(grid);
  const u = mac.zeroFaceField();
  const [dx, dy, dz] = grid.spacingM;
  u.x[grid.faceIndex("x", 1, 0, 0)] = 2 * dx;
  u.y[grid.faceIndex("y", 1, 1, 0)] = dy;
  u.x[grid.faceIndex("x", 1, 1, 0)] = -dx;
  u.y[grid.faceIndex("y", 0, 1, 0)] = -dy;
  u.z[grid.faceIndex("z", 1, 0, 1)] = dz;
  u.x[grid.faceIndex("x", 1, 0, 1)] = -dx;
  u.z[grid.faceIndex("z", 0, 0, 1)] = -dz;
  const op = createSealedMomentumAdvection(grid, u, rho);
  near(op.maxPrimalDivergencePerS, 0);
  near(op.maxDualDivergencePerS, 0);
  const result = op.step(u, op.maxAllowedStepS);
  wallsAreZero(grid, result.velocity);
  const d = result.diagnostics;
  assert.ok(d.finalKineticEnergyJ <= d.initialKineticEnergyJ);
  assert.ok(d.finalMaxAbsComponentMps <= d.initialMaxAbsComponentMps);
  d.momentumErrorKgMps.forEach((v) => near(v, 0));
  t.diagnostic(JSON.stringify({ kind: "momentum-3d", ...d }));
});

test("invalid carrier and transported fields, density and time fail without mutation", () => {
  const grid = box(2, 2, 1, 1);
  const u = loop(grid);
  for (const density of [0, -1, NaN, Infinity]) {
    assert.throws(() => createSealedMomentumAdvection(grid, u, density));
  }
  const mac = createSealedMacOperators(grid);
  const invalid = mac.zeroFaceField();
  invalid.x[1] = 1;
  assert.throws(() => createSealedMomentumAdvection(grid, invalid, rho), /solenoidal/);
  invalid.x[0] = 1;
  assert.throws(() => createSealedMomentumAdvection(grid, invalid, rho), /sealed boundary/);
  const op = createSealedMomentumAdvection(grid, u, rho);
  assert.throws(() => op.step(invalid, 0), /sealed boundary/);
  for (const dt of [-1, NaN, Infinity, 2.01]) assert.throws(() => op.step(u, dt));
  assert.throws(() => op.step({ ...u, x: new Float64Array(1) }, 0));
  assert.throws(() => op.step({ ...u, x: new Float32Array(u.x) }, 0));
  assert.equal(invalid.x[0], 1);
  assert.deepEqual(u, loop(grid));
});

test("operator captures the carrier, returns independent fields and replays deterministically", () => {
  const grid = box(2, 2, 1, 1);
  const carrier = loop(grid);
  const w = loop(grid);
  const op = createSealedMomentumAdvection(grid, carrier, rho);
  const expected = op.step(w, 0.1);
  carrier.x.fill(0);
  carrier.y.fill(0);
  const result = op.step(w, 0.1);
  assert.deepEqual(result, expected);
  result.velocity.x.fill(42);
  assert.deepEqual(op.step(w, 0.1), expected);
  assert.deepEqual(w, loop(grid));
  assert.ok(Object.isFrozen(result.diagnostics.constraintExchangeKgMps));
});

test("pressure correction of a cancelling gradient meets both transport contracts after refinement", (t) => {
  const grid = box(4, 3, 2.6, 0.7);
  const mac = createSealedMacOperators(grid);
  const dt = 0.1;
  for (const scale of [0.1, 1, 10, 100]) {
    const q = Float64Array.from(
      { length: grid.cellCount },
      (_, i) => (scale * (((i * 19 + 3) % 37) - 18)) / 18,
    );
    const predictor = mac.gradient(q);
    const first = projectSealedVelocity(grid, predictor, dt, rho);
    // A pressure solve can pass its relative tolerance yet fail the
    // consumer's absolute bound when nearly all velocity cancels.
    const refinement =
      first.diagnostics.finalMaxDivergencePerS > 1e-10
        ? projectSealedVelocity(grid, first.velocity, dt, rho)
        : null;
    const final = refinement ?? first;
    const thermal = createSealedThermalAdvection(grid, final.velocity);
    const momentum = createSealedMomentumAdvection(grid, final.velocity, rho);
    assert.ok(final.diagnostics.finalMaxDivergencePerS <= 1e-10);
    assert.ok(thermal.maxAllowedStepS >= dt && momentum.maxAllowedStepS >= dt);
    wallsAreZero(grid, final.velocity);
    const potential = first.correctionPotentialM2S.map(
      (value, i) => value + (refinement?.correctionPotentialM2S[i] ?? 0),
    );
    const gradient = mac.gradient(potential);
    for (const axis of axes) {
      final.velocity[axis].forEach((value, i) => {
        near(value, predictor[axis][i] - gradient[axis][i]);
        near(value, 0);
      });
    }
    const temperature = new Float64Array(grid.cellCount).fill(293.15);
    const transported = thermal.step(temperature, dt);
    assert.ok(Math.abs(transported.diagnostics.relativeEnergyError) <= 1e-12);
    momentum.step(final.velocity, dt);
    t.diagnostic(
      JSON.stringify({
        kind: "pressure-transport-compatibility",
        scale,
        firstDivergencePerS: first.diagnostics.finalMaxDivergencePerS,
        finalDivergencePerS: final.diagnostics.finalMaxDivergencePerS,
        refinementIterations: refinement?.diagnostics.iterations ?? 0,
      }),
    );
  }
});

test("momentum mixing separates the analytic constrained-node dissipation", () => {
  const grid = box(2, 2, 1, 1);
  const u = loop(grid);
  const op = createSealedMomentumAdvection(grid, u, rho);
  const d = op.diagnoseNumericalMixing(u);
  assert.deepEqual(d.interiorDissipationW, [0, 0, 0]);
  near(d.constraintAdjacentDissipationW[0], 1.2);
  near(d.constraintAdjacentDissipationW[1], 1.2);
  near(d.constraintAdjacentDissipationW[2], 0);
  near(d.totalConstraintAdjacentDissipationW, 2.4);
  near(d.totalVolumeDefectPowerW, 0);
  near(d.totalKineticEnergyRateW, -2.4);
  assert.ok(Object.isFrozen(d));
  assert.ok(Object.isFrozen(d.kineticEnergyRateW));
  assert.deepEqual(u, loop(grid));
});

function verifyEulerEnergyIdentity(grid, carrier, field) {
  const op = createSealedMomentumAdvection(grid, carrier, rho);
  const d = op.diagnoseNumericalMixing(field);
  const mass = rho * grid.cellVolumeM3;
  for (const fraction of [0, 0.1, 0.5, 1]) {
    const dt = fraction * op.maxAllowedStepS;
    const result = op.step(field, dt);
    let quadratic = 0;
    for (const axis of axes) {
      for (let i = 0; i < field[axis].length; i++) {
        quadratic += 0.5 * mass * (result.velocity[axis][i] - field[axis][i]) ** 2;
      }
    }
    const change =
      result.diagnostics.finalKineticEnergyJ - result.diagnostics.initialKineticEnergyJ;
    near(change, dt * d.totalKineticEnergyRateW + quadratic);
  }
  return d;
}

test("instantaneous momentum power reconstructs Euler energy change without changing the step", () => {
  const grid = box(2, 1.6, 0.4, 1);
  const u = loop(grid);
  const w = createSealedMacOperators(grid).zeroFaceField();
  w.x[grid.faceIndex("x", 1, 0, 0)] = 2;
  w.x[grid.faceIndex("x", 1, 1, 0)] = -3;
  w.y[grid.faceIndex("y", 1, 1, 0)] = -0.5;
  w.y[grid.faceIndex("y", 0, 1, 0)] = 0.25;
  verifyEulerEnergyIdentity(grid, u, w);
  const smooth = box(1, 1, 0.01, 1 / 8);
  const flow = vortex(smooth);
  const d = verifyEulerEnergyIdentity(smooth, flow, flow);
  assert.ok(d.totalInteriorDissipationW > 0);
  assert.ok(d.totalKineticEnergyRateW < 0);
});

test("momentum mixing honors the frozen carrier, zero carrier and malformed fields", () => {
  const grid = box(2, 2, 1, 1);
  const mac = createSealedMacOperators(grid);
  const u = loop(grid);
  const op = createSealedMomentumAdvection(grid, u, rho);
  const w = loop(grid);
  const expected = op.diagnoseNumericalMixing(w);
  u.x.fill(0);
  u.y.fill(0);
  assert.deepEqual(op.diagnoseNumericalMixing(w), expected);
  const zero = createSealedMomentumAdvection(grid, mac.zeroFaceField(), rho);
  assert.equal(zero.diagnoseNumericalMixing(w).totalKineticEnergyRateW, 0);
  assert.throws(() => op.diagnoseNumericalMixing({ ...w, x: new Float64Array(1) }));
  const invalid = loop(grid);
  invalid.x[grid.faceIndex("x", 1, 0, 0)] = NaN;
  assert.throws(() => op.diagnoseNumericalMixing(invalid));
  invalid.x[grid.faceIndex("x", 1, 0, 0)] = 1;
  invalid.x[grid.faceIndex("x", 0, 0, 0)] = 1;
  assert.throws(() => op.diagnoseNumericalMixing(invalid), /sealed boundary/);
});
