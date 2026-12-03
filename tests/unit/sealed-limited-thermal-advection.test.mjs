import test from "node:test";
import assert from "node:assert/strict";
import { scenarioBuildingKey } from "../../dist/packages/domain/src/index.js";
import { createSealedMacGrid } from "../../dist/packages/mesh/src/index.js";
import {
  createSealedLimitedThermalAdvection,
  createSealedMacOperators,
  createSealedThermalAdvection,
} from "../../dist/packages/physics/src/index.js";

function box(widthM, depthM, heightM, cellSizeM) {
  const building = {
    schemaVersion: 1,
    id: "limited-box",
    heightM,
    rooms: [{ id: "room", xM: 0, yM: 0, widthM, depthM }],
    openings: [],
  };
  const scenario = {
    schemaVersion: 1,
    buildingId: building.id,
    buildingKey: scenarioBuildingKey(building),
    roomTemperatures: [{ roomId: "room", temperatureK: 300 }],
    exteriorTemperatureK: 280,
    openingStates: [],
    mesh: { cellSizeM },
    time: { durationS: 1, maxStepS: 1 },
  };
  return createSealedMacGrid(building, scenario);
}

function cycle(grid) {
  const u = createSealedMacOperators(grid).zeroFaceField();
  const [dx, dy] = grid.spacingM;
  u.x[grid.faceIndex("x", 1, 0, 0)] = dx;
  u.y[grid.faceIndex("y", 1, 1, 0)] = dy;
  u.x[grid.faceIndex("x", 1, 1, 0)] = -dx;
  u.y[grid.faceIndex("y", 0, 1, 0)] = -dy;
  return u;
}

function carrier(grid, psi) {
  const [nx, ny] = grid.shape;
  const [dx, dy] = grid.spacingM;
  const u = createSealedMacOperators(grid).zeroFaceField();
  for (let j = 0; j < ny; j++) {
    for (let i = 1; i < nx; i++) {
      u.x[grid.faceIndex("x", i, j, 0)] = (psi(i, j + 1) - psi(i, j)) / dy;
    }
  }
  for (let j = 1; j < ny; j++) {
    for (let i = 0; i < nx; i++) {
      u.y[grid.faceIndex("y", i, j, 0)] = -(psi(i + 1, j) - psi(i, j)) / dx;
    }
  }
  return u;
}

function rms(a, b) {
  return Math.sqrt(a.reduce((sum, value, i) => sum + (value - b[i]) ** 2, 0) / a.length);
}

function evolve(op, initial, steps, dt) {
  let field = initial;
  let limitedFaces = 0;
  let maxRelativeEnergyError = 0;
  for (let i = 0; i < steps; i++) {
    const result = op.step(field, dt);
    field = result.temperatureK;
    maxRelativeEnergyError = Math.max(
      maxRelativeEnergyError,
      Math.abs(result.diagnostics.relativeEnergyError),
    );
    for (const stage of result.diagnostics.stages ?? []) {
      limitedFaces += stage.limitedFaces;
      assert.ok(stage.appliedTransferK <= stage.requestedTransferK + 1e-10);
    }
  }
  assert.ok(maxRelativeEnergyError <= 1e-12);
  return { field, limitedFaces, maxRelativeEnergyError };
}

test("bounded conservative corrections preserve sharp-front extrema and ownership at CFL=1", () => {
  const grid = box(2.4, 2, 0.4, 1.2);
  const u = cycle(grid);
  const op = createSealedLimitedThermalAdvection(grid, u);
  assert.equal(op.maxAllowedStepS, 1);
  const initial = new Float64Array([280, 320, 280, 320]);
  const first = op.step(initial, 1);
  assert.ok(first.diagnostics.stages.some((stage) => stage.limitedFaces > 0));
  const result = evolve(op, initial, 40, 1);
  assert.ok(Math.min(...result.field) >= 280 - 1e-10);
  assert.ok(Math.max(...result.field) <= 320 + 1e-10);
  assert.deepEqual(initial, new Float64Array([280, 320, 280, 320]));
  u.x.fill(0);
  u.y.fill(0);
  assert.deepEqual(op.step(initial, 1), first);
  const copy = op.step(initial, 1);
  copy.temperatureK.fill(0);
  assert.deepEqual(op.step(initial, 1), first);
  assert.equal(first.diagnostics.boundaryThermalPowerW, 0);
});

test("rest, uniform states, invalid inputs and CFL use explicit reference safeguards", () => {
  const grid = box(2, 2, 1, 1);
  const initial = new Float64Array([300, 310, 290, 300]);
  const op = createSealedLimitedThermalAdvection(grid, cycle(grid));
  assert.deepEqual(op.step(initial, 0).temperatureK, initial);
  const uniform = new Float64Array(4).fill(300);
  assert.deepEqual(op.step(uniform, 0.25).temperatureK, uniform);
  const rest = createSealedLimitedThermalAdvection(
    grid,
    createSealedMacOperators(grid).zeroFaceField(),
  );
  assert.deepEqual(rest.step(initial, 100).temperatureK, initial);
  for (const dt of [-1, NaN, Infinity, 1.01]) assert.throws(() => op.step(initial, dt));
  assert.throws(() => op.step(new Float64Array(1), 0.25));
  assert.throws(() => op.step(new Float64Array([300, 310, 290, 0]), 0.25));
  const invalid = createSealedMacOperators(grid).zeroFaceField();
  invalid.x[0] = 1;
  assert.throws(() => createSealedLimitedThermalAdvection(grid, invalid), /sealed/);
  invalid.x[0] = 0;
  invalid.x[1] = 1;
  assert.throws(() => createSealedLimitedThermalAdvection(grid, invalid), /near-solenoidal/);
});

test("unlimited centered four-cell mode exhibits second-order temporal convergence", (t) => {
  const grid = box(2, 2, 1, 1);
  const op = createSealedLimitedThermalAdvection(grid, cycle(grid));
  const initial = new Float64Array([300, 310, 290, 300]);
  const duration = 0.25;
  const exact = new Float64Array([
    300 - 10 * Math.sin(duration),
    300 + 10 * Math.cos(duration),
    300 - 10 * Math.cos(duration),
    300 + 10 * Math.sin(duration),
  ]);
  const errors = [];
  for (const steps of [4, 8, 16]) {
    const result = evolve(op, initial, steps, duration / steps);
    assert.equal(result.limitedFaces, 0);
    errors.push(rms(result.field, exact));
  }
  const ratios = [errors[0] / errors[1], errors[1] / errors[2]];
  for (const ratio of ratios) assert.ok(ratio >= 3.5 && ratio <= 4.5);
  t.diagnostic(JSON.stringify({ kind: "limited-advection-temporal", errors, ratios }));
});

test("stationary manufactured streamfunction is preserved rather than numerically mixed", () => {
  const n = 16;
  const grid = box(1, 1, 0.01, 1 / n);
  const psi = (i, j) =>
    i === 0 || j === 0 || i === n || j === n
      ? 0
      : Math.sin((Math.PI * i) / n) * Math.sin((Math.PI * j) / n);
  const u = carrier(grid, psi);
  const average = Math.sin(Math.PI / (2 * n)) / (Math.PI / (2 * n));
  const field = Float64Array.from({ length: grid.cellCount }, (_, index) => {
    const [x, y] = grid.cellCenterM(index);
    return 293.15 + 10 * average ** 2 * Math.sin(Math.PI * x) * Math.sin(Math.PI * y);
  });
  const result = evolve(createSealedLimitedThermalAdvection(grid, u), field, n, 0.1 / n);
  assert.ok(rms(result.field, field) <= 1e-10);
  assert.ok(
    rms(evolve(createSealedThermalAdvection(grid, u), field, n, 0.1 / n).field, field) > 0.1,
  );
});

const nodes = [-0.8611363115940526, -0.3399810435848563, 0.3399810435848563, 0.8611363115940526];
const weights = [0.34785484513745385, 0.6521451548625461, 0.6521451548625461, 0.34785484513745385];

function rotationAverages(grid, time) {
  const cx = 0.5 + 0.12 * Math.cos(time);
  const cy = 0.5 + 0.12 * Math.sin(time);
  const [dx, dy] = grid.spacingM;
  return Float64Array.from({ length: grid.cellCount }, (_, index) => {
    const [x, y] = grid.cellCenterM(index);
    let sum = 0;
    for (let a = 0; a < 4; a++) {
      for (let b = 0; b < 4; b++) {
        const px = x + 0.5 * dx * nodes[a];
        const py = y + 0.5 * dy * nodes[b];
        const q = Math.max(0, 1 - ((px - cx) ** 2 + (py - cy) ** 2) / 0.22 ** 2);
        sum += (weights[a] * weights[b] * 10 * q ** 4) / 4;
      }
    }
    return 300 + sum;
  });
}

test("smooth rotating compact temperature perturbation improves joint refinement", (t) => {
  const errors = [];
  const donorErrors = [];
  const limitedFaces = [];
  for (const n of [16, 32, 64]) {
    const grid = box(1, 1, 0.01, 1 / n);
    const inner = 0.38 ** 2;
    const outer = 0.49 ** 2;
    const psi = (i, j) => {
      const radiusSquared = (i / n - 0.5) ** 2 + (j / n - 0.5) ** 2;
      if (radiusSquared >= outer) return 0;
      if (radiusSquared <= inner) return (outer - inner) / 6 + 0.5 * (inner - radiusSquared);
      return (outer - radiusSquared) ** 3 / (6 * (outer - inner) ** 2);
    };
    const u = carrier(grid, psi);
    const initial = rotationAverages(grid, 0);
    const exact = rotationAverages(grid, 0.25);
    const result = evolve(createSealedLimitedThermalAdvection(grid, u), initial, n, 0.25 / n);
    const donor = evolve(createSealedThermalAdvection(grid, u), initial, n, 0.25 / n);
    errors.push(rms(result.field, exact));
    donorErrors.push(rms(donor.field, exact));
    limitedFaces.push(result.limitedFaces);
    assert.ok(errors.at(-1) < donorErrors.at(-1));
  }
  const ratios = [errors[0] / errors[1], errors[1] / errors[2]];
  for (const ratio of ratios) assert.ok(ratio >= 2.5);
  t.diagnostic(
    JSON.stringify({
      kind: "limited-advection-rotation",
      errors,
      donorErrors,
      ratios,
      limitedFaces,
    }),
  );
});
