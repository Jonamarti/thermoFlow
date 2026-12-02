import test from "node:test";
import assert from "node:assert/strict";
import {
  ADIABATIC_THERMAL_BOUNDARIES,
  inspectThermalBoundaries,
  scenarioBuildingKey,
  THERMAL_SURFACES,
} from "../../dist/packages/domain/src/index.js";
import { createSealedMacGrid } from "../../dist/packages/mesh/src/index.js";
import {
  createSealedDiffusion,
  createThermalBoundaryDiffusion,
} from "../../dist/packages/physics/src/index.js";

const rhoCv = 1.2 * 718;
const conductivity = rhoCv * 0.01;

function box(widthM = 1, depthM = 1, heightM = 1, cellSizeM = 1) {
  const building = {
    schemaVersion: 1,
    id: "thermal-boundary-box",
    heightM,
    rooms: [{ id: "room", xM: 0, yM: 0, widthM, depthM }],
    openings: [],
  };
  return createSealedMacGrid(building, {
    schemaVersion: 1,
    buildingId: building.id,
    buildingKey: scenarioBuildingKey(building),
    roomTemperatures: [{ roomId: "room", temperatureK: 300 }],
    exteriorTemperatureK: 278.15,
    openingStates: [],
    mesh: { cellSizeM },
    time: { durationS: 1, maxStepS: 1 },
  });
}

function config(surfaces) {
  return {
    schemaVersion: 1,
    surfaces: { ...ADIABATIC_THERMAL_BOUNDARIES.surfaces, ...surfaces },
  };
}

function near(value, expected, tolerance = 1e-10) {
  assert.ok(Math.abs(value - expected) <= tolerance, value + " != " + expected);
}

function balance(step) {
  assert.ok(Math.abs(step.relativeEnergyError) <= 1e-12);
  near(
    step.netBoundaryEnergyJ,
    Object.values(step.surfaceEnergyJ).reduce((a, b) => a + b, 0),
  );
}

test("thermal boundary contract is strict, canonical and deeply owned", () => {
  const raw = config({ floor: { kind: "temperature", temperatureK: 310 } });
  const result = inspectThermalBoundaries(raw);
  assert.deepEqual(Object.keys(result.surfaces), THERMAL_SURFACES);
  assert.ok(Object.isFrozen(result.surfaces.floor));
  raw.surfaces.floor.temperatureK = 320;
  assert.equal(result.surfaces.floor.temperatureK, 310);
  assert.throws(() => inspectThermalBoundaries({ ...raw, schemaVersion: 2 }));
  assert.throws(() => inspectThermalBoundaries(config({ floor: { kind: "bad" } })));
  assert.throws(() => inspectThermalBoundaries(config({ floor: { kind: "adiabatic", fluxWm2: 1 } })));
  assert.throws(() => inspectThermalBoundaries(config({ floor: { kind: "temperature", temperatureK: 0 } })));
  assert.throws(() => inspectThermalBoundaries(config({ floor: { kind: "flux", fluxWm2: NaN } })));
  assert.throws(() =>
    inspectThermalBoundaries(
      config({ floor: { kind: "exchange", exteriorTemperatureK: 300, coefficientWm2K: -1 } }),
    ),
  );
  const missing = config({});
  delete missing.surfaces.ceiling;
  assert.throws(() => inspectThermalBoundaries(missing));
});

test("adiabatic default reproduces the original diffusion field exactly", () => {
  const grid = box(4, 3, 2.6, 0.7);
  const original = createSealedDiffusion(grid, conductivity);
  const next = createThermalBoundaryDiffusion(grid, conductivity);
  const t = Float64Array.from({ length: grid.cellCount }, (_, i) => 280 + (i % 31));
  near(next.maxStableStepS, original.maxStableStepS);
  const dt = 0.5 * next.maxStableStepS;
  assert.deepEqual(next.step(t, dt).temperatureK, original.step(t, dt).temperatureK);
  const result = next.step(t, dt);
  assert.equal(result.netBoundaryEnergyJ, 0);
  assert.equal(result.diagnostics.boundaryThermalPowerW, 0);
  balance(result);
});

test("all six surface areas and signs account for prescribed heat even with k=0", () => {
  const grid = box(2, 3, 4, 5);
  const conditions = config({
    xMin: { kind: "flux", fluxWm2: 1 },
    xMax: { kind: "flux", fluxWm2: -2 },
    yMin: { kind: "flux", fluxWm2: 3 },
    yMax: { kind: "flux", fluxWm2: -4 },
    floor: { kind: "flux", fluxWm2: 5 },
    ceiling: { kind: "flux", fluxWm2: -6 },
  });
  const op = createThermalBoundaryDiffusion(grid, 0, conditions);
  const before = new Float64Array([300]);
  const step = op.step(before, 10);
  assert.deepEqual(step.surfaceEnergyJ, {
    xMin: 120,
    xMax: -240,
    yMin: 240,
    yMax: -320,
    floor: 300,
    ceiling: -360,
  });
  assert.equal(step.netBoundaryEnergyJ, -260);
  near(step.temperatureK[0], 300 - 260 / (24 * rhoCv));
  near(step.diagnostics.internalEnergyJ - op.diagnose(before).internalEnergyJ, -260, 1e-8);
  assert.equal(before[0], 300);
  balance(step);
});

test("one-cell half-cell temperature and exterior exchange resistances are independent", () => {
  const grid = box();
  const t = new Float64Array([300]);
  const op = createThermalBoundaryDiffusion(
    grid,
    rhoCv,
    config({
      floor: { kind: "temperature", temperatureK: 310 },
      ceiling: { kind: "exchange", exteriorTemperatureK: 290, coefficientWm2K: 2 * rhoCv },
    }),
  );
  near(op.maxStableStepS, 1 / 3);
  const step = op.step(t, 0.25);
  near(step.temperatureK[0], 302.5);
  near(step.surfaceEnergyJ.floor, 5 * rhoCv);
  near(step.surfaceEnergyJ.ceiling, -2.5 * rhoCv);
  near(step.diagnostics.surfacePowerW.floor, 15 * rhoCv);
  near(step.diagnostics.surfacePowerW.ceiling, -12.5 * rhoCv);
  balance(step);
  assert.throws(() => op.step(t, 0.34), /unstable/);
});

test("exterior reservoir exchange converges in time to an independent one-cell exponential", (t) => {
  const op = createThermalBoundaryDiffusion(
    box(),
    rhoCv,
    config({
      floor: { kind: "exchange", exteriorTemperatureK: 280, coefficientWm2K: 2 * rhoCv },
    }),
  );
  const exact = 280 + 20 * Math.exp(-1);
  const errors = [];
  for (const n of [10, 20, 40]) {
    let field = new Float64Array([300]);
    let energy = 0;
    for (let i = 0; i < n; i++) {
      const step = op.step(field, 1 / n);
      balance(step);
      energy += step.netBoundaryEnergyJ;
      field = step.temperatureK;
    }
    near(op.diagnose(field).internalEnergyJ - 300 * rhoCv, energy, 1e-8);
    errors.push(Math.abs(field[0] - exact));
  }
  const ratios = [errors[0] / errors[1], errors[1] / errors[2]];
  for (const ratio of ratios) assert.ok(ratio > 1.8 && ratio < 2.2);
  t.diagnostic(JSON.stringify({ kind: "boundary-exchange-temporal", errors, ratios }));
});

test("two Dirichlet ends preserve the exact steady linear profile and opposite powers", () => {
  for (const n of [1, 2, 8]) {
    const grid = box(1, 0.01, 0.01, 1 / n);
    const op = createThermalBoundaryDiffusion(
      grid,
      conductivity,
      config({
        xMin: { kind: "temperature", temperatureK: 290 },
        xMax: { kind: "temperature", temperatureK: 310 },
      }),
    );
    const field = Float64Array.from({ length: n }, (_, i) => 290 + (20 * (i + 0.5)) / n);
    const step = op.step(field, op.maxStableStepS * 0.5);
    step.temperatureK.forEach((value, i) => near(value, field[i]));
    near(step.diagnostics.surfacePowerW.xMin, -conductivity * 0.0001 * 20);
    near(step.diagnostics.surfacePowerW.xMax, conductivity * 0.0001 * 20);
    balance(step);
  }
});

test("Dirichlet sine mode converges at second order under joint space-time refinement", (t) => {
  const errors = [];
  for (const n of [8, 16, 32]) {
    const op = createThermalBoundaryDiffusion(
      box(1, 0.01, 0.01, 1 / n),
      conductivity,
      config({
        xMin: { kind: "temperature", temperatureK: 300 },
        xMax: { kind: "temperature", temperatureK: 300 },
      }),
    );
    const average = Math.sin(Math.PI / (2 * n)) / (Math.PI / (2 * n));
    let field = Float64Array.from(
      { length: n },
      (_, i) => 300 + 10 * average * Math.sin((Math.PI * (i + 0.5)) / n),
    );
    const initial = new Float64Array(field);
    const steps = n * n;
    for (let i = 0; i < steps; i++) field = op.step(field, 1 / steps).temperatureK;
    const exact = initial.map((value) => 300 + (value - 300) * Math.exp(-0.01 * Math.PI ** 2));
    errors.push(Math.sqrt(field.reduce((sum, value, i) => sum + (value - exact[i]) ** 2, 0) / n));
  }
  const ratios = [errors[0] / errors[1], errors[1] / errors[2]];
  for (const ratio of ratios) assert.ok(ratio > 3.5 && ratio < 4.5);
  t.diagnostic(JSON.stringify({ kind: "boundary-dirichlet-spatial", errors, ratios }));
});

test("zero transfer, zero step and invalid cooling preserve caller fields", () => {
  const grid = box();
  const field = new Float64Array([300]);
  const boundary = config({
    floor: { kind: "temperature", temperatureK: 350 },
    ceiling: { kind: "exchange", exteriorTemperatureK: 250, coefficientWm2K: 0 },
  });
  const op = createThermalBoundaryDiffusion(grid, 0, boundary);
  assert.equal(op.maxStableStepS, Infinity);
  assert.deepEqual(op.step(field, 10).temperatureK, field);
  const active = createThermalBoundaryDiffusion(grid, conductivity, boundary);
  assert.deepEqual(active.step(field, 0).temperatureK, field);
  const cooling = createThermalBoundaryDiffusion(
    grid,
    0,
    config({ floor: { kind: "flux", fluxWm2: -1e6 } }),
  );
  assert.throws(() => cooling.step(field, 1), /temperature/);
  assert.throws(() => active.step(new Float64Array([NaN]), 0));
  assert.throws(() => active.step(field, -1));
  assert.equal(field[0], 300);
});
