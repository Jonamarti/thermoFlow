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
  createSealedBoundaryDiffusion,
  createSealedDiffusion,
} from "../../dist/packages/physics/src/index.js";

const volumetricCapacity = 1.2 * 718;
const conductivity = 8.616;

function box(widthM, depthM, heightM, cellSizeM) {
  const building = {
    schemaVersion: 1,
    id: "boundary-box",
    heightM,
    rooms: [{ id: "room", xM: 0, yM: 0, widthM, depthM }],
    openings: [],
  };
  const scenario = {
    schemaVersion: 1,
    buildingId: building.id,
    buildingKey: scenarioBuildingKey(building),
    roomTemperatures: [{ roomId: "room", temperatureK: 300 }],
    exteriorTemperatureK: 278.15,
    openingStates: [],
    mesh: { cellSizeM },
    time: { durationS: 1, maxStepS: 1 },
  };
  return createSealedMacGrid(building, scenario);
}

function boundaries(changes = {}) {
  return { schemaVersion: 1, surfaces: { ...ADIABATIC_THERMAL_BOUNDARIES.surfaces, ...changes } };
}

function near(a, b, tolerance = 1e-10) {
  assert.ok(Math.abs(a - b) <= tolerance, a + " != " + b);
}

test("strict thermal boundary document is canonical, immutable and rejects invalid combinations", () => {
  const input = boundaries({ zMin: { kind: "temperature", temperatureK: 310 } });
  const result = inspectThermalBoundaries(input);
  input.surfaces.zMin.temperatureK = 400;
  assert.equal(result.surfaces.zMin.temperatureK, 310);
  assert.deepEqual(Object.keys(result.surfaces), [...THERMAL_SURFACES]);
  assert.ok(Object.isFrozen(result.surfaces.zMin));
  assert.ok(Object.isFrozen(result.surfaces));
  assert.ok(Object.isFrozen(result));
  for (const value of [
    { kind: "temperature", temperatureK: 0 },
    { kind: "temperature", temperatureK: NaN },
    { kind: "temperature", temperatureK: 300, inwardFluxWm2: 10 },
    { kind: "reservoir", exteriorTemperatureK: 280, heatTransferWm2K: -1 },
    { kind: "flux", inwardFluxWm2: Infinity },
    { kind: "unknown" },
    null,
  ]) {
    assert.throws(() => inspectThermalBoundaries(boundaries({ zMax: value })));
  }
  assert.throws(() => inspectThermalBoundaries({ schemaVersion: 2, surfaces: result.surfaces }));
  assert.throws(() => inspectThermalBoundaries({ schemaVersion: 1, surfaces: {} }));
  assert.throws(() => inspectThermalBoundaries(boundaries({ other: { kind: "adiabatic" } })));
});

test("adiabatic fields exactly reproduce the original diffusion operator", () => {
  const grid = box(2, 1.6, 1.4, 0.7);
  const old = createSealedDiffusion(grid, conductivity);
  const next = createSealedBoundaryDiffusion(grid, conductivity, boundaries());
  const field = Float64Array.from({ length: grid.cellCount }, (_, i) => 295 + i / 3);
  const dt = 0.25 * Math.min(old.maxStableStepS, next.maxStableStepS);
  const result = next.step(field, dt);
  assert.deepEqual(result.temperatureK, old.step(field, dt).temperatureK);
  assert.equal(result.boundaryEnergyJ, 0);
  assert.equal(result.diagnostics.boundaryThermalPowerW, 0);
  assert.ok(Object.values(result.surfaceEnergyJ).every((v) => v === 0));
  result.temperatureK.fill(1);
  assert.equal(field[0], 295);
});

test("six surface laws use the correct area, sign, half-cell resistance and old temperature", () => {
  const grid = box(2, 3, 4, 4);
  const k = 6;
  const op = createSealedBoundaryDiffusion(
    grid,
    k,
    boundaries({
      xMin: { kind: "temperature", temperatureK: 310 },
      xMax: { kind: "temperature", temperatureK: 290 },
      yMin: { kind: "flux", inwardFluxWm2: 8 },
      yMax: { kind: "flux", inwardFluxWm2: -4 },
      zMin: { kind: "reservoir", exteriorTemperatureK: 320, heatTransferWm2K: 3 },
      zMax: { kind: "reservoir", exteriorTemperatureK: 280, heatTransferWm2K: 1.5 },
    }),
  );
  const field = new Float64Array([300]);
  const expected = { xMin: 720, xMax: -720, yMin: 64, yMax: -32, zMin: 180, zMax: -120 };
  const initial = op.diagnose(field);
  for (const s of THERMAL_SURFACES) near(initial.surfaceThermalPowerW[s], expected[s]);
  const result = op.step(field, 2);
  for (const s of THERMAL_SURFACES) {
    near(result.appliedSurfacePowerW[s], expected[s]);
    near(result.surfaceEnergyJ[s], 2 * expected[s]);
  }
  near(result.boundaryEnergyJ, 184);
  near(result.temperatureK[0], 300 + 184 / (volumetricCapacity * 24));
  assert.ok(Math.abs(result.relativeEnergyError) <= 1e-12);
  assert.notEqual(result.diagnostics.boundaryThermalPowerW, initial.boundaryThermalPowerW);
  assert.equal(field[0], 300);
});

test("zero conductivity and zero reservoir coefficient isolate conductive surfaces but not prescribed flux", () => {
  const grid = box(1, 1, 1, 1);
  const spec = boundaries({
    xMin: { kind: "temperature", temperatureK: 330 },
    yMin: { kind: "reservoir", exteriorTemperatureK: 270, heatTransferWm2K: 0 },
    zMin: { kind: "flux", inwardFluxWm2: volumetricCapacity },
  });
  const op = createSealedBoundaryDiffusion(grid, 0, spec);
  const result = op.step(new Float64Array([300]), 2);
  assert.equal(op.maxStableStepS, Infinity);
  near(result.temperatureK[0], 302);
  near(result.boundaryEnergyJ, 2 * volumetricCapacity);
  const insulating = createSealedBoundaryDiffusion(
    grid,
    conductivity,
    boundaries({ xMin: { kind: "reservoir", exteriorTemperatureK: 270, heatTransferWm2K: 0 } }),
  );
  assert.equal(insulating.maxStableStepS, Infinity);
  assert.equal(insulating.step(new Float64Array([300]), 100).temperatureK[0], 300);
});

test("two prescribed face temperatures preserve the exact linear cell-average steady solution", () => {
  for (const n of [4, 8, 16]) {
    const grid = box(1, 0.01, 0.01, 1 / n);
    const op = createSealedBoundaryDiffusion(
      grid,
      conductivity,
      boundaries({
        xMin: { kind: "temperature", temperatureK: 310 },
        xMax: { kind: "temperature", temperatureK: 290 },
      }),
    );
    const field = Float64Array.from({ length: n }, (_, i) => 310 - (20 * (i + 0.5)) / n);
    const result = op.step(field, op.maxStableStepS * 0.5);
    result.temperatureK.forEach((v, i) => near(v, field[i]));
    near(result.appliedSurfacePowerW.xMin, conductivity * 0.0001 * 20);
    near(result.appliedSurfacePowerW.xMax, -conductivity * 0.0001 * 20);
    near(result.boundaryEnergyJ, 0);
  }
});

test("Dirichlet sine mode decay rate converges at second order in space", (t) => {
  const errors = [];
  for (const n of [8, 16, 32]) {
    const grid = box(1, 0.01, 0.01, 1 / n);
    const op = createSealedBoundaryDiffusion(
      grid,
      conductivity,
      boundaries({
        xMin: { kind: "temperature", temperatureK: 300 },
        xMax: { kind: "temperature", temperatureK: 300 },
      }),
    );
    const angle = Math.PI / (2 * n);
    const field = Float64Array.from(
      { length: n },
      (_, i) => 300 + 5 * (Math.sin(angle) / angle) * Math.sin((Math.PI * (i + 0.5)) / n),
    );
    const dt = op.maxStableStepS * 0.25;
    const result = op.step(field, dt);
    const errorsSquared = result.temperatureK.reduce((sum, v, i) => {
      const reference = -0.01 * Math.PI ** 2 * (field[i] - 300);
      return sum + ((v - field[i]) / dt - reference) ** 2;
    }, 0);
    errors.push(Math.sqrt(errorsSquared / n));
  }
  const ratios = [errors[0] / errors[1], errors[1] / errors[2]];
  for (const ratio of ratios) assert.ok(ratio >= 3.8 && ratio <= 4.2);
  t.diagnostic(JSON.stringify({ kind: "boundary-dirichlet-space", errors, ratios }));
});

test("Robin single-cell cooling agrees with exponential reference and first-order time convergence", (t) => {
  const grid = box(1, 1, 1, 1);
  const k = volumetricCapacity / 2;
  const op = createSealedBoundaryDiffusion(
    grid,
    k,
    boundaries({
      xMin: { kind: "reservoir", exteriorTemperatureK: 280, heatTransferWm2K: volumetricCapacity },
    }),
  );
  near(op.maxStableStepS, 2);
  const reference = 280 + 20 * Math.exp(-0.5);
  const errors = [];
  for (const n of [8, 16, 32]) {
    let field = new Float64Array([300]);
    let exchange = 0;
    for (let i = 0; i < n; i++) {
      const next = op.step(field, 1 / n);
      field = next.temperatureK;
      exchange += next.boundaryEnergyJ;
    }
    near(volumetricCapacity * (field[0] - 300), exchange, 1e-8);
    errors.push(Math.abs(field[0] - reference));
  }
  const ratios = [errors[0] / errors[1], errors[1] / errors[2]];
  for (const ratio of ratios) assert.ok(ratio >= 1.9 && ratio <= 2.2);
  t.diagnostic(JSON.stringify({ kind: "boundary-robin-time", errors, ratios, reference }));
});

test("combined boundary rate limits Euler and rejected heat extraction does not mutate the field", () => {
  const grid = box(1, 1, 1, 1);
  const field = new Float64Array([300]);
  const op = createSealedBoundaryDiffusion(
    grid,
    conductivity,
    boundaries({
      xMin: { kind: "temperature", temperatureK: 310 },
      xMax: { kind: "temperature", temperatureK: 310 },
    }),
  );
  near(op.maxStableStepS, 25);
  near(op.step(field, op.maxStableStepS).temperatureK[0], 310);
  assert.throws(() => op.step(field, 25.01), /unstable/);
  const sink = createSealedBoundaryDiffusion(
    grid,
    0,
    boundaries({ zMax: { kind: "flux", inwardFluxWm2: -volumetricCapacity * 300 } }),
  );
  assert.throws(() => sink.step(field, 1), /temperature/);
  assert.equal(field[0], 300);
  assert.throws(() => op.step(new Float64Array([NaN]), 0));
  assert.throws(() => op.step(field, -1));
  assert.ok(Object.isFrozen(op.diagnose(field).surfaceThermalPowerW));
  assert.deepEqual(op.step(field, 0).temperatureK, field);
});
