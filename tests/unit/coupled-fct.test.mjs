import test from "node:test";
import assert from "node:assert/strict";
import {
  ADIABATIC_THERMAL_BOUNDARIES,
  scenarioBuildingKey,
} from "../../dist/packages/domain/src/index.js";
import { createSealedLimitedThermalAdvection } from "../../dist/packages/physics/src/index.js";
import { SealedConvectionSimulation } from "../../dist/packages/simulation/src/index.js";
import { runCubicCavityBenchmark } from "../../dist/packages/experiments/src/index.js";

const building = {
  schemaVersion: 1,
  id: "coupled-fct",
  heightM: 2,
  rooms: [{ id: "room", xM: 0, yM: 0, widthM: 2, depthM: 1 }],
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
  time: { durationS: 1, maxStepS: 0.125 },
};
const initial = new Float64Array([295, 305, 295, 305]);
const options = {
  conductivityWmK: 0,
  viscosityM2S: 0,
  referenceTemperatureK: 300,
  thermalExpansionPerK: 1 / 300,
  gravityMps2: 9.81,
};
function make(scheme, limits = {}) {
  return new SealedConvectionSimulation(
    building,
    scenario,
    scheme === undefined ? options : { ...options, thermalAdvectionScheme: scheme },
    initial,
    undefined,
    limits,
  );
}

test("default and explicit donor-cell are identical; invalid scheme fails", () => {
  const a = make();
  const b = make("donor-cell");
  a.advanceTo(0.5);
  b.advanceTo(0.5);
  assert.deepEqual(a.snapshot(), b.snapshot());
  assert.equal(a.snapshot().lastStep.thermalAdvectionScheme, "donor-cell");
  assert.equal(a.snapshot().lastStep.limitedCorrectionStages, undefined);
  assert.throws(() => make("invalid"), /scheme/);
  assert.throws(() => make(null), /scheme/);
});

test("coupled FCT uses actual projected carrier and reports reference-only instantaneous flux", () => {
  const a = make("fct-ssprk2");
  const donor = make();
  a.advanceTo(0.125);
  donor.advanceTo(0.125);
  const s = a.snapshot();
  const expected = createSealedLimitedThermalAdvection(a.grid, s.velocity).step(initial, 0.125);
  assert.equal(s.work.accepted, 1);
  assert.deepEqual(s.temperatureK, expected.temperatureK);
  assert.deepEqual(s.velocity, donor.snapshot().velocity);
  assert.notDeepEqual(s.temperatureK, donor.snapshot().temperatureK);
  assert.equal(s.lastStep.thermalAdvectionScheme, "fct-ssprk2");
  assert.deepEqual(s.lastStep.limitedCorrectionStages, expected.diagnostics.stages);
  assert.equal(a.thermalDiagnostics().advectiveFluxScheme, "donor-cell-reference");
  assert.ok(Math.abs(s.relativeEnergyError) <= 1e-10);
  assert.equal(s.massFlowKgS, 0);
});

test("FCT configuration survives boundary changes and reset; failed advance rolls back", () => {
  const a = make("fct-ssprk2", { maxAttempts: 1 });
  a.advanceTo(0.125);
  a.setThermalBoundaries({
    schemaVersion: 1,
    surfaces: {
      ...ADIABATIC_THERMAL_BOUNDARIES.surfaces,
      floor: { kind: "flux", fluxWm2: 10 },
    },
  });
  const before = a.snapshot();
  assert.throws(() => a.advanceTo(0.375), /work budget/);
  assert.deepEqual(a.snapshot(), before);
  a.advanceTo(0.25);
  assert.equal(a.snapshot().configuration.thermalAdvectionScheme, "fct-ssprk2");
  assert.ok(Math.abs(a.snapshot().relativeEnergyError) <= 1e-10);
  a.reset();
  assert.equal(a.snapshot().configuration.thermalAdvectionScheme, "fct-ssprk2");
  a.advanceTo(0.125);
  const replay = a.snapshot();
  a.reset();
  a.advanceTo(0.125);
  assert.deepEqual(a.snapshot(), replay);
});

test("paired cubic cavity preserves clock, physical inputs and verification", (t) => {
  const config = {
    rayleigh: 1000,
    cellsPerAxis: 4,
    stepsPerDiffusionTime: 256,
    durationDiffusionTimes: 1 / 8,
  };
  const donor = runCubicCavityBenchmark(config);
  const fct = runCubicCavityBenchmark({ ...config, thermalAdvectionScheme: "fct-ssprk2" });
  assert.equal(donor.final.timeStar, fct.final.timeStar);
  assert.equal(donor.requestedSteps, fct.requestedSteps);
  assert.equal(donor.physical.requestedDtS, fct.physical.requestedDtS);
  assert.equal(donor.final.thermalMixingScheme, "donor-cell");
  assert.equal(fct.final.thermalMixingScheme, "donor-cell-reference");
  assert.equal(fct.comparisonStatus, "transient-ineligible");
  assert.ok(Math.abs(fct.final.relativeEnergyError) <= 1e-10);
  assert.ok(fct.final.lastLimitedFaces >= 0);
  assert.notEqual(fct.final.nusseltCold, donor.final.nusseltCold);
  t.diagnostic(JSON.stringify({ kind: "paired-fct-pilot", donor: donor.final, fct: fct.final }));
});
