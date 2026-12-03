import test from "node:test";
import assert from "node:assert/strict";
import {
  ADIABATIC_THERMAL_BOUNDARIES,
  scenarioBuildingKey,
} from "../../dist/packages/domain/src/index.js";
import { SealedConvectionSimulation } from "../../dist/packages/simulation/src/index.js";

const capacity = 1.2 * 718;
const building = {
  schemaVersion: 1,
  id: "boundary-clock",
  heightM: 1,
  rooms: [{ id: "room", xM: 0, yM: 0, widthM: 1, depthM: 1 }],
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
  time: { durationS: 2, maxStepS: 0.25 },
};
const options = {
  conductivityWmK: 0,
  viscosityM2S: 0,
  referenceTemperatureK: 300,
  thermalExpansionPerK: 1 / 300,
  gravityMps2: 0,
};

function conditions(surfaces) {
  return {
    schemaVersion: 1,
    surfaces: { ...ADIABATIC_THERMAL_BOUNDARIES.surfaces, ...surfaces },
  };
}

function make(boundaries, limits = {}) {
  return new SealedConvectionSimulation(
    building,
    scenario,
    options,
    undefined,
    undefined,
    limits,
    boundaries,
  );
}

function near(actual, expected) {
  assert.ok(Math.abs(actual - expected) < 1e-8, actual + " != " + expected);
}

test("one-cell heat ledger integrates opposing signed surface fluxes", () => {
  const simulation = make(
    conditions({
      floor: { kind: "flux", fluxWm2: 100 },
      ceiling: { kind: "flux", fluxWm2: -40 },
    }),
  );
  simulation.advanceTo(1);
  const s = simulation.snapshot();
  near(s.temperatureK[0], 300 + 60 / capacity);
  near(s.surfaceEnergyJ.floor, 100);
  near(s.surfaceEnergyJ.ceiling, -40);
  near(s.netBoundaryEnergyJ, 60);
  near(s.boundaryThermalPowerW, 60);
  near(s.energyErrorJ, 0);
  assert.equal(s.massFlowKgS, 0);
  assert.equal(s.maxAbsComponentMps, 0);
});

test("boundary commands preserve fields and history, reset retains latest conditions", () => {
  const simulation = make(conditions({ floor: { kind: "flux", fluxWm2: 100 } }));
  simulation.advanceTo(0.5);
  const before = simulation.snapshot();
  const next = conditions({ floor: { kind: "flux", fluxWm2: -100 } });
  simulation.setThermalBoundaries(next);
  next.surfaces.floor.fluxWm2 = 999;
  const changed = simulation.snapshot();
  assert.deepEqual(changed.temperatureK, before.temperatureK);
  assert.deepEqual(changed.velocity, before.velocity);
  assert.deepEqual(changed.pressurePa, before.pressurePa);
  assert.deepEqual(changed.lastStep, before.lastStep);
  assert.deepEqual(changed.surfaceEnergyJ, before.surfaceEnergyJ);
  assert.equal(changed.elapsedS, before.elapsedS);
  assert.equal(changed.surfacePowerW.floor, -100);
  simulation.advanceTo(1);
  near(simulation.snapshot().temperatureK[0], 300);
  near(simulation.snapshot().netBoundaryEnergyJ, 0);
  simulation.reset();
  const reset = simulation.snapshot();
  assert.equal(reset.elapsedS, 0);
  assert.equal(reset.netBoundaryEnergyJ, 0);
  assert.equal(reset.surfacePowerW.floor, -100);
  assert.equal(reset.pressurePa, null);
});

test("invalid commands and exhausted work budget roll back the entire heat ledger", () => {
  const simulation = make(conditions({ floor: { kind: "flux", fluxWm2: 100 } }), {
    maxAttempts: 1,
  });
  simulation.advanceTo(0.25);
  const before = simulation.snapshot();
  assert.throws(() => simulation.setThermalBoundaries(conditions({ floor: { kind: "bad" } })));
  assert.deepEqual(simulation.snapshot(), before);
  assert.throws(() => simulation.advanceTo(0.75), /work budget/);
  assert.deepEqual(simulation.snapshot(), before);
});

test("default and explicit adiabatic clocks reproduce identical snapshots", () => {
  const a = make();
  const b = make(ADIABATIC_THERMAL_BOUNDARIES);
  a.advanceTo(1);
  b.advanceTo(1);
  assert.deepEqual(a.snapshot(), b.snapshot());
});
