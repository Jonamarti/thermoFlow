import test from "node:test";
import assert from "node:assert/strict";
import {
  ADIABATIC_THERMAL_BOUNDARIES,
  scenarioBuildingKey,
} from "../../dist/packages/domain/src/index.js";
import {
  MAX_CONVECTION_PRESSURE_TRANSFORM_TERMS,
  SealedConvectionSimulation,
} from "../../dist/packages/simulation/src/index.js";

const parameters = {
  conductivityWmK: 0,
  viscosityM2S: 0,
  referenceTemperatureK: 300,
  thermalExpansionPerK: 0.01,
  gravityMps2: 10,
};
const axes = ["x", "y", "z"];

function fixture(widthM, depthM, heightM, cellSizeM, durationS, maxStepS, mean = 300) {
  const building = {
    schemaVersion: 1,
    id: "coupled-separable-pressure",
    heightM,
    rooms: [{ id: "room", xM: 0, yM: 0, widthM, depthM }],
    openings: [],
  };
  const scenario = {
    schemaVersion: 1,
    buildingId: building.id,
    buildingKey: scenarioBuildingKey(building),
    roomTemperatures: [{ roomId: "room", temperatureK: mean }],
    exteriorTemperatureK: 278.15,
    openingStates: [],
    mesh: { cellSizeM },
    time: { durationS, maxStepS },
  };
  return { building, scenario };
}

function make(method, limits = {}, extra = {}, durationS = 1, maxStepS = 0.125) {
  const { building, scenario } = fixture(2, 1, 2, 1, durationS, maxStepS);
  const options = {
    ...parameters,
    ...extra,
    ...(method === undefined ? {} : { pressureMethod: method }),
  };
  return new SealedConvectionSimulation(
    building,
    scenario,
    options,
    new Float64Array([295, 305, 295, 305]),
    undefined,
    limits,
  );
}

function near(a, b, tolerance = 1e-8) {
  assert.ok(Math.abs(a - b) <= tolerance, a + " != " + b);
}

function check(simulation) {
  const s = simulation.snapshot();
  assert.equal(s.massFlowKgS, 0);
  assert.ok(Math.abs(s.relativeEnergyError) <= 1e-10);
  const b = s.mechanicalBalance;
  assert.ok(
    Math.abs(b.errorJ) <=
      1e-10 * Math.max(b.initialKineticEnergyJ, s.kineticEnergyJ, b.absoluteExchangeJ),
  );
  assert.ok(s.lastStep.projection.finalMaxDivergencePerS <= 5e-11);
  assert.ok(s.lastStep.projection.maxTrueResidualPerS <= 5e-11);
  assert.ok(s.lastStep.maxFinalDualDivergencePerS <= 1e-10);
  assert.ok(s.lastStep.momentum.maxCourant <= 1);
  assert.ok(s.lastStep.thermalAdvection.maxCourant <= 1);
  for (const axis of axes) {
    s.velocity[axis].forEach((value, i) => {
      if (simulation.grid.faceInfo(axis, i).boundary === "sealed") assert.equal(value, 0);
    });
  }
  return s;
}

test("explicit CG preserves historical shape; direct agrees on matched coupled transport", () => {
  for (const thermalAdvectionScheme of ["donor-cell", "fct-ssprk2"]) {
    const extra = { thermalAdvectionScheme };
    const a = make(undefined, {}, extra);
    const cg = make("cg", {}, extra);
    const direct = make("separable-dct", {}, extra);
    for (const simulation of [a, cg, direct]) simulation.advanceTo(0.5);
    assert.deepEqual(cg.snapshot(), a.snapshot());
    const ref = check(cg);
    const s = check(direct);
    assert.equal(ref.configuration.pressureMethod, undefined);
    assert.equal(ref.work.pressureTransformTerms, undefined);
    assert.equal(s.configuration.pressureMethod, "separable-dct");
    assert.equal(s.work.accepted, ref.work.accepted);
    assert.equal(s.work.pressureIterations, 0);
    assert.equal(s.work.pressureTransformTerms, s.work.attempts * 58);
    assert.equal(s.lastStep.projection.transformTerms, 58);
    s.temperatureK.forEach((v, j) => near(v, ref.temperatureK[j]));
    s.pressurePa.forEach((v, j) => near(v, ref.pressurePa[j]));
    for (const axis of axes) s.velocity[axis].forEach((v, j) => near(v, ref.velocity[axis][j]));
    near(s.kineticEnergyJ, ref.kineticEnergyJ);
  }
  for (const invalid of ["invalid", null]) assert.throws(() => make(invalid), /pressure method/);
});

test("direct work accounting charges rejected candidates and supports replay and boundary commands", () => {
  const retry = make("separable-dct", {}, { gravityMps2: 10_000 }, 0.2, 0.2);
  retry.advanceTo(0.2);
  const r = check(retry);
  assert.ok(r.work.attempts > r.work.accepted);
  assert.equal(r.work.pressureTransformTerms, r.work.attempts * 58);
  assert.equal(r.lastAdvance.pressureTransformTerms, r.work.pressureTransformTerms);

  const simulation = make("separable-dct", {}, { thermalAdvectionScheme: "fct-ssprk2" });
  simulation.advanceTo(0.125);
  const before = simulation.snapshot();
  simulation.setThermalBoundaries({
    schemaVersion: 1,
    surfaces: {
      ...ADIABATIC_THERMAL_BOUNDARIES.surfaces,
      floor: { kind: "flux", fluxWm2: 10 },
    },
  });
  const after = simulation.snapshot();
  assert.equal(after.configuration.pressureMethod, "separable-dct");
  assert.equal(after.elapsedS, before.elapsedS);
  assert.deepEqual(after.work, before.work);
  assert.deepEqual(after.velocity, before.velocity);
  assert.deepEqual(after.pressurePa, before.pressurePa);
  simulation.advanceTo(0.25);
  check(simulation);
  simulation.reset();
  assert.equal(simulation.snapshot().work.pressureTransformTerms, 0);
  assert.equal(simulation.snapshot().lastAdvance.pressureTransformTerms, 0);
  assert.equal(simulation.snapshot().pressurePa, null);
  assert.equal(simulation.snapshot().configuration.pressureMethod, "separable-dct");
  assert.deepEqual(simulation.snapshot().boundaries, after.boundaries);
  simulation.advanceTo(0.125);
  const end = simulation.snapshot();
  const copy = simulation.snapshot();
  copy.temperatureK.fill(0);
  copy.velocity.x.fill(42);
  copy.pressurePa.fill(42);
  assert.deepEqual(simulation.snapshot(), end);
  simulation.reset();
  simulation.advanceTo(0.125);
  assert.deepEqual(simulation.snapshot(), end);
});

test("direct transform cap is transactional, separately bounded, and validates inputs", () => {
  const simulation = make("separable-dct", { maxPressureTransformTerms: 58 });
  simulation.advanceTo(0.125);
  const start = simulation.snapshot();
  assert.equal(start.work.pressureTransformTerms, 58);
  assert.throws(() => simulation.advanceTo(0.375), /work budget/);
  assert.deepEqual(simulation.snapshot(), start);
  simulation.advanceTo(0.25);
  assert.equal(simulation.snapshot().work.pressureTransformTerms, 116);
  const tooSmall = make("separable-dct", { maxPressureTransformTerms: 57 });
  const initial = tooSmall.snapshot();
  assert.throws(() => tooSmall.advanceTo(0.125), /transform work budget/);
  assert.deepEqual(tooSmall.snapshot(), initial);
  for (const maxPressureTransformTerms of [0, NaN, MAX_CONVECTION_PRESSURE_TRANSFORM_TERMS + 1]) {
    assert.throws(() => make("separable-dct", { maxPressureTransformTerms }));
  }
  const rest = make("separable-dct", { maxPressureTransformTerms: 1 }, { gravityMps2: 0 });
  rest.advanceTo(0.5);
  assert.equal(rest.snapshot().work.pressureTransformTerms, 0);
  assert.equal(rest.snapshot().lastStep.projection.transformTerms, 0);
});

test("n32 actual coupled FCT step with direct pressure preserves all original checks", (t) => {
  const n = 32;
  const dt = 1 / 256;
  const mean = 293.15;
  const { building, scenario } = fixture(1, 1, 1, 1 / n, 0.125, dt, mean);
  const angle = Math.PI / (2 * n);
  const amplitude = 5 * (Math.sin(angle) / angle);
  const field = Float64Array.from(
    { length: n ** 3 },
    (_, i) => mean + amplitude * Math.cos((Math.PI * ((i % n) + 0.5)) / n),
  );
  const simulation = new SealedConvectionSimulation(
    building,
    scenario,
    {
      pressureMethod: "separable-dct",
      thermalAdvectionScheme: "fct-ssprk2",
      conductivityWmK: 8.616,
      viscosityM2S: 0.01,
      referenceTemperatureK: mean,
      thermalExpansionPerK: 1 / mean,
      gravityMps2: 9.81,
    },
    field,
  );
  simulation.advanceTo(dt);
  const s = check(simulation);
  assert.equal(s.elapsedS, dt);
  assert.equal(s.work.attempts, 1);
  assert.equal(s.work.accepted, 1);
  assert.equal(s.work.pressureTransformTerms, 6_327_392);
  assert.equal(s.work.pressureFaceVisits, 2 * simulation.grid.totalFaceCount);
  assert.equal(s.work.pressureIterations, 0);
  assert.ok(s.maxAbsComponentMps > 0);
  t.diagnostic(
    JSON.stringify({
      kind: "coupled-separable-pressure-n32",
      elapsedS: s.elapsedS,
      work: s.work,
      relativeEnergyError: s.relativeEnergyError,
      projection: s.lastStep.projection,
      maxFinalDualDivergencePerS: s.lastStep.maxFinalDualDivergencePerS,
    }),
  );
});
