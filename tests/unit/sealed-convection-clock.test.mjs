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
import {
  CONVECTION_WORK_LIMITS,
  SealedConvectionSimulation,
  SealedDiffusionSimulation,
} from "../../dist/packages/simulation/src/index.js";

const parameters = {
  conductivityWmK: 0,
  viscosityM2S: 0,
  referenceTemperatureK: 300,
  thermalExpansionPerK: 0.01,
  gravityMps2: 10,
};
const axes = ["x", "y", "z"];
const rho = 1.2;
const lateral = () => new Float64Array([295, 305, 295, 305]);

function box(widthM = 2, depthM = 1, heightM = 2, cellSizeM = 1, durationS = 2, maxStepS = 1) {
  const building = {
    schemaVersion: 1,
    id: "convection-box",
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
    time: { durationS, maxStepS },
  };
  return { building, scenario };
}

function make(
  { building, scenario } = box(),
  options = parameters,
  initial = lateral(),
  velocity,
  limits,
) {
  return new SealedConvectionSimulation(building, scenario, options, initial, velocity, limits);
}

function near(a, b, tolerance = 1e-10) {
  assert.ok(Math.abs(a - b) <= tolerance, a + " != " + b);
}

function cycle(grid, a) {
  const u = createSealedMacOperators(grid).zeroFaceField();
  u.x[grid.faceIndex("x", 1, 0, 0)] = a;
  u.x[grid.faceIndex("x", 1, 0, 1)] = -a;
  u.z[grid.faceIndex("z", 0, 0, 1)] = -a;
  u.z[grid.faceIndex("z", 1, 0, 1)] = a;
  return u;
}

function checkWalls(grid, field) {
  for (const axis of axes) {
    field[axis].forEach((value, i) => {
      if (grid.faceInfo(axis, i).boundary === "sealed") assert.equal(value, 0);
    });
  }
}

function checkBalances(snapshot) {
  assert.equal(snapshot.massFlowKgS, 0);
  assert.equal(snapshot.boundaryThermalPowerW, 0);
  assert.ok(Math.abs(snapshot.relativeEnergyError) <= 1e-10);
  const b = snapshot.mechanicalBalance;
  assert.ok(
    Math.abs(b.errorJ) <=
      1e-10 * Math.max(b.initialKineticEnergyJ, snapshot.kineticEnergyJ, b.absoluteExchangeJ),
  );
  if (snapshot.lastStep) {
    assert.ok(snapshot.lastStep.projection.finalMaxDivergencePerS <= 5e-11);
    assert.ok(snapshot.lastStep.thermalAdvection.maxCourant <= 1);
    assert.ok(snapshot.lastStep.momentum.maxCourant <= 1);
  }
}

test("single coupled step recovers the independent four-cell circulation and temperature", (t) => {
  const simulation = make();
  assert.equal(simulation.snapshot().pressurePa, null);
  simulation.advanceTo(0.4);
  const result = simulation.snapshot();
  assert.equal(result.elapsedS, 0.4);
  assert.equal(result.work.accepted, 1);
  const expected = cycle(simulation.grid, 0.1);
  for (const axis of axes) result.velocity[axis].forEach((v, i) => near(v, expected[axis][i]));
  result.temperatureK.forEach((v, i) => near(v, [295, 304.6, 295.4, 305][i]));
  near(result.massKg, 4.8);
  near(result.kineticEnergyJ, 0.024);
  assert.equal(result.energyErrorJ, 0);
  assert.equal(result.pressurePa.length, simulation.grid.cellCount);
  near(
    result.pressurePa.reduce((a, b) => a + b, 0),
    0,
  );
  checkWalls(simulation.grid, result.velocity);
  checkBalances(result);
  t.diagnostic(
    JSON.stringify({
      kind: "convection-four-cell",
      temperatureK: [...result.temperatureK],
      kineticJ: result.kineticEnergyJ,
      pressurePa: [...result.pressurePa],
      mechanical: result.mechanicalBalance,
      work: result.work,
    }),
  );
});

test("uniform offsets and vertical thermal stratification do not create spurious flow", () => {
  for (const initial of [new Float64Array(4).fill(305), new Float64Array([295, 295, 305, 305])]) {
    const simulation = make(box(), { ...parameters, conductivityWmK: 8.616 }, initial);
    simulation.advanceTo(2);
    const result = simulation.snapshot();
    assert.equal(result.elapsedS, 2);
    assert.ok(result.maxAbsComponentMps <= 1e-10);
    near(result.meanTemperatureK, initial.reduce((a, b) => a + b, 0) / 4);
    checkBalances(result);
    checkWalls(simulation.grid, result.velocity);
  }
});

test("disabled buoyancy from rest exactly reproduces diffusion at identical binary time steps", () => {
  const data = box(2, 1, 2, 1, 1, 0.125);
  const options = { ...parameters, conductivityWmK: 8.616, gravityMps2: 0 };
  const simulation = make(data, options);
  const reference = new SealedDiffusionSimulation(
    data.building,
    data.scenario,
    options.conductivityWmK,
    lateral(),
  );
  simulation.advanceTo(1);
  reference.advanceTo(1);
  const result = simulation.snapshot();
  assert.equal(result.work.accepted, 8);
  assert.equal(result.maxAbsComponentMps, 0);
  assert.deepEqual(result.temperatureK, reference.snapshot().temperatureK);
  assert.equal(result.mechanicalBalance.buoyancyWorkJ, 0);
  checkBalances(result);
});

function rhs([a, t0, t1, t2, t3]) {
  return [
    -0.5 * a * a + (0.1 * (t1 + t3 - t0 - t2)) / 8,
    a * (t2 - t0),
    a * (t0 - t1),
    a * (t3 - t2),
    a * (t1 - t3),
  ];
}

function rk4(n) {
  let s = [0, 295, 305, 295, 305];
  const dt = 1 / n;
  const shifted = (k, scale) => s.map((x, i) => x + scale * k[i]);
  for (let i = 0; i < n; i++) {
    const k1 = rhs(s);
    const k2 = rhs(shifted(k1, dt / 2));
    const k3 = rhs(shifted(k2, dt / 2));
    const k4 = rhs(shifted(k3, dt));
    s = s.map((x, j) => x + (dt * (k1[j] + 2 * k2[j] + 2 * k3[j] + k4[j])) / 6);
  }
  return s;
}

test("coupled discrete loop converges at first order against an independent RK4 ODE", (t) => {
  const reference = rk4(4096);
  const coarseReference = rk4(2048);
  reference.forEach((v, i) => near(v, coarseReference[i], 1e-9));
  const thermalErrors = [];
  const speedErrors = [];
  for (const n of [8, 16, 32]) {
    const simulation = make(box(2, 1, 2, 1, 1, 1 / n));
    simulation.advanceTo(1);
    const s = simulation.snapshot();
    assert.equal(s.work.accepted, n);
    const a = s.velocity.z[simulation.grid.faceIndex("z", 1, 0, 1)];
    const expected = cycle(simulation.grid, a);
    for (const axis of axes) s.velocity[axis].forEach((v, i) => near(v, expected[axis][i]));
    thermalErrors.push(
      Math.sqrt(s.temperatureK.reduce((sum, v, i) => sum + (v - reference[i + 1]) ** 2, 0) / 4),
    );
    speedErrors.push(Math.abs(a - reference[0]));
    checkBalances(s);
  }
  const ratios = (errors) => [errors[0] / errors[1], errors[1] / errors[2]];
  const thermalRatios = ratios(thermalErrors);
  const speedRatios = ratios(speedErrors);
  for (const ratio of [...thermalRatios, ...speedRatios]) {
    assert.ok(ratio >= 1.8 && ratio <= 2.2);
  }
  t.diagnostic(
    JSON.stringify({
      kind: "convection-temporal",
      reference,
      thermalErrorsK: thermalErrors,
      speedErrorsMps: speedErrors,
      thermalRatios,
      speedRatios,
    }),
  );
});

test("a newly accelerated carrier triggers bounded step retry and accounts for rejected work", (t) => {
  const simulation = make(box(2, 1, 2, 1, 0.2, 0.2), {
    ...parameters,
    gravityMps2: 10_000,
  });
  simulation.advanceTo(0.2);
  const result = simulation.snapshot();
  assert.equal(result.elapsedS, 0.2);
  assert.ok(result.work.attempts > result.work.accepted);
  assert.ok(result.work.accepted > 1);
  assert.equal(
    result.work.attemptFaceUpdates,
    result.work.attempts * simulation.grid.totalFaceCount,
  );
  assert.ok(result.work.pressureFaceVisits <= CONVECTION_WORK_LIMITS.maxPressureFaceVisits);
  assert.ok(result.work.pressureIterations <= CONVECTION_WORK_LIMITS.maxPressureIterations);
  checkBalances(result);
  checkWalls(simulation.grid, result.velocity);
  t.diagnostic(JSON.stringify({ kind: "convection-retry", work: result.work }));
});

test("strict projection cap resolves cancelling gradient for both transport consumers", (t) => {
  const data = box(4, 3, 2.6, 0.7);
  const grid = createSealedMacGrid(data.building, data.scenario);
  const mac = createSealedMacOperators(grid);
  const q = Float64Array.from(
    { length: grid.cellCount },
    (_, i) => (100 * (((i * 19 + 3) % 37) - 18)) / 18,
  );
  const u = mac.gradient(q);
  const result = projectSealedVelocity(grid, u, 0.1, rho, { absoluteToleranceCapPerS: 5e-11 });
  assert.equal(result.diagnostics.tolerancePerS, 5e-11);
  assert.ok(result.diagnostics.finalMaxDivergencePerS <= 5e-11);
  createSealedThermalAdvection(grid, result.velocity);
  createSealedMomentumAdvection(grid, result.velocity, rho);
  for (const axis of axes) result.velocity[axis].forEach((v) => near(v, 0));
  for (const cap of [0, -1, 1e-9, NaN, Infinity]) {
    assert.throws(
      () => projectSealedVelocity(grid, u, 0.1, rho, { absoluteToleranceCapPerS: cap }),
      /tolerance cap/,
    );
  }
  t.diagnostic(JSON.stringify({ kind: "convection-pressure-cap", ...result.diagnostics }));
});

test("whole advance rolls back after a completed local substep if the work budget is exhausted", () => {
  const data = box(2, 1, 2, 1, 1, 0.25);
  const simulation = make(data, parameters, lateral(), undefined, { maxAttempts: 1 });
  simulation.advanceTo(0.25);
  const before = simulation.snapshot();
  assert.equal(before.work.accepted, 1);
  assert.throws(() => simulation.advanceTo(0.75), /work budget/);
  assert.deepEqual(simulation.snapshot(), before);
  simulation.advanceTo(0.5);
  assert.equal(simulation.snapshot().elapsedS, 0.5);
  const pressureLimited = make(data, parameters, lateral(), undefined, {
    maxPressureFaceVisits: 1,
  });
  const start = pressureLimited.snapshot();
  assert.throws(() => pressureLimited.advanceTo(0.25), /budget/);
  assert.deepEqual(pressureLimited.snapshot(), start);
});

test("snapshot and initialization isolation, reset replay and invalid inputs", () => {
  const data = box();
  const grid = createSealedMacGrid(data.building, data.scenario);
  const u = cycle(grid, 0.1);
  const initial = lateral();
  const options = { ...parameters };
  const simulation = make(data, options, initial, u);
  initial.fill(1);
  options.gravityMps2 = 0;
  u.x.fill(42);
  simulation.setExterior(270);
  const start = simulation.snapshot();
  assert.equal(start.exteriorK, 270);
  assert.equal(start.temperatureK[0], 295);
  assert.equal(start.configuration.gravityMps2, 10);
  assert.equal(start.velocity.x[grid.faceIndex("x", 1, 0, 0)], 0.1);
  simulation.advanceTo(0.5);
  const end = simulation.snapshot();
  const external = simulation.snapshot();
  external.temperatureK.fill(1);
  external.velocity.x.fill(42);
  external.pressurePa.fill(42);
  assert.deepEqual(simulation.snapshot(), end);
  simulation.advanceTo(0.5);
  assert.deepEqual(simulation.snapshot(), end);
  for (const target of [0.1, 3, Infinity, NaN]) {
    assert.throws(() => simulation.advanceTo(target));
    assert.deepEqual(simulation.snapshot(), end);
  }
  simulation.reset();
  assert.deepEqual(simulation.snapshot(), start);
  simulation.advanceTo(0.5);
  assert.deepEqual(simulation.snapshot(), end);
  assert.throws(() => make(data, { ...parameters, viscosityM2S: -1 }));
  assert.throws(() => make(data, parameters, new Float64Array(4).fill(320)), /density-anomaly/);
  assert.throws(() => make(data, parameters, new Float64Array(1)));
  assert.throws(() => make(data, parameters, lateral(), u), /sealed boundary/);
  assert.throws(() => make(data, parameters, lateral(), undefined, { maxAttempts: 0 }));
});
