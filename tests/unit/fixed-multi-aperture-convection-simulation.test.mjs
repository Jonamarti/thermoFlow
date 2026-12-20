import test from "node:test";
import assert from "node:assert/strict";
import {
  ADIABATIC_THERMAL_BOUNDARIES,
  scenarioBuildingKey,
} from "../../dist/packages/domain/src/index.js";
import {
  createFixedMultiApertureMacOperators,
  DRY_AIR_CV_J_KG_K,
  DRY_AIR_DENSITY_KG_M3,
} from "../../dist/packages/physics/src/index.js";

import {
  createFixedMultiApertureConvectionStepper,
  FixedApertureConvectionSimulation,
  FixedMultiApertureConvectionSimulation,
} from "../../dist/packages/simulation/src/index.js";

const rho = DRY_AIR_DENSITY_KG_M3;
const rhoCv = rho * DRY_AIR_CV_J_KG_K;
const options = Object.freeze({
  conductivityWmK: rhoCv * 0.01,
  viscosityM2S: 0.05,
  thermalExpansionPerK: 0.01,
  gravityMps2: 10,
});
const insulated = { ...options, conductivityWmK: 0, viscosityM2S: 0 };

function near(actual, expected, tolerance = 1e-9) {
  assert.ok(Math.abs(actual - expected) <= tolerance, actual + " != " + expected);
}

function fixture(lengths, h, plans, active = plans.map((p) => p[0])) {
  const [widthM, depthM, heightM] = lengths;
  const building = {
    schemaVersion: 1,
    id: "multi-clock",
    heightM,
    rooms: [{ id: "room", xM: 0, yM: 0, widthM, depthM }],
    openings: plans.map(([id, wallId, offsetM, widthM, sillM, heightM]) => ({
      id,
      wallId,
      kind: "window",
      offsetM,
      widthM,
      sillM,
      heightM,
      operation: "casement",
      hinge: "start",
      swing: "positive",
      shutter: false,
    })),
  };
  const scenario = {
    schemaVersion: 1,
    buildingId: building.id,
    buildingKey: scenarioBuildingKey(building),
    roomTemperatures: [{ roomId: "room", temperatureK: 300 }],
    exteriorTemperatureK: 300,
    openingStates: plans.map(([id]) => ({
      openingId: id,
      mode: active.includes(id) ? "casement" : "closed",
      angleRad: active.includes(id) ? Math.PI / 2 : 0,
      shutter: null,
    })),
    mesh: { cellSizeM: h },
    time: { durationS: 1, maxStepS: 0.125 },
  };
  return { building, scenario };
}

function accepted(attempt) {
  assert.equal(attempt.accepted, true);
  return attempt.state;
}

function walls(floorFlux = 0) {
  return {
    schemaVersion: 1,
    surfaces: {
      ...ADIABATIC_THERMAL_BOUNDARIES.surfaces,
      floor: { kind: "flux", fluxWm2: floorFlux },
    },
  };
}

function pair(active = ["low", "high"]) {
  const { building, scenario } = fixture(
    [1, 1, 2],
    1,
    [
      ["low", "x:0:0:1000", 0, 1, 0, 1],
      ["high", "x:1000:0:1000", 0, 1, 1, 1],
    ],
    active,
  );
  return { building, scenario };
}

function checkBalance(s) {
  const b = s.balance;
  const rows = s.balanceByOpening;
  assert.ok(Math.abs(b.thermalRelativeError) <= 1e-10);
  assert.ok(
    Math.abs(b.mechanicalErrorJ) <=
      1e-10 *
        Math.max(b.initialKineticEnergyJ, b.finalKineticEnergyJ, b.absoluteMechanicalExchangeJ),
  );
  for (const key of [
    "grossInflowM3",
    "grossOutflowM3",
    "netOutwardM3",
    "grossInflowKg",
    "grossOutflowKg",
    "netOutwardKg",
    "apertureThermalEnergyJ",
  ]) {
    near(
      rows.reduce((sum, row) => sum + row[key], 0),
      b[key],
      1e-7,
    );
  }
  for (const row of rows) {
    near(row.grossOutflowM3 - row.grossInflowM3, row.netOutwardM3);
    near(row.grossInflowKg, rho * row.grossInflowM3);
    near(row.grossOutflowKg, rho * row.grossOutflowM3);
    near(row.netOutwardKg, rho * row.netOutwardM3);
    near(
      row.grossInflowThermalEnergyJ - row.grossOutflowThermalEnergyJ,
      row.apertureThermalEnergyJ,
      1e-7,
    );
  }
  assert.ok(Math.abs(b.netOutwardM3) <= b.maxNetVolumeImbalanceM3 + b.volumeRoundoffToleranceM3);
  assert.ok(Object.isFrozen(rows));
  assert.ok(rows.every(Object.isFrozen));
}

test("multi-opening clock preserves rest and exact targets, no-op and reset", () => {
  const { building, scenario } = pair();
  const sim = new FixedMultiApertureConvectionSimulation(building, scenario, options);
  const initial = sim.snapshot();
  assert.equal(initial.lastStep, null);
  assert.equal(initial.pressurePa, null);
  assert.deepEqual(
    initial.balanceByOpening.map((item) => item.openingId),
    ["high", "low"],
  );
  assert.equal(initial.referenceMassKg, 2 * rho);
  checkBalance(initial);
  sim.advanceTo(0.5);
  const half = sim.snapshot();
  assert.equal(half.elapsedS, 0.5);
  assert.equal(half.work.accepted, 4);
  assert.equal(half.work.attempts, 4);
  assert.deepEqual(half.temperatureK, initial.temperatureK);
  assert.deepEqual(half.velocity, initial.velocity);
  assert.deepEqual(half.balanceByOpening, initial.balanceByOpening);
  checkBalance(half);
  sim.advanceTo(0.5);
  assert.deepEqual(sim.snapshot(), half);
  sim.advanceTo(1);
  assert.equal(sim.snapshot().work.accepted, 8);
  assert.equal(sim.snapshot().lastAdvance.accepted, 4);
  checkBalance(sim.snapshot());
  sim.reset();
  assert.deepEqual(sim.snapshot(), initial);
  sim.advanceTo(0.5);
  assert.deepEqual(sim.snapshot(), half);
});

test("clock matches eight pure candidates and independently summed opening ledgers", () => {
  const { building, scenario } = pair();
  const boundary = walls(rhoCv * 0.4);
  const initialT = new Float64Array([305, 305]);
  const sim = new FixedMultiApertureConvectionSimulation(
    building,
    scenario,
    options,
    initialT,
    undefined,
    {},
    boundary,
  );
  const stepper = createFixedMultiApertureConvectionStepper(
    sim.grid,
    { ...options, exteriorTemperatureK: 300 },
    boundary,
  );
  let velocity = createFixedMultiApertureMacOperators(sim.grid).zeroFaceField();
  let field = initialT.slice();
  const keys = [
    "grossInflowM3",
    "grossOutflowM3",
    "netOutwardM3",
    "netOutwardKg",
    "apertureThermalEnergyJ",
  ];
  const sums = sim.grid.apertures.map(() => Object.fromEntries(keys.map((key) => [key, 0])));
  let pressureVisits = 0;
  let state;
  for (let i = 0; i < 8; i++) {
    state = accepted(stepper.attempt(field, velocity, 0.125));
    for (const [j, entry] of state.diagnostics.balanceByOpening.entries()) {
      for (const key of keys) sums[j][key] += entry[key];
    }
    pressureVisits += state.diagnostics.projection.matrixFaceVisits;
    field = state.temperatureK;
    velocity = state.velocity;
  }
  initialT.fill(100);
  boundary.surfaces.floor.fluxWm2 = 0;
  sim.advanceTo(1);
  const s = sim.snapshot();
  assert.deepEqual(s.temperatureK, field);
  assert.deepEqual(s.velocity, velocity);
  assert.deepEqual(s.pressurePa, state.pressurePa);
  assert.equal(s.work.accepted, 8);
  assert.equal(s.work.attempts, 8);
  assert.equal(s.work.pressureFaceVisits, pressureVisits);
  for (const [j, entry] of s.balanceByOpening.entries()) {
    for (const key of keys) near(entry[key], sums[j][key], 1e-8);
  }
  checkBalance(s);
  s.velocity.z.fill(99);
  s.temperatureK.fill(99);
  s.pressurePa.fill(99);
  assert.deepEqual(sim.snapshot().temperatureK, field);
  assert.deepEqual(sim.snapshot().velocity, velocity);
  sim.reset();
  assert.deepEqual([...sim.snapshot().temperatureK], [305, 305]);
});

test("adaptive retries match the independent opposite-height four-second oracle", () => {
  for (const contrast of [-5, 5]) {
    const { building, scenario } = pair();
    scenario.roomTemperatures[0].temperatureK = 300 + contrast;
    scenario.time = { durationS: 4, maxStepS: 4 };
    const sim = new FixedMultiApertureConvectionSimulation(building, scenario, insulated);
    sim.advanceTo(4);
    const s = sim.snapshot();
    assert.equal(s.elapsedS, 4);
    assert.equal(s.work.attempts, 8);
    assert.equal(s.work.accepted, 5);
    assert.equal(s.work.attemptFaceUpdates, 8 * sim.grid.totalFaceCount);
    near(s.velocity.z[1], Math.sign(contrast) * 0.3746315050772004);
    near(s.temperatureK[0], contrast > 0 ? 300.88927407416776 : 297.103152947246);
    near(s.temperatureK[1], contrast > 0 ? 302.896847052754 : 299.11072592583224);
    near(s.balance.grossInflowM3, 1.3645200995029483);
    const [high, low] = s.balanceByOpening;
    near(high.netOutwardM3, Math.sign(contrast) * 1.3645200995029483);
    near(low.netOutwardM3, -high.netOutwardM3);
    near(low.apertureThermalEnergyJ, contrast > 0 ? 352701.155319522 : -347347.27728247794, 1e-7);
    near(high.apertureThermalEnergyJ, contrast > 0 ? -358055.03335656616 : 352701.1553195221, 1e-7);
    checkBalance(s);
  }
});

test("failed retry and later substep rollback cumulative openings, state, time and work", () => {
  const { building, scenario } = pair();
  scenario.roomTemperatures[0].temperatureK = 305;
  const retry = new FixedMultiApertureConvectionSimulation(
    building,
    { ...scenario, time: { durationS: 4, maxStepS: 4 } },
    insulated,
    undefined,
    undefined,
    { maxAttempts: 1 },
  );
  const before = retry.snapshot();
  assert.throws(() => retry.advanceTo(4), /work budget/);
  assert.deepEqual(retry.snapshot(), before);
  const sim = new FixedMultiApertureConvectionSimulation(
    building,
    scenario,
    options,
    undefined,
    undefined,
    { maxAttempts: 1 },
  );
  sim.advanceTo(0.125);
  const checkpoint = sim.snapshot();
  assert.throws(() => sim.advanceTo(0.375), /work budget/);
  assert.deepEqual(sim.snapshot(), checkpoint);
  sim.advanceTo(0.25);
  assert.equal(sim.snapshot().work.accepted, 2);
  assert.equal(sim.snapshot().lastAdvance.accepted, 1);
  checkBalance(sim.snapshot());
});

test("four partial windows accumulate signed exchange across separate advances", () => {
  const { building, scenario } = fixture([2, 1.2, 1.5], 0.6, [
    ["a", "x:0:0:1200", 0, 0.6, 0.5, 1],
    ["b", "x:2000:0:1200", 0, 0.6, 0.5, 1],
    ["c", "y:0:0:2000", 0, 1, 0.5, 1],
    ["d", "y:1200:0:2000", 0, 1, 0.5, 1],
  ]);
  scenario.time.maxStepS = 0.03125;
  for (const contrast of [-5, 5]) {
    scenario.roomTemperatures[0].temperatureK = 300 + contrast;
    const sim = new FixedMultiApertureConvectionSimulation(building, scenario, options);
    for (const target of [0.25, 0.5, 0.75, 1]) {
      sim.advanceTo(target);
      checkBalance(sim.snapshot());
    }
    const s = sim.snapshot();
    assert.equal(s.work.accepted, 32);
    assert.equal(s.work.attempts, 32);
    assert.equal(s.lastAdvance.accepted, 8);
    assert.ok(s.balance.grossInflowM3 > 0);
    assert.ok(contrast * s.balance.apertureThermalEnergyJ < 0);
  }
});

test("single-opening plural clock has exact singular state, work and global ledger parity", () => {
  const { building, scenario } = fixture([1, 1, 2], 1, [["window", "x:1000:0:1000", 0, 1, 0, 2]]);
  scenario.roomTemperatures[0].temperatureK = 305;
  const plural = new FixedMultiApertureConvectionSimulation(building, scenario, options);
  const singular = new FixedApertureConvectionSimulation(building, scenario, options);
  for (const target of [0, 0.5, 1]) {
    plural.advanceTo(target);
    singular.advanceTo(target);
    const snapshot = plural.snapshot();
    const { balanceByOpening, lastStep, ...rest } = snapshot;
    const baseline = singular.snapshot();
    const { lastStep: oldStep, ...oldRest } = baseline;
    assert.deepEqual(rest, oldRest);
    if (lastStep === null) {
      assert.equal(oldStep, null);
    } else {
      const { balanceByOpening, momentum, projection, thermalAdvection, ...rest } = lastStep;
      const { exchangeByOpening, ...m } = momentum;
      const { initialVolumeFlowByOpening, finalVolumeFlowByOpening, ...p } = projection;
      const { volumeFlowByOpening, thermalEnergyByOpening, ...a } = thermalAdvection;
      assert.deepEqual({ ...rest, momentum: m, projection: p, thermalAdvection: a }, oldStep);
      assert.equal(balanceByOpening.length, 1);
    }
    assert.equal(balanceByOpening.length, 1);
    checkBalance(snapshot);
  }
});

test("pressure limits, thermal failure and invalid targets preserve plural clock snapshots", () => {
  const { building, scenario } = pair();
  scenario.roomTemperatures[0].temperatureK = 305;
  const limited = new FixedMultiApertureConvectionSimulation(
    building,
    scenario,
    options,
    undefined,
    undefined,
    { maxPressureFaceVisits: 1 },
  );
  const before = limited.snapshot();
  assert.throws(() => limited.advanceTo(0.125));
  assert.deepEqual(limited.snapshot(), before);
  const cooling = new FixedMultiApertureConvectionSimulation(
    building,
    scenario,
    insulated,
    undefined,
    undefined,
    {},
    walls(-rhoCv * 4000),
  );
  const coldBefore = cooling.snapshot();
  assert.throws(() => cooling.advanceTo(0.125), /temperature/);
  assert.deepEqual(cooling.snapshot(), coldBefore);
  const sim = new FixedMultiApertureConvectionSimulation(building, scenario, options);
  for (const target of [-1, NaN, Infinity, 1.1]) assert.throws(() => sim.advanceTo(target));
  sim.advanceTo(0.125);
  const checkpoint = sim.snapshot();
  assert.throws(() => sim.advanceTo(0));
  assert.deepEqual(sim.snapshot(), checkpoint);
});

test("two apertures reverse during a fixed-geometry run and keep gross donor-energy ledgers", () => {
  const { building, scenario } = pair();
  scenario.roomTemperatures[0].temperatureK = 305;
  const geometry = new FixedMultiApertureConvectionSimulation(building, scenario, insulated).grid;
  assert.deepEqual(geometry.shape, [1, 1, 2]);
  const U = createFixedMultiApertureMacOperators(geometry).zeroFaceField();
  const low = geometry.faceIndex("x", 0, 0, 0),
    high = geometry.faceIndex("x", 1, 0, 1);
  // Solenoidal start: through the upper opening, down and out the lower one.
  // Buoyancy of the warm interior opposes this prepared initial velocity.
  U.x[low] = U.x[high] = U.z[geometry.faceIndex("z", 0, 0, 1)] = -0.06;
  const make = () =>
    new FixedMultiApertureConvectionSimulation(building, scenario, insulated, undefined, U);
  const a = make(),
    b = make();
  let T = a.snapshot().temperatureK;
  const sums = {
    low: { incoming: 0, outgoing: 0, heatIn: 0, heatOut: 0 },
    high: { incoming: 0, outgoing: 0, heatIn: 0, heatOut: 0 },
  };
  const signs = { low: new Set(), high: new Set() };
  for (let i = 1; i <= 8; i++) {
    a.advanceTo(i / 8);
    const s = a.snapshot();
    assert.equal(s.work.accepted, i);
    assert.equal(s.work.attempts, i);
    assert.equal(s.lastStep.dtS, 0.125);
    for (const [id, index, outward, cell] of [
      ["low", low, -1, 0],
      ["high", high, 1, 1],
    ]) {
      const v = s.velocity.x[index] * outward * 0.125; // Open area is exactly 1 m².
      const z = sums[id];
      signs[id].add(Math.sign(v));
      if (v < 0) {
        z.incoming -= v;
        z.heatIn -= v * rhoCv * 300;
      } else {
        z.outgoing += v;
        z.heatOut += v * rhoCv * T[cell];
      }
      const ledger = s.balanceByOpening.find((row) => row.openingId === id);
      near(ledger.grossInflowM3, z.incoming, 1e-12);
      near(ledger.grossOutflowM3, z.outgoing, 1e-12);
      near(ledger.netOutwardM3, z.outgoing - z.incoming, 1e-12);
      near(ledger.grossInflowThermalEnergyJ, z.heatIn, 1e-7);
      near(ledger.grossOutflowThermalEnergyJ, z.heatOut, 1e-7);
      near(ledger.apertureThermalEnergyJ, z.heatIn - z.heatOut, 1e-7);
    }
    T = s.temperatureK;
  }
  for (const id of ["low", "high"]) assert.deepEqual(signs[id], new Set([-1, 1]));
  b.advanceTo(1);
  const whole = b.snapshot(),
    partitioned = a.snapshot();
  const { lastAdvance: wholeReport, ...wholeState } = whole;
  const { lastAdvance: incrementalReport, ...partitionedState } = partitioned;
  assert.equal(wholeReport.accepted, 8);
  assert.equal(incrementalReport.accepted, 1);
  assert.deepEqual(wholeState, partitionedState);
  near(whole.balance.netOutwardM3, 0, 1e-12);
  near(
    whole.balance.apertureThermalEnergyJ,
    Object.values(sums).reduce((n, r) => n + r.heatIn - r.heatOut, 0),
    1e-7,
  );
  const initialTemperatureK = scenario.roomTemperatures[0].temperatureK;
  const internal = (T[0] + T[1] - 2 * initialTemperatureK) * rhoCv; // Each cell is 1 m³.
  near(internal, whole.balance.apertureThermalEnergyJ, 1e-7);
});
