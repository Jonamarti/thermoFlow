import test from "node:test";
import assert from "node:assert/strict";
import {
  ADIABATIC_THERMAL_BOUNDARIES,
  scenarioBuildingKey,
} from "../../dist/packages/domain/src/index.js";
import {
  createFixedApertureMacOperators,
  DRY_AIR_CV_J_KG_K,
  DRY_AIR_DENSITY_KG_M3,
} from "../../dist/packages/physics/src/index.js";
import {
  createFixedApertureConvectionStepper,
  diagnoseFixedApertureHeightProfile,
  FixedApertureConvectionSimulation,
} from "../../dist/packages/simulation/src/index.js";

const rho = DRY_AIR_DENSITY_KG_M3;
const rhoCv = rho * DRY_AIR_CV_J_KG_K;
const options = Object.freeze({
  conductivityWmK: rhoCv * 0.01,
  viscosityM2S: 0.05,
  thermalExpansionPerK: 0.01,
  gravityMps2: 10,
});
const insulated = Object.freeze({ ...options, conductivityWmK: 0, viscosityM2S: 0 });

function near(actual, expected, tolerance = 1e-10) {
  assert.ok(Math.abs(actual - expected) <= tolerance, actual + " != " + expected);
}

function walls(floorFlux) {
  return {
    schemaVersion: 1,
    surfaces: {
      ...ADIABATIC_THERMAL_BOUNDARIES.surfaces,
      floor: { kind: "flux", fluxWm2: floorFlux },
    },
  };
}

function fixture(
  axis,
  sign,
  lengths = [1, 1, 2],
  h = 1,
  partial = false,
  time = { durationS: 1, maxStepS: 0.125 },
) {
  const [widthM, depthM, heightM] = lengths;
  const normal = axis === "x" ? 0 : 1;
  const tangent = 1 - normal;
  const mm = (value) => Math.round(value * 1000);
  const wallId = [axis, sign === -1 ? 0 : mm(lengths[normal]), 0, mm(lengths[tangent])].join(":");
  const building = {
    schemaVersion: 1,
    id: "open-clock",
    heightM,
    rooms: [{ id: "room", xM: 0, yM: 0, widthM, depthM }],
    openings: [
      {
        id: "window",
        wallId,
        kind: "window",
        offsetM: 0,
        widthM: partial ? lengths[tangent] / 2 : lengths[tangent],
        sillM: partial ? 0.5 : 0,
        heightM: partial ? 1 : heightM,
        operation: "casement",
        hinge: "start",
        swing: "positive",
        shutter: false,
      },
    ],
  };
  const scenario = {
    schemaVersion: 1,
    buildingId: building.id,
    buildingKey: scenarioBuildingKey(building),
    roomTemperatures: [{ roomId: "room", temperatureK: 300 }],
    exteriorTemperatureK: 300,
    openingStates: [
      { openingId: "window", mode: "casement", angleRad: Math.PI / 2, shutter: null },
    ],
    mesh: { cellSizeM: h },
    time,
  };
  return { building, scenario };
}

function checkBalance(s) {
  const b = s.balance;
  near(b.finalInternalEnergyJ, s.internalEnergyJ);
  near(b.finalKineticEnergyJ, s.kineticEnergyJ);
  assert.ok(Math.abs(b.thermalRelativeError) <= 1e-10);
  assert.ok(
    Math.abs(b.mechanicalErrorJ) <=
      1e-10 *
        Math.max(b.initialKineticEnergyJ, b.finalKineticEnergyJ, b.absoluteMechanicalExchangeJ),
  );
  assert.ok(Math.abs(b.volumeBalanceErrorM3) <= b.volumeRoundoffToleranceM3);
  assert.ok(Math.abs(b.grossVolumeIdentityErrorM3) <= b.volumeRoundoffToleranceM3);
  assert.ok(Math.abs(b.massIdentityErrorKg) <= rho * b.volumeRoundoffToleranceM3);
  assert.ok(Math.abs(b.netOutwardM3) <= b.maxNetVolumeImbalanceM3 + b.volumeRoundoffToleranceM3);
  near(b.grossInflowKg, rho * b.grossInflowM3);
  near(b.grossOutflowKg, rho * b.grossOutflowM3);
  near(
    b.finalInternalEnergyJ - b.initialInternalEnergyJ,
    b.apertureThermalEnergyJ + b.wallThermalEnergyJ,
    1e-7,
  );
}

test("fixed aperture clock preserves rest, exact target and reset on all four walls", () => {
  for (const axis of ["x", "y"]) {
    for (const sign of [-1, 1]) {
      const { building, scenario } = fixture(axis, sign);
      const sim = new FixedApertureConvectionSimulation(building, scenario, options);
      const initial = sim.snapshot();
      assert.equal(initial.pressurePa, null);
      assert.equal(initial.lastStep, null);
      assert.equal(initial.elapsedS, 0);
      assert.equal(initial.referenceMassKg, 2 * rho);
      sim.advanceTo(0.5);
      const first = sim.snapshot();
      assert.equal(first.elapsedS, 0.5);
      assert.equal(first.work.accepted, 4);
      assert.equal(first.work.attempts, 4);
      assert.equal(first.work.pressureIterations, 0);
      assert.deepEqual(first.temperatureK, initial.temperatureK);
      assert.deepEqual(first.velocity, initial.velocity);
      assert.ok(first.pressurePa.every((p) => p === 0));
      assert.equal(first.balance.grossInflowM3, 0);
      checkBalance(first);
      sim.advanceTo(0.5);
      assert.deepEqual(sim.snapshot(), first);
      sim.advanceTo(1);
      const final = sim.snapshot();
      assert.equal(final.elapsedS, 1);
      assert.equal(final.work.accepted, 8);
      assert.equal(final.lastAdvance.accepted, 4);
      assert.equal(final.work.attemptFaceUpdates, 8 * sim.grid.totalFaceCount);
      checkBalance(final);
      sim.reset();
      assert.deepEqual(sim.snapshot(), initial);
      sim.advanceTo(0.5);
      assert.deepEqual(sim.snapshot(), first);
    }
  }
});

test("clock matches independently accumulated eight pure split steps and owns all snapshots", () => {
  const { building, scenario } = fixture("x", 1);
  scenario.roomTemperatures[0].temperatureK = 305;
  const boundary = walls(rhoCv * 0.4);
  const initialT = new Float64Array([305, 305]);
  const sim = new FixedApertureConvectionSimulation(
    building,
    scenario,
    options,
    initialT,
    undefined,
    {},
    boundary,
  );
  const initial = sim.snapshot();
  const stepper = createFixedApertureConvectionStepper(
    sim.grid,
    { ...options, exteriorTemperatureK: 300 },
    boundary,
  );
  let velocity = createFixedApertureMacOperators(sim.grid).zeroFaceField();
  let field = initialT.slice();
  let volume = 0;
  let apertureHeat = 0;
  let wallHeat = 0;
  let pressureVisits = 0;
  let pressureIterations = 0;
  let state;
  for (let i = 0; i < 8; i++) {
    const attempt = stepper.attempt(field, velocity, 0.125);
    assert.ok(attempt.accepted);
    state = attempt.state;
    const d = state.diagnostics;
    volume += d.balance.grossInflowM3;
    apertureHeat += d.balance.apertureThermalEnergyJ;
    wallHeat += d.balance.wallThermalEnergyJ;
    pressureVisits += d.projection.matrixFaceVisits;
    pressureIterations += d.projection.iterations;
    field = state.temperatureK;
    velocity = state.velocity;
  }
  initialT.fill(100);
  boundary.surfaces.floor.fluxWm2 = 0;
  initial.temperatureK.fill(0);
  initial.velocity.x.fill(0);
  sim.advanceTo(1);
  const s = sim.snapshot();
  assert.deepEqual(s.temperatureK, field);
  assert.deepEqual(s.velocity, velocity);
  assert.deepEqual(s.pressurePa, state.pressurePa);
  assert.equal(s.work.accepted, 8);
  assert.equal(s.work.attempts, 8);
  assert.equal(s.work.pressureFaceVisits, pressureVisits);
  assert.equal(s.work.pressureIterations, pressureIterations);
  near(s.balance.grossInflowM3, volume);
  near(s.balance.apertureThermalEnergyJ, apertureHeat, 1e-8);
  near(s.balance.wallThermalEnergyJ, wallHeat, 1e-8);
  near(s.balance.surfaceEnergyJ.floor, rhoCv * 0.4);
  checkBalance(s);
  s.velocity.z.fill(99);
  s.temperatureK.fill(99);
  s.pressurePa.fill(99);
  assert.deepEqual(sim.snapshot().temperatureK, field);
  assert.deepEqual(sim.snapshot().velocity, velocity);
  sim.reset();
  assert.deepEqual([...sim.snapshot().temperatureK], [305, 305]);
});

test("post-projection cap retries advance the whole interval and count rejected work", () => {
  const { building, scenario } = fixture("x", 1, [1, 1, 2], 1, false, {
    durationS: 4,
    maxStepS: 4,
  });
  scenario.roomTemperatures[0].temperatureK = 305;
  const sim = new FixedApertureConvectionSimulation(building, scenario, insulated);
  sim.advanceTo(4);
  const s = sim.snapshot();
  assert.equal(s.elapsedS, 4);
  // Independent three-degree-of-freedom adaptive recurrence, documented on #87.
  assert.equal(s.work.attempts, 8);
  assert.equal(s.work.accepted, 5);
  near(s.velocity.z[1], 0.33465008236534866);
  near(s.temperatureK[0], 301.04807322232085);
  near(s.temperatureK[1], 303.1148201866783);
  near(s.balance.grossInflowM3, 1.2691110873265465);
  assert.equal(s.work.attemptFaceUpdates, s.work.attempts * sim.grid.totalFaceCount);
  assert.ok(s.work.pressureIterations >= s.work.attempts);
  assert.ok(s.balance.grossInflowM3 > 0);
  assert.ok(s.balance.apertureThermalEnergyJ < 0);
  checkBalance(s);
});

test("failed retry and later substep budget exhaustion rollback fields, ledgers and clock", () => {
  const long = fixture("x", 1, [1, 1, 2], 1, false, { durationS: 4, maxStepS: 4 });
  long.scenario.roomTemperatures[0].temperatureK = 305;
  const retry = new FixedApertureConvectionSimulation(
    long.building,
    long.scenario,
    insulated,
    undefined,
    undefined,
    { maxAttempts: 1 },
  );
  const before = retry.snapshot();
  assert.throws(() => retry.advanceTo(4), /work budget/);
  assert.deepEqual(retry.snapshot(), before);
  const { building, scenario } = fixture("x", 1);
  scenario.roomTemperatures[0].temperatureK = 305;
  const sim = new FixedApertureConvectionSimulation(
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

test("partial aperture clock conserves heat and volume over multiple advance calls", (t) => {
  const reports = [];
  for (const contrast of [-5, 5]) {
    const { building, scenario } = fixture("x", 1, [2, 1.2, 1.5], 0.6, true, {
      durationS: 1,
      maxStepS: 0.03125,
    });
    scenario.roomTemperatures[0].temperatureK = 300 + contrast;
    const sim = new FixedApertureConvectionSimulation(building, scenario, options);
    for (const target of [0.25, 0.5, 0.75, 1]) {
      sim.advanceTo(target);
      checkBalance(sim.snapshot());
    }
    const s = sim.snapshot();
    assert.equal(s.elapsedS, 1);
    assert.equal(s.work.accepted, 32);
    assert.equal(s.work.attempts, 32);
    assert.equal(s.lastAdvance.accepted, 8);
    assert.ok(s.balance.grossInflowM3 > 0);
    assert.ok(contrast * s.balance.apertureThermalEnergyJ < 0);
    reports.push({
      contrast,
      accepted: s.work.accepted,
      volumeM3: s.balance.grossInflowM3,
      heatJ: s.balance.apertureThermalEnergyJ,
      meanK: s.meanTemperatureK,
      relativeError: s.balance.thermalRelativeError,
      netM3: s.balance.netOutwardM3,
    });
  }
  t.diagnostic(JSON.stringify({ kind: "open-clock-partial", reports }));
});

test("pressure work, invalid targets, thermal failures and invalid initial fields are atomic", () => {
  const { building, scenario } = fixture("x", 1);
  scenario.roomTemperatures[0].temperatureK = 305;
  const limited = new FixedApertureConvectionSimulation(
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
  const cooling = new FixedApertureConvectionSimulation(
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
  const sim = new FixedApertureConvectionSimulation(building, scenario, options);
  for (const t of [-1, NaN, Infinity, 1.1]) assert.throws(() => sim.advanceTo(t));
  assert.equal(sim.snapshot().elapsedS, 0);
  const invalid = createFixedApertureMacOperators(sim.grid).zeroFaceField();
  invalid.x[1] = 1;
  assert.throws(
    () => new FixedApertureConvectionSimulation(building, scenario, options, undefined, invalid),
    /near-solenoidal/,
  );
  assert.throws(
    () =>
      new FixedApertureConvectionSimulation(
        building,
        scenario,
        options,
        new Float64Array([305, 311]),
      ),
    /Boussinesq/,
  );
  for (const maxAttempts of [0, 1001, NaN]) {
    assert.throws(
      () =>
        new FixedApertureConvectionSimulation(building, scenario, options, undefined, undefined, {
          maxAttempts,
        }),
      /work limit/,
    );
  }
  sim.advanceTo(0.125);
  const checkpoint = sim.snapshot();
  assert.throws(() => sim.advanceTo(0));
  assert.deepEqual(sim.snapshot(), checkpoint);
});

test("height profile resolves independent gross and signed flow on every aperture orientation", () => {
  for (const axis of ["x", "y"]) {
    for (const sign of [-1, 1]) {
      const { building, scenario } = fixture(axis, sign, [2, 2, 2], 0.5, true);
      const sim = new FixedApertureConvectionSimulation(building, scenario, options);
      const g = sim.grid;
      const a = g.aperture;
      const velocity = createFixedApertureMacOperators(g).zeroFaceField();
      for (let k = a.zStartIndex; k < a.zEndIndex; k++) {
        for (let j = a.tangentStartIndex; j < a.tangentEndIndex; j++) {
          const i =
            axis === "x"
              ? g.faceIndex(axis, a.facePlaneIndex, j, k)
              : g.faceIndex(axis, j, a.facePlaneIndex, k);
          // Both signs occur in each height band; gross flow is not the signed sum.
          const speeds = k === a.zStartIndex ? [-2, 1] : [-1, 2];
          velocity[axis][i] = sign * speeds[j - a.tangentStartIndex];
        }
      }
      const before = velocity[axis].slice();
      const result = diagnoseFixedApertureHeightProfile(g, velocity);
      assert.deepEqual(result, [
        { zLowM: 0.5, zHighM: 1, inflowM3S: 0.5, outflowM3S: 0.25, netOutwardM3S: -0.25 },
        { zLowM: 1, zHighM: 1.5, inflowM3S: 0.25, outflowM3S: 0.5, netOutwardM3S: 0.25 },
      ]);
      assert.deepEqual(velocity[axis], before);
      assert.ok(Object.isFrozen(result));
      assert.ok(result.every(Object.isFrozen));
      const solid = Array.from({ length: g.faceCounts.z }, (_, i) => i).find(
        (i) => g.faceInfo("z", i).boundary === "solid",
      );
      velocity.z[solid] = 1;
      assert.throws(() => diagnoseFixedApertureHeightProfile(g, velocity), /solid boundary/);
    }
  }
});
