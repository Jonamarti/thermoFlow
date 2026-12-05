import test from "node:test";
import assert from "node:assert/strict";
import {
  ADIABATIC_THERMAL_BOUNDARIES,
  scenarioBuildingKey,
} from "../../dist/packages/domain/src/index.js";
import { createFixedApertureMacGrid } from "../../dist/packages/mesh/src/index.js";
import {
  createFixedApertureMacOperators,
  DRY_AIR_CV_J_KG_K,
  DRY_AIR_DENSITY_KG_M3,
} from "../../dist/packages/physics/src/index.js";
import { createFixedApertureConvectionStepper } from "../../dist/packages/simulation/src/index.js";

const axes = ["x", "y", "z"];
const rho = DRY_AIR_DENSITY_KG_M3;
const rhoCv = rho * DRY_AIR_CV_J_KG_K;
const options = Object.freeze({
  exteriorTemperatureK: 300,
  conductivityWmK: rhoCv * 0.01,
  viscosityM2S: 0.05,
  thermalExpansionPerK: 0.01,
  gravityMps2: 10,
});
const insulated = Object.freeze({
  ...options,
  conductivityWmK: 0,
  viscosityM2S: 0,
});

function near(actual, expected, tolerance = 1e-10) {
  assert.ok(Math.abs(actual - expected) <= tolerance, actual + " != " + expected);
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

function fixture(axis, sign, lengths = [1, 1, 2], h = 1, partial = false) {
  const [widthM, depthM, heightM] = lengths;
  const normal = axis === "x" ? 0 : 1;
  const tangent = 1 - normal;
  const mm = (value) => Math.round(value * 1000);
  const wallId = [axis, sign === -1 ? 0 : mm(lengths[normal]), 0, mm(lengths[tangent])].join(":");
  const building = {
    schemaVersion: 1,
    id: "open-coupled",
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
    time: { durationS: 1, maxStepS: 0.01 },
  };
  return createFixedApertureMacGrid(building, scenario);
}

function checkBalance(state) {
  const d = state.diagnostics;
  const b = d.balance;
  const scale = Math.max(b.initialKineticEnergyJ, b.finalKineticEnergyJ);
  assert.ok(Math.abs(b.mechanicalErrorJ) <= 1e-10 * scale);
  assert.ok(Math.abs(b.thermalRelativeError) <= 1e-12);
  near(b.netOutwardM3, 0, 1e-10);
  near(b.netOutwardKg, rho * b.netOutwardM3);
  near(b.grossOutflowM3 - b.grossInflowM3, b.netOutwardM3);
  near(b.volumeBalanceErrorM3, 0, 1e-10);
  assert.ok(d.projection.finalMaxDivergencePerS <= d.projection.tolerancePerS);
  assert.ok(d.finalMaxDualDivergencePerS <= 1e-10);
  near(
    b.finalInternalEnergyJ - b.initialInternalEnergyJ,
    b.apertureThermalEnergyJ + b.wallThermalEnergyJ,
    1e-7,
  );
}

function checkPair(grid, state, w, lowQ, highQ, dt) {
  const axis = grid.aperture.axis;
  const sign = grid.aperture.outwardSign;
  const normal = axes.indexOf(axis);
  const low = [0, 0, 0];
  low[normal] = sign < 0 ? 0 : 1;
  const high = [...low];
  high[2]++;
  const a = grid.faceIndex(axis, ...low);
  const b = grid.faceIndex(axis, ...high);
  near(state.velocity[axis][a], -sign * w);
  near(state.velocity[axis][b], sign * w);
  near(state.velocity.z[1], w);
  for (const component of axes) {
    for (let i = 0; i < state.velocity[component].length; i++) {
      if (grid.faceInfo(component, i).boundary === "solid") {
        assert.equal(state.velocity[component][i], 0);
      }
    }
  }
  near(state.pressurePa[0], (rho * lowQ) / dt);
  near(state.pressurePa[1], (rho * highQ) / dt);
  near(state.diagnostics.balance.grossInflowM3, dt * Math.abs(w));
  near(state.diagnostics.balance.grossOutflowM3, dt * Math.abs(w));
  near(state.diagnostics.balance.finalKineticEnergyJ, rho * w ** 2);
}

test("complete open split step preserves isothermal rest on every wall", () => {
  for (const axis of ["x", "y"]) {
    for (const sign of [-1, 1]) {
      const grid = fixture(axis, sign, [2, 1.2, 1.5], 0.6, true);
      const stepper = createFixedApertureConvectionStepper(grid, options);
      const velocity = createFixedApertureMacOperators(grid).zeroFaceField();
      const field = new Float64Array(grid.cellCount).fill(300);
      const state = accepted(stepper.attempt(field, velocity, 0.1));
      assert.deepEqual(state.temperatureK, field);
      assert.deepEqual(state.velocity, velocity);
      assert.notEqual(state.temperatureK, field);
      assert.notEqual(state.velocity.x, velocity.x);
      assert.ok(state.pressurePa.every((p) => p === 0));
      assert.equal(state.diagnostics.projection.matrixFaceVisits, 0);
      assert.equal(state.diagnostics.balance.finalKineticEnergyJ, 0);
      assert.equal(state.diagnostics.balance.grossInflowM3, 0);
      assert.equal(state.diagnostics.balance.apertureThermalEnergyJ, 0);
      assert.equal(state.diagnostics.balance.wallThermalEnergyJ, 0);
      checkBalance(state);
    }
  }
});

test("complete split generates warm and cold two-cell exchange without an imposed carrier", () => {
  for (const axis of ["x", "y"]) {
    for (const sign of [-1, 1]) {
      const grid = fixture(axis, sign);
      const stepper = createFixedApertureConvectionStepper(grid, insulated);
      const velocity = createFixedApertureMacOperators(grid).zeroFaceField();
      const dt = 0.4;
      for (const contrast of [-5, 0, 5]) {
        const temp = 300 + contrast;
        const field = new Float64Array([temp, temp]);
        const predictor = dt * 0.1 * contrast;
        const w = predictor / 2;
        const state = accepted(stepper.attempt(field, velocity, dt));
        checkPair(grid, state, w, -predictor / 4, predictor / 4, dt);
        const delta = -dt * Math.abs(w) * contrast;
        near(state.temperatureK[0], temp + (w > 0 ? delta : 0));
        near(state.temperatureK[1], temp + (w < 0 ? delta : 0));
        near(state.diagnostics.balance.buoyancyWorkJ, (rho * predictor ** 2) / 2);
        near(state.diagnostics.balance.projectionEnergyChangeJ, (-rho * predictor ** 2) / 4);
        near(state.diagnostics.balance.apertureThermalEnergyJ, rhoCv * delta);
        checkBalance(state);
      }
    }
  }
});

// Independent algebra on the three active degrees of freedom of two stacked unit cells.
// Express horizontal velocities in outward-normal orientation; reflection is implicit.
function referenceSplit(w, low, high, dt) {
  const f = Math.abs(w);
  let u = -w;
  let v = w;
  let z = w * (1 - dt * f);
  if (w >= 0) v -= 3 * dt * f ** 2;
  else u -= 3 * dt * f ** 2;
  const a = u + dt * 0.05 * (-9 * u + v);
  const b = v + dt * 0.05 * (u - 9 * v);
  z = z * (1 - 8 * dt * 0.05) + dt * 0.1 * ((low + high) / 2 - 300);
  const r0 = -a - z;
  const r1 = -b + z;
  const q0 = (3 * r0 + r1) / 8;
  const q1 = (r0 + 3 * r1) / 8;
  const nextW = z + q0 - q1;
  const g = Math.abs(nextW);
  const L = low + dt * g * (nextW >= 0 ? 300 - low : high - low);
  const H = high + dt * g * (nextW >= 0 ? low - high : 300 - high);
  return {
    w: nextW,
    q0,
    q1,
    low: L + dt * (0.01 * (H - L) + 0.4),
    high: H + dt * 0.01 * (L - H),
    apertureHeat: dt * rhoCv * g * (300 - (nextW >= 0 ? high : low)),
    wallHeat: dt * rhoCv * 0.4,
  };
}

test("ten coupled steps match an independent split recurrence on four walls in both directions", (t) => {
  const reports = [];
  for (const axis of ["x", "y"]) {
    for (const sign of [-1, 1]) {
      for (const contrast of [-5, 5]) {
        const grid = fixture(axis, sign);
        const stepper = createFixedApertureConvectionStepper(grid, options, walls(rhoCv * 0.4));
        let velocity = createFixedApertureMacOperators(grid).zeroFaceField();
        let field = new Float64Array([300 + contrast, 300 + contrast]);
        let ref = { w: 0, low: field[0], high: field[1] };
        let heat = 0;
        let volume = 0;
        const initialEnergy = rhoCv * (field[0] + field[1]);
        for (let i = 0; i < 10; i++) {
          const dt = 0.1;
          ref = referenceSplit(ref.w, ref.low, ref.high, dt);
          const state = accepted(stepper.attempt(field, velocity, dt));
          checkPair(grid, state, ref.w, ref.q0, ref.q1, dt);
          near(state.temperatureK[0], ref.low);
          near(state.temperatureK[1], ref.high);
          near(state.diagnostics.balance.apertureThermalEnergyJ, ref.apertureHeat, 1e-8);
          near(state.diagnostics.balance.wallThermalEnergyJ, ref.wallHeat);
          checkBalance(state);
          heat += state.diagnostics.balance.apertureThermalEnergyJ + ref.wallHeat;
          volume += state.diagnostics.balance.grossInflowM3;
          velocity = state.velocity;
          field = state.temperatureK;
        }
        near(rhoCv * (field[0] + field[1]) - initialEnergy, heat, 1e-7);
        reports.push({ axis, sign, contrast, w: ref.w, temperaturesK: [...field], volume, heat });
      }
    }
  }
  t.diagnostic(JSON.stringify({ kind: "open-coupled-pair", reports }));
});

// Continuous-in-time two-cell semidiscrete equations obtained by projecting the
// three component ODEs; independent RK4 integration, not the split stepper.
function derivative([w, low, high]) {
  const f = Math.abs(w);
  return [
    -1.25 * w * f - 9 * 0.05 * w + 0.05 * ((low + high) / 2 - 300),
    f * (w >= 0 ? 300 - low : high - low) + 0.01 * (high - low) + 0.4,
    f * (w >= 0 ? low - high : 300 - high) + 0.01 * (low - high),
  ];
}

function rk4(n) {
  const dt = 1 / n;
  let state = [0, 305, 305];
  const add = (a, b, factor) => a.map((value, i) => value + factor * b[i]);
  for (let i = 0; i < n; i++) {
    const a = derivative(state);
    const b = derivative(add(state, a, dt / 2));
    const c = derivative(add(state, b, dt / 2));
    const d = derivative(add(state, c, dt));
    state = state.map((value, j) => value + (dt * (a[j] + 2 * b[j] + 2 * c[j] + d[j])) / 6);
  }
  return state;
}

test("complete split converges at first order in time against independent two-cell ODE", (t) => {
  const reference = rk4(4096);
  const coarseReference = rk4(2048);
  reference.forEach((value, i) => near(value, coarseReference[i], 1e-10));
  const grid = fixture("x", 1);
  const stepper = createFixedApertureConvectionStepper(grid, options, walls(rhoCv * 0.4));
  const errors = [];
  for (const n of [8, 16, 32, 64]) {
    let velocity = createFixedApertureMacOperators(grid).zeroFaceField();
    let field = new Float64Array([305, 305]);
    for (let i = 0; i < n; i++) {
      const state = accepted(stepper.attempt(field, velocity, 1 / n));
      checkBalance(state);
      velocity = state.velocity;
      field = state.temperatureK;
    }
    // Dimensionless norm, using 1 m/s and 1 K as reference scales.
    errors.push(
      Math.hypot(velocity.z[1] - reference[0], field[0] - reference[1], field[1] - reference[2]),
    );
  }
  const ratios = errors.slice(1).map((error, i) => errors[i] / error);
  for (const ratio of ratios) assert.ok(ratio >= 1.8 && ratio <= 2.2);
  t.diagnostic(JSON.stringify({ kind: "open-coupled-temporal", reference, errors, ratios }));
});

test("partial aperture produces conservative exchange from rest over multiple steps", (t) => {
  const reports = [];
  for (const contrast of [-5, 5]) {
    const grid = fixture("x", 1, [2, 1.2, 1.5], 0.6, true);
    const stepper = createFixedApertureConvectionStepper(grid, options);
    let velocity = createFixedApertureMacOperators(grid).zeroFaceField();
    let field = new Float64Array(grid.cellCount).fill(300 + contrast);
    const initial = rhoCv * grid.cellVolumeM3 * field.reduce((sum, value) => sum + value, 0);
    let heat = 0;
    let volume = 0;
    let maxDivergence = 0;
    let state;
    for (let i = 0; i < 20; i++) {
      state = accepted(stepper.attempt(field, velocity, 0.025));
      checkBalance(state);
      const d = state.diagnostics;
      heat += d.balance.apertureThermalEnergyJ;
      volume += d.balance.grossInflowM3;
      maxDivergence = Math.max(maxDivergence, d.projection.finalMaxDivergencePerS);
      field = state.temperatureK;
      velocity = state.velocity;
    }
    assert.ok(volume > 0);
    assert.ok(contrast * heat < 0);
    near(state.diagnostics.balance.finalInternalEnergyJ - initial, heat, 1e-7);
    reports.push({ contrast, volume, heat, maxDivergence, meanK: state.thermal.meanTemperatureK });
  }
  t.diagnostic(JSON.stringify({ kind: "open-coupled-partial", reports }));
});

test("post-projection stability rejects a candidate without mutating caller state", () => {
  const grid = fixture("x", 1);
  const velocity = createFixedApertureMacOperators(grid).zeroFaceField();
  const field = new Float64Array([305, 305]);
  const stepper = createFixedApertureConvectionStepper(grid, insulated);
  assert.equal(stepper.initialCapS(velocity), Infinity);
  const rejected = stepper.attempt(field, velocity, 4);
  assert.equal(rejected.accepted, false);
  near(rejected.capS, 0.5);
  assert.ok(!Object.hasOwn(rejected, "state"));
  assert.deepEqual([...field], [305, 305]);
  assert.deepEqual(velocity, createFixedApertureMacOperators(grid).zeroFaceField());
  const state = accepted(stepper.attempt(field, velocity, rejected.capS));
  checkBalance(state);
  state.temperatureK.fill(0);
  state.velocity.x.fill(0);
  state.pressurePa.fill(0);
  const retry = accepted(stepper.attempt(field, velocity, rejected.capS));
  assert.ok(retry.temperatureK.every((value) => value > 300));
  checkBalance(retry);
});

test("invalid inputs, pressure budget exhaustion and unsafe final thermal state fail atomically", () => {
  const grid = fixture("x", 1);
  const mac = createFixedApertureMacOperators(grid);
  const velocity = mac.zeroFaceField();
  const field = new Float64Array([305, 305]);
  const stepper = createFixedApertureConvectionStepper(grid, options);
  for (const dt of [0, -1, NaN, Infinity, 100]) {
    assert.throws(() => stepper.attempt(field, velocity, dt));
  }
  assert.throws(() => stepper.attempt(field, velocity, 0.1, { maxFaceVisits: 1 }));
  assert.throws(() => stepper.attempt(new Float64Array([311, 300]), velocity, 0.1), /Boussinesq/);
  const heating = createFixedApertureConvectionStepper(grid, insulated, walls(rhoCv * 200));
  assert.throws(() => heating.attempt(field, velocity, 0.1), /Boussinesq/);
  const cooling = createFixedApertureConvectionStepper(grid, insulated, walls(-rhoCv * 4000));
  assert.throws(() => cooling.attempt(field, velocity, 0.1), /temperature/);
  assert.deepEqual([...field], [305, 305]);
  assert.deepEqual(velocity, mac.zeroFaceField());
  velocity.x[1] = 1;
  assert.throws(() => stepper.attempt(field, velocity, 0.1), /near-solenoidal/);
  assert.equal(velocity.x[1], 1);
  for (const exteriorTemperatureK of [0, NaN, Infinity]) {
    assert.throws(() =>
      createFixedApertureConvectionStepper(grid, { ...options, exteriorTemperatureK }),
    );
  }
});
