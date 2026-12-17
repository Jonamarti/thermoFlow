import test from "node:test";
import assert from "node:assert/strict";
import {
  ADIABATIC_THERMAL_BOUNDARIES,
  scenarioBuildingKey,
} from "../../dist/packages/domain/src/index.js";
import {
  createFixedApertureMacGrid,
  createFixedMultiApertureMacGrid,
} from "../../dist/packages/mesh/src/index.js";
import {
  createFixedApertureMacOperators,
  createFixedMultiApertureMacOperators,
  DRY_AIR_CV_J_KG_K,
  DRY_AIR_DENSITY_KG_M3,
} from "../../dist/packages/physics/src/index.js";

import {
  createFixedApertureConvectionStepper,
  createFixedMultiApertureConvectionStepper,
} from "../../dist/packages/simulation/src/index.js";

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
const insulated = { ...options, conductivityWmK: 0, viscosityM2S: 0 };

function near(actual, expected, tolerance = 1e-9) {
  assert.ok(Math.abs(actual - expected) <= tolerance, actual + " != " + expected);
}

function fixture(lengths, h, plans, active = plans.map((p) => p[0])) {
  const [widthM, depthM, heightM] = lengths;
  const building = {
    schemaVersion: 1,
    id: "multi-coupled",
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
    roomTemperatures: [{ roomId: "room", temperatureK: 305 }],
    exteriorTemperatureK: 300,
    openingStates: plans.map(([id]) => ({
      openingId: id,
      mode: active.includes(id) ? "casement" : "closed",
      angleRad: active.includes(id) ? Math.PI / 2 : 0,
      shutter: null,
    })),
    mesh: { cellSizeM: h },
    time: { durationS: 1, maxStepS: 0.01 },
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
  return { building, scenario, grid: createFixedMultiApertureMacGrid(building, scenario) };
}

function checkBalance(state) {
  const d = state.diagnostics;
  const b = d.balance;
  // Intermediate work can be nonzero even when projection restores hydrostatic rest.
  // Use the documented whole-step energy scale, not just endpoint kinetic energy.
  const scale = Math.max(
    b.initialKineticEnergyJ,
    b.finalKineticEnergyJ,
    Math.abs(b.momentumEnergyChangeJ),
    Math.abs(b.viscosityEnergyChangeJ),
    Math.abs(b.buoyancyWorkJ),
    Math.abs(b.projectionEnergyChangeJ),
  );
  assert.ok(Math.abs(b.mechanicalErrorJ) <= 1e-10 * scale);
  assert.ok(Math.abs(b.thermalRelativeError) <= 1e-12);
  near(b.netOutwardM3, 0, 1e-10);
  near(b.netOutwardKg, rho * b.netOutwardM3);
  near(b.grossOutflowM3 - b.grossInflowM3, b.netOutwardM3);
  near(b.volumeBalanceErrorM3, 0, 1e-10);
  assert.ok(d.projection.finalMaxDivergencePerS <= d.projection.tolerancePerS);
  near(
    b.finalInternalEnergyJ - b.initialInternalEnergyJ,
    b.apertureThermalEnergyJ + b.wallThermalEnergyJ,
    1e-7,
  );
  for (const key of [
    "grossInflowM3",
    "grossOutflowM3",
    "netOutwardM3",
    "netOutwardKg",
    "apertureThermalEnergyJ",
  ]) {
    near(
      d.balanceByOpening.reduce((sum, item) => sum + item[key], 0),
      b[key],
      1e-8,
    );
  }
  assert.ok(Object.isFrozen(d.balanceByOpening));
  assert.ok(d.balanceByOpening.every(Object.isFrozen));
}

function checkPair(grid, state, w, q0, q1, dt) {
  near(state.velocity.x[grid.faceIndex("x", 0, 0, 0)], w);
  near(state.velocity.x[grid.faceIndex("x", 1, 0, 1)], w);
  near(state.velocity.z[1], w);
  near(state.pressurePa[0], (rho * q0) / dt);
  near(state.pressurePa[1], (rho * q1) / dt);
  const d = state.diagnostics;
  near(d.balance.finalKineticEnergyJ, rho * w ** 2);
  assert.deepEqual(
    d.balanceByOpening.map((item) => item.openingId),
    ["high", "low"],
  );
  near(d.balanceByOpening[0].netOutwardM3, dt * w);
  near(d.balanceByOpening[1].netOutwardM3, -dt * w);
  near(d.balance.grossInflowM3, dt * Math.abs(w));
  near(d.balance.grossOutflowM3, dt * Math.abs(w));
  for (const axis of axes) {
    for (let i = 0; i < state.velocity[axis].length; i++) {
      if (grid.faceInfo(axis, i).boundary === "solid") assert.equal(state.velocity[axis][i], 0);
    }
  }
  checkBalance(state);
}

test("low and high opposite windows exchange independently from buoyancy at rest", () => {
  const { grid } = pair();
  const mac = createFixedMultiApertureMacOperators(grid);
  const stepper = createFixedMultiApertureConvectionStepper(grid, insulated);
  for (const contrast of [-5, 0, 5]) {
    const dt = 0.4;
    const temp = 300 + contrast;
    const initial = new Float64Array([temp, temp]);
    const velocity = mac.zeroFaceField();
    const predictor = dt * 0.1 * contrast;
    const w = predictor / 2;
    const state = accepted(stepper.attempt(initial, velocity, dt));
    checkPair(grid, state, w, -predictor / 4, predictor / 4, dt);
    const delta = -dt * Math.abs(w) * contrast;
    near(state.temperatureK[0], temp + (w > 0 ? delta : 0));
    near(state.temperatureK[1], temp + (w < 0 ? delta : 0));
    near(state.diagnostics.balance.buoyancyWorkJ, (rho * predictor ** 2) / 2);
    near(state.diagnostics.balance.projectionEnergyChangeJ, (-rho * predictor ** 2) / 4);
    near(state.diagnostics.balance.apertureThermalEnergyJ, rhoCv * delta);
    const [high, low] = state.diagnostics.balanceByOpening;
    near(high.apertureThermalEnergyJ, -dt * rhoCv * w * (w >= 0 ? temp : 300));
    near(low.apertureThermalEnergyJ, dt * rhoCv * w * (w >= 0 ? 300 : temp));
    assert.deepEqual(initial, new Float64Array([temp, temp]));
    assert.deepEqual(velocity, mac.zeroFaceField());
  }
});

// Independent clipped three-node algebra: the two normal half nodes are on different walls.
function referenceSplit(w, low, high, dt) {
  const f = Math.abs(w);
  let u = w;
  let v = w;
  let z = w * (1 - dt * f);
  if (w >= 0) v -= 2 * dt * w * f;
  else u -= 2 * dt * w * f;
  u *= 1 - 9 * 0.05 * dt;
  v *= 1 - 9 * 0.05 * dt;
  z = z * (1 - 8 * 0.05 * dt) + dt * 0.1 * ((low + high) / 2 - 300);
  const r0 = u - z;
  const r1 = -v + z;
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

test("ten plural split steps match independent recurrence for warm and cold air", () => {
  const { grid } = pair();
  const mac = createFixedMultiApertureMacOperators(grid);
  const stepper = createFixedMultiApertureConvectionStepper(grid, options, walls(rhoCv * 0.4));
  for (const contrast of [-5, 5]) {
    let velocity = mac.zeroFaceField();
    let field = new Float64Array([300 + contrast, 300 + contrast]);
    let ref = { w: 0, low: field[0], high: field[1] };
    for (let i = 0; i < 10; i++) {
      const dt = 0.1;
      ref = referenceSplit(ref.w, ref.low, ref.high, dt);
      const state = accepted(stepper.attempt(field, velocity, dt));
      checkPair(grid, state, ref.w, ref.q0, ref.q1, dt);
      near(state.temperatureK[0], ref.low);
      near(state.temperatureK[1], ref.high);
      near(state.diagnostics.balance.apertureThermalEnergyJ, ref.apertureHeat, 1e-8);
      near(state.diagnostics.balance.wallThermalEnergyJ, ref.wallHeat);
      field = state.temperatureK;
      velocity = state.velocity;
    }
  }
});

function derivative([w, low, high]) {
  const f = Math.abs(w);
  return [
    -w * f - 8.5 * 0.05 * w + 0.05 * ((low + high) / 2 - 300),
    f * (w >= 0 ? 300 - low : high - low) + 0.01 * (high - low) + 0.4,
    f * (w >= 0 ? low - high : 300 - high) + 0.01 * (low - high),
  ];
}

function rk4(n, contrast) {
  const dt = 1 / n;
  let state = [0, 300 + contrast, 300 + contrast];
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

test("plural split converges at first order in time against independent ODE", (t) => {
  const { grid } = pair();
  const mac = createFixedMultiApertureMacOperators(grid);
  const stepper = createFixedMultiApertureConvectionStepper(grid, options, walls(rhoCv * 0.4));
  for (const contrast of [-5, 5]) {
    const reference = rk4(4096, contrast);
    const coarse = rk4(2048, contrast);
    reference.forEach((value, i) => near(value, coarse[i], 1e-10));
    const errors = [];
    for (const n of [8, 16, 32, 64]) {
      let field = new Float64Array([300 + contrast, 300 + contrast]);
      let velocity = mac.zeroFaceField();
      for (let i = 0; i < n; i++) {
        const state = accepted(stepper.attempt(field, velocity, 1 / n));
        checkBalance(state);
        field = state.temperatureK;
        velocity = state.velocity;
      }
      errors.push(
        Math.hypot(velocity.z[1] - reference[0], field[0] - reference[1], field[1] - reference[2]),
      );
    }
    const ratios = errors.slice(1).map((error, i) => errors[i] / error);
    for (const ratio of ratios) assert.ok(ratio >= 1.8 && ratio <= 2.2);
    t.diagnostic(JSON.stringify({ kind: "multi-coupled-temporal", contrast, reference, ratios }));
  }
});

test("four-wall partial openings preserve rest and conservative warm or cold exchange", () => {
  const { building, scenario } = fixture([2, 1.2, 1.5], 0.6, [
    ["a", "x:0:0:1200", 0, 0.6, 0.5, 1],
    ["b", "x:2000:0:1200", 0, 0.6, 0.5, 1],
    ["c", "y:0:0:2000", 0, 1, 0.5, 1],
    ["d", "y:1200:0:2000", 0, 1, 0.5, 1],
  ]);
  const grid = createFixedMultiApertureMacGrid(building, scenario);
  const mac = createFixedMultiApertureMacOperators(grid);
  const stepper = createFixedMultiApertureConvectionStepper(grid, options);
  for (const contrast of [-5, 0, 5]) {
    let field = new Float64Array(grid.cellCount).fill(300 + contrast);
    let velocity = mac.zeroFaceField();
    let heat = 0;
    let volume = 0;
    for (let i = 0; i < 20; i++) {
      const state = accepted(stepper.attempt(field, velocity, 0.025));
      checkBalance(state);
      heat += state.diagnostics.balance.apertureThermalEnergyJ;
      volume += state.diagnostics.balance.grossInflowM3;
      field = state.temperatureK;
      velocity = state.velocity;
    }
    if (contrast === 0) {
      assert.deepEqual(velocity, mac.zeroFaceField());
      assert.ok(field.every((value) => value === 300));
      assert.equal(heat, 0);
    } else {
      assert.ok(volume > 0);
      assert.ok(contrast * heat < 0);
    }
  }
});

test("single-opening plural candidate is exactly equal to singular candidate apart from ledgers", () => {
  const { grid, building, scenario } = pair(["low"]);
  const single = createFixedApertureMacGrid(building, scenario);
  const velocity = createFixedApertureMacOperators(single).zeroFaceField();
  const field = new Float64Array([305, 305]);
  const plural = createFixedMultiApertureConvectionStepper(grid, options);
  const singular = createFixedApertureConvectionStepper(single, options);
  const p = accepted(plural.attempt(field, velocity, 0.1));
  const baseline = accepted(singular.attempt(field, velocity, 0.1));
  const { balanceByOpening, momentum, projection, thermalAdvection, ...rest } = p.diagnostics;
  const { exchangeByOpening, ...m } = momentum;
  const { initialVolumeFlowByOpening, finalVolumeFlowByOpening, ...pr } = projection;
  const { volumeFlowByOpening, thermalEnergyByOpening, ...a } = thermalAdvection;
  assert.deepEqual(p.temperatureK, baseline.temperatureK);
  assert.deepEqual(p.velocity, baseline.velocity);
  assert.deepEqual(p.pressurePa, baseline.pressurePa);
  assert.deepEqual(p.thermal, baseline.thermal);
  assert.deepEqual(
    { ...rest, momentum: m, projection: pr, thermalAdvection: a },
    baseline.diagnostics,
  );
  assert.equal(balanceByOpening.length, 1);
  // One low opening and no other open face: the two-cell pressure system is
  // [[3,-1],[-1,1]], with RHS [-w,w], so q=[0,w] and all velocity vanishes.
  const predictor = 0.1 * 0.1 * 5;
  const work = (rho * predictor ** 2) / 2;
  for (const axis of axes) {
    for (const speed of p.velocity[axis]) near(speed, 0, 1e-12);
  }
  near(p.pressurePa[0], 0, 1e-12);
  near(p.pressurePa[1], (rho * predictor) / 0.1, 1e-12);
  near(p.diagnostics.balance.buoyancyWorkJ, work, 1e-12);
  near(p.diagnostics.balance.projectionEnergyChangeJ, -work, 1e-12);
  assert.ok(Math.abs(p.diagnostics.balance.mechanicalErrorJ) <= 1e-10 * work);
  for (const value of p.temperatureK) near(value, 305, 1e-10);
  near(balanceByOpening[0].netOutwardM3, 0, 1e-12);
  checkBalance(p);
});

test("plural candidate rejects projected cap and numerical errors without modifying inputs", () => {
  const { grid } = pair();
  const mac = createFixedMultiApertureMacOperators(grid);
  const velocity = mac.zeroFaceField();
  const field = new Float64Array([305, 305]);
  const stepper = createFixedMultiApertureConvectionStepper(grid, insulated);
  const rejected = stepper.attempt(field, velocity, 4);
  assert.equal(rejected.accepted, false);
  near(rejected.capS, 0.5);
  assert.ok(!Object.hasOwn(rejected, "state"));
  assert.equal(rejected.projection.finalVolumeFlowByOpening.length, 2);
  const state = accepted(stepper.attempt(field, velocity, rejected.capS));
  checkBalance(state);
  state.temperatureK.fill(0);
  state.velocity.x.fill(0);
  state.pressurePa.fill(0);
  checkBalance(accepted(stepper.attempt(field, velocity, rejected.capS)));
  assert.throws(() => stepper.attempt(field, velocity, 0.1, { maxFaceVisits: 1 }));
  assert.throws(() => stepper.attempt(new Float64Array([311, 300]), velocity, 0.1), /Boussinesq/);
  const heating = createFixedMultiApertureConvectionStepper(grid, insulated, walls(rhoCv * 200));
  assert.throws(() => heating.attempt(field, velocity, 0.1), /Boussinesq/);
  assert.deepEqual(field, new Float64Array([305, 305]));
  assert.deepEqual(velocity, mac.zeroFaceField());
});
