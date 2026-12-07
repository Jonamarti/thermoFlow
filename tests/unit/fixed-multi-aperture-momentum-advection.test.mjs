import test from "node:test";
import assert from "node:assert/strict";
import { scenarioBuildingKey } from "../../dist/packages/domain/src/index.js";
import {
  createFixedApertureMacGrid,
  createFixedMultiApertureMacGrid,
} from "../../dist/packages/mesh/src/index.js";
import {
  createFixedMultiApertureMacOperators,
  createFixedApertureMomentumAdvection,
  createFixedMultiApertureMomentumAdvection,
} from "../../dist/packages/physics/src/index.js";

const axes = ["x", "y", "z"];
const rho = 1.2;

function near(actual, expected, tolerance = 1e-9) {
  assert.ok(Math.abs(actual - expected) <= tolerance, actual + " != " + expected);
}

function fixture(lengths, h, plans, active = plans.map((p) => p[0])) {
  const [widthM, depthM, heightM] = lengths;
  const building = {
    schemaVersion: 1,
    id: "multi-momentum",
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

function opposite(n, active = ["left", "right"]) {
  const { building, scenario } = fixture(
    [n, 1, 1],
    1,
    [
      ["right", "x:" + n * 1000 + ":0:1000", 0, 1, 0, 1],
      ["left", "x:0:0:1000", 0, 1, 0, 1],
    ],
    active,
  );
  return { building, scenario, g: createFixedMultiApertureMacGrid(building, scenario) };
}

function checkExchange(report, id, vector, power, mixing) {
  assert.equal(report.openingId, id);
  for (const [i, expected] of vector.entries()) near(report.apertureExchangeKgMps[i], expected);
  near(report.apertureKineticPowerW, power);
  near(report.apertureInflowMixingDissipationW, mixing);
  assert.ok(Object.isFrozen(report));
  assert.ok(Object.isFrozen(report.apertureExchangeKgMps));
}

function checkBalance(d) {
  assert.ok(Object.isFrozen(d.exchangeByOpening));
  for (let i = 0; i < 3; i++) {
    const exchange = d.exchangeByOpening.reduce((s, r) => s + r.apertureExchangeKgMps[i], 0);
    near(exchange, d.apertureExchangeKgMps[i]);
    near(
      d.finalMomentumKgMps[i] - d.initialMomentumKgMps[i],
      exchange + d.constraintExchangeKgMps[i],
    );
    near(d.momentumErrorKgMps[i], 0);
  }
  near(
    d.exchangeByOpening.reduce((s, r) => s + r.apertureKineticPowerW, 0),
    d.apertureKineticPowerW,
  );
  near(
    d.exchangeByOpening.reduce((s, r) => s + r.apertureInflowMixingDissipationW, 0),
    d.apertureInflowMixingDissipationW,
  );
  near(d.kineticRateIdentityErrorW, 0);
  near(d.energyIdentityErrorJ, 0);
  near(
    d.finalKineticEnergyJ - d.initialKineticEnergyJ,
    d.dtS * d.semidiscreteKineticEnergyRateW + d.eulerCorrectionEnergyJ,
  );
}

test("opposite half-volume nodes have analytic momentum and energy exchange on reversal", () => {
  const { g } = opposite(1);
  const mac = createFixedMultiApertureMacOperators(g);
  for (const sign of [-1, 1]) {
    const carrier = mac.zeroFaceField();
    carrier.x.fill(0.5 * sign);
    const field = mac.zeroFaceField();
    field.x.set([2, 4]);
    const op = createFixedMultiApertureMomentumAdvection(g, carrier, rho);
    const result = op.step(field, 0.5);
    const d = result.diagnostics;
    assert.deepEqual([...result.velocity.x], sign === 1 ? [2, 3] : [3, 4]);
    assert.deepEqual([...field.x], [2, 4]);
    assert.equal(op.maxCflStepS, 1);
    assert.equal(d.maxCourant, 0.5);
    near(d.initialKineticEnergyJ, 6);
    near(d.finalKineticEnergyJ, sign === 1 ? 3.9 : 7.5);
    near(d.interiorMixingDissipationW, 1.2);
    near(d.constraintMixingDissipationW, 0);
    near(d.apertureInflowMixingDissipationW, 0);
    near(d.apertureKineticPowerW, -3.6 * sign);
    near(d.eulerCorrectionEnergyJ, 0.3);
    checkExchange(d.exchangeByOpening[0], "left", [0.6 * sign, 0, 0], 1.2 * sign, 0);
    checkExchange(d.exchangeByOpening[1], "right", [-1.2 * sign, 0, 0], -4.8 * sign, 0);
    checkBalance(d);
    assert.throws(() => op.step(field, 1.01), /unstable/);
    carrier.x.fill(0);
    assert.deepEqual(op.step(field, 0.5), result);
  }
});

test("opposite half-volume nodes converge to the independent frozen-carrier ODE", (t) => {
  const { g } = opposite(1);
  const mac = createFixedMultiApertureMacOperators(g);
  const carrier = mac.zeroFaceField();
  carrier.x.fill(0.5);
  const op = createFixedMultiApertureMomentumAdvection(g, carrier, rho);
  const errors = [];
  for (const n of [8, 16, 32, 64]) {
    let field = mac.zeroFaceField();
    field.x.set([2, 4]);
    for (let k = 0; k < n; k++) {
      const result = op.step(field, 1 / n);
      checkBalance(result.diagnostics);
      field = result.velocity;
    }
    near(field.x[0], 2);
    errors.push(Math.abs(field.x[1] - (2 + 2 * Math.exp(-1))));
  }
  const ratios = errors.slice(1).map((error, i) => errors[i] / error);
  for (const ratio of ratios) assert.ok(ratio >= 1.8 && ratio <= 2.2);
  t.diagnostic(JSON.stringify({ errors, ratios }));
});

test("anisotropic four-wall corner transports normal and tangential momentum separately", () => {
  const { building, scenario } = fixture([2, 1, 1], 3, [
    ["x-low", "x:0:0:1000", 0, 1, 0, 1],
    ["x-high", "x:2000:0:1000", 0, 1, 0, 1],
    ["y-low", "y:0:0:2000", 0, 2, 0, 1],
    ["y-high", "y:1000:0:2000", 0, 2, 0, 1],
  ]);
  const g = createFixedMultiApertureMacGrid(building, scenario);
  const mac = createFixedMultiApertureMacOperators(g);
  const carrier = mac.zeroFaceField();
  carrier.x.set([1, 0.5]);
  carrier.y.set([0.25, 0.5]);
  const field = mac.zeroFaceField();
  field.x.set([2, 4]);
  field.y.set([3, -1]);
  const op = createFixedMultiApertureMomentumAdvection(g, carrier, rho);
  const result = op.step(field, 0.5);
  const d = result.diagnostics;
  assert.deepEqual([...result.velocity.x], [1.75, 2.75]);
  assert.deepEqual([...result.velocity.y], [2.25, 0.75]);
  assert.ok(result.velocity.z.every((v) => v === 0));
  near(d.maxCourant, 0.625);
  near(d.maxDualDivergencePerS, 0);
  near(d.initialKineticEnergyJ, 18);
  near(d.finalKineticEnergyJ, 9.75);
  near(d.apertureKineticPowerW, -7.8);
  near(d.interiorMixingDissipationW, 9);
  near(d.apertureInflowMixingDissipationW, 6);
  near(d.constraintMixingDissipationW, 0);
  near(d.eulerCorrectionEnergyJ, 3.15);
  checkExchange(d.exchangeByOpening[0], "x-high", [-1.2, -0.3, 0], -6.3, 0);
  checkExchange(d.exchangeByOpening[1], "x-low", [1.2, 0, 0], 2.4, 3);
  checkExchange(d.exchangeByOpening[2], "y-high", [-1.8, 0.6, 0], -6.6, 0);
  checkExchange(d.exchangeByOpening[3], "y-low", [0, 0.9, 0], 2.7, 3);
  checkBalance(d);
});

test("touching windows do not cancel opposite transverse subface momentum exchanges", () => {
  const { building, scenario } = fixture([1, 1, 2], 1, [
    ["upper", "x:1000:0:1000", 0, 1, 1, 1],
    ["left", "x:0:0:1000", 0, 1, 0, 2],
    ["lower", "x:1000:0:1000", 0, 1, 0, 1],
  ]);
  const g = createFixedMultiApertureMacGrid(building, scenario);
  const mac = createFixedMultiApertureMacOperators(g);
  const carrier = mac.zeroFaceField();
  carrier.x.set([1, 1, -0.5, -0.5]);
  const field = mac.zeroFaceField();
  field.z[g.faceIndex("z", 0, 0, 1)] = 3;
  const result = createFixedMultiApertureMomentumAdvection(g, carrier, rho).step(field, 0.5);
  const d = result.diagnostics;
  near(result.velocity.z[g.faceIndex("z", 0, 0, 1)], 1.875);
  checkExchange(d.exchangeByOpening[0], "left", [0, 0, -0.45], -1.35, 2.7);
  checkExchange(d.exchangeByOpening[1], "lower", [0, 0, -0.9], -2.7, 0);
  checkExchange(d.exchangeByOpening[2], "upper", [0, 0, 0], 0, 1.35);
  checkBalance(d);
});

test("one active window in plural momentum API exactly matches the singular path", () => {
  for (const id of ["left", "right"]) {
    const { building, scenario } = fixture(
      [1, 1, 2],
      1,
      [
        ["left", "x:0:0:1000", 0, 1, 0, 2],
        ["right", "x:1000:0:1000", 0, 1, 0, 2],
      ],
      [id],
    );
    const g = createFixedMultiApertureMacGrid(building, scenario);
    const single = createFixedApertureMacGrid(building, scenario);
    const mac = createFixedMultiApertureMacOperators(g);
    const carrier = mac.zeroFaceField();
    if (id === "left") carrier.x.set([0.5, 0, -0.5, 0]);
    else carrier.x.set([0, -0.5, 0, 0.5]);
    carrier.z[g.faceIndex("z", 0, 0, 1)] = 0.5;
    const field = mac.zeroFaceField();
    for (const axis of axes) {
      for (let i = 0; i < field[axis].length; i++) {
        if (g.faceInfo(axis, i).boundary !== "solid") field[axis][i] = Math.sin(i + 0.3);
      }
    }
    const op = createFixedMultiApertureMomentumAdvection(g, carrier, rho);
    const old = createFixedApertureMomentumAdvection(single, carrier, rho);
    const result = op.step(field, 0.5);
    const baseline = old.step(field, 0.5);
    const { exchangeByOpening, ...shared } = result.diagnostics;
    assert.deepEqual(shared, baseline.diagnostics);
    assert.deepEqual(result.velocity, baseline.velocity);
    assert.deepEqual(exchangeByOpening, [
      {
        openingId: id,
        apertureExchangeKgMps: shared.apertureExchangeKgMps,
        apertureKineticPowerW: shared.apertureKineticPowerW,
        apertureInflowMixingDissipationW: shared.apertureInflowMixingDissipationW,
      },
    ]);
    const zero = op.step(field, 0);
    assert.deepEqual(zero.velocity, field);
    assert.ok(zero.diagnostics.exchangeByOpening[0].apertureExchangeKgMps.every((v) => v === 0));
    checkBalance(zero.diagnostics);
    assert.throws(() => op.step(field, NaN));
    assert.throws(() => createFixedMultiApertureMomentumAdvection(g, carrier, 0));
    carrier.z[0] = 1;
    assert.throws(
      () => createFixedMultiApertureMomentumAdvection(g, carrier, rho),
      /solid boundary/,
    );
    carrier.z[0] = 0;
    carrier.z[g.faceIndex("z", 0, 0, 1)] = 0;
    assert.throws(
      () => createFixedMultiApertureMomentumAdvection(g, carrier, rho),
      /near-solenoidal/,
    );
  }
});
