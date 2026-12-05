import test from "node:test";
import assert from "node:assert/strict";
import { scenarioBuildingKey } from "../../dist/packages/domain/src/index.js";
import { createFixedApertureMacGrid } from "../../dist/packages/mesh/src/index.js";
import {
  createFixedApertureMacOperators,
  createFixedApertureMomentumAdvection,
} from "../../dist/packages/physics/src/index.js";

const axes = ["x", "y", "z"];
const rho = 1.2;

function near(actual, expected, tolerance = 1e-10) {
  assert.ok(Math.abs(actual - expected) <= tolerance, actual + " != " + expected);
}

function fixture(axis, sign, lengths = [1, 1, 2], h = 1, partial = false) {
  const [widthM, depthM, heightM] = lengths;
  const normal = axis === "x" ? 0 : 1;
  const tangent = 1 - normal;
  const mm = (value) => Math.round(value * 1000);
  const wallId = [axis, sign === -1 ? 0 : mm(lengths[normal]), 0, mm(lengths[tangent])].join(":");
  const building = {
    schemaVersion: 1,
    id: "open-thermal",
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
    exteriorTemperatureK: 280,
    openingStates: [
      { openingId: "window", mode: "casement", angleRad: Math.PI / 2, shutter: null },
    ],
    mesh: { cellSizeM: h },
    time: { durationS: 1, maxStepS: 0.01 },
  };
  return createFixedApertureMacGrid(building, scenario);
}

function exchange(grid, signedFlow) {
  const axis = grid.aperture.axis;
  const sign = grid.aperture.outwardSign;
  const normal = axis === "x" ? 0 : 1;
  const low = [0, 0, 0];
  low[normal] = sign === -1 ? 0 : grid.shape[normal];
  const high = [...low];
  high[2]++;
  const velocity = createFixedApertureMacOperators(grid).zeroFaceField();
  velocity[axis][grid.faceIndex(axis, ...low)] = (-sign * signedFlow) / grid.faceAreasM2[axis];
  velocity[axis][grid.faceIndex(axis, ...high)] = (sign * signedFlow) / grid.faceAreasM2[axis];
  velocity.z[grid.faceIndex("z", 0, 0, 1)] = signedFlow / grid.faceAreasM2.z;
  return { velocity, low, high };
}

function transported(grid, low, high, signedFlow, a, b, c) {
  const axis = grid.aperture.axis;
  const field = createFixedApertureMacOperators(grid).zeroFaceField();
  const inlet = grid.faceIndex(axis, ...(signedFlow > 0 ? low : high));
  const outlet = grid.faceIndex(axis, ...(signedFlow > 0 ? high : low));
  field[axis][inlet] = a;
  field[axis][outlet] = b;
  const vertical = grid.faceIndex("z", 0, 0, 1);
  field.z[vertical] = c;
  return { field, inlet, outlet, vertical };
}

test("two-cell open momentum update has independent signed momentum and kinetic ledgers", () => {
  for (const axis of ["x", "y"]) {
    for (const sign of [-1, 1]) {
      for (const signedFlow of [-0.5, 0.5]) {
        const grid = fixture(axis, sign);
        const { velocity, low, high } = exchange(grid, signedFlow);
        const op = createFixedApertureMomentumAdvection(grid, velocity, rho);
        const a = 2 * sign;
        const b = -sign;
        const c = 3;
        const f = Math.abs(signedFlow);
        const { field, inlet, outlet, vertical } = transported(
          grid,
          low,
          high,
          signedFlow,
          a,
          b,
          c,
        );
        const initial = Object.fromEntries(axes.map((name) => [name, field[name].slice()]));
        const result = op.step(field, 1);
        const d = result.diagnostics;
        const normal = axes.indexOf(axis);
        const expectedOutlet = b + f * (a - 2 * b);
        const expectedVertical = c * (1 - f);
        near(result.velocity[axis][inlet], a);
        near(result.velocity[axis][outlet], expectedOutlet);
        near(result.velocity.z[vertical], expectedVertical);
        near(op.maxCflStepS, 1);
        near(d.maxCourant, 1);
        near(d.maxPrimalDivergencePerS, 0);
        near(d.maxDualDivergencePerS, 0);
        near(d.apertureExchangeKgMps[normal], rho * f * (a - b));
        near(d.constraintExchangeKgMps[normal], (-rho * f * a) / 2);
        near(d.apertureExchangeKgMps[2], (-rho * f * c) / 2);
        near(d.constraintExchangeKgMps[2], (-rho * f * c) / 2);
        near(d.initialMomentumKgMps[normal], (rho * (a + b)) / 2);
        near(d.finalMomentumKgMps[normal], (rho * (a + expectedOutlet)) / 2);
        near(d.initialMomentumKgMps[2], rho * c);
        near(d.finalMomentumKgMps[2], rho * expectedVertical);
        for (const error of d.momentumErrorKgMps) near(error, 0);
        near(d.initialKineticEnergyJ, (rho * (0.5 * (a * a + b * b) + c * c)) / 2);
        near(
          d.finalKineticEnergyJ,
          (rho * (0.5 * (a * a + expectedOutlet ** 2) + expectedVertical ** 2)) / 2,
        );
        near(d.apertureKineticPowerW, (rho * f * (a * a - b * b)) / 2 - (rho * f * c * c) / 4);
        near(d.interiorMixingDissipationW, (rho * f * (a - b) ** 2) / 4);
        near(d.constraintMixingDissipationW, (rho * f * (a * a + b * b + 2 * c * c)) / 4);
        near(d.apertureInflowMixingDissipationW, (rho * f * c * c) / 4);
        near(d.volumeDefectPowerW, 0);
        const rate = rho * f * ((b * (a - 2 * b)) / 2 - c * c);
        near(d.semidiscreteKineticEnergyRateW, rate);
        near(d.directKineticEnergyRateW, rate);
        near(
          d.eulerCorrectionEnergyJ,
          (rho * (0.5 * (expectedOutlet - b) ** 2 + (f * c) ** 2)) / 2,
        );
        near(d.energyIdentityErrorJ, 0);
        near(d.kineticRateIdentityErrorW, 0);
        assert.deepEqual(field, initial);
        assert.throws(() => op.step(field, 1.01), /unstable/);
      }
    }
  }
});

test("normal inflow trace may increase open kinetic energy without violating the ledger", () => {
  const grid = fixture("x", 1);
  const { velocity, low, high } = exchange(grid, 0.5);
  const op = createFixedApertureMomentumAdvection(grid, velocity, rho);
  const { field, inlet, outlet } = transported(grid, low, high, 0.5, 2, 0, 0);
  const result = op.step(field, 1);
  near(result.velocity.x[inlet], 2);
  near(result.velocity.x[outlet], 1);
  near(result.diagnostics.finalKineticEnergyJ - result.diagnostics.initialKineticEnergyJ, rho / 4);
  near(result.diagnostics.semidiscreteKineticEnergyRateW, 0);
  near(result.diagnostics.eulerCorrectionEnergyJ, rho / 4);
  near(result.diagnostics.energyIdentityErrorJ, 0);
});

test("two-cell frozen-carrier momentum evolution converges to the exact ODE at first order", (t) => {
  const grid = fixture("x", 1);
  const { velocity, low, high } = exchange(grid, 0.5);
  const op = createFixedApertureMomentumAdvection(grid, velocity, rho);
  const a = 2;
  const b = -1;
  const c = 3;
  const expectedB = a / 2 + (b - a / 2) * Math.exp(-1);
  const expectedC = c * Math.exp(-0.5);
  const errors = [];
  for (const n of [8, 16, 32, 64]) {
    const { field, inlet, outlet, vertical } = transported(grid, low, high, 0.5, a, b, c);
    let current = field;
    let energyChange = 0;
    let initialEnergy = 0;
    let finalEnergy = 0;
    for (let i = 0; i < n; i++) {
      const result = op.step(current, 1 / n);
      const d = result.diagnostics;
      if (i === 0) initialEnergy = d.initialKineticEnergyJ;
      finalEnergy = d.finalKineticEnergyJ;
      energyChange += d.semidiscreteKineticEnergyRateW / n + d.eulerCorrectionEnergyJ;
      current = result.velocity;
    }
    near(current.x[inlet], a);
    errors.push(Math.hypot(current.x[outlet] - expectedB, current.z[vertical] - expectedC));
    near(finalEnergy - initialEnergy, energyChange);
  }
  const ratios = errors.slice(1).map((error, i) => errors[i] / error);
  for (const ratio of ratios) assert.ok(ratio >= 1.8 && ratio <= 2.2);
  t.diagnostic(JSON.stringify({ kind: "open-momentum-temporal", errors, ratios }));
});

test("smooth prescribed carrier gives first-order spatial transport of a tangential component", (t) => {
  const errors = [];
  for (const n of [8, 16, 32, 64]) {
    const h = 1 / n;
    const grid = fixture("x", 1, [1, 0.01, 1], h);
    const mac = createFixedApertureMacOperators(grid);
    const velocity = mac.zeroFaceField();
    const field = mac.zeroFaceField();
    for (let k = 0; k < n; k++) {
      const z = (k + 0.5) * h;
      for (let i = 0; i <= n; i++) {
        velocity.x[grid.faceIndex("x", i, 0, k)] = i * h * (1 - 2 * z);
      }
    }
    for (let k = 0; k <= n; k++) {
      const z = k * h;
      for (let i = 0; i < n; i++) {
        const index = grid.faceIndex("z", i, 0, k);
        velocity.z[index] = -z * (1 - z);
        if (k === 0 || k === n) continue;
        const x = (i + 0.5) * h;
        field.z[index] = ((1 - x) ** 2 + h ** 2 / 12) * (z * (1 - z) - h ** 2 / 12);
      }
    }
    const op = createFixedApertureMomentumAdvection(grid, velocity, rho);
    const dt = h / 8;
    const result = op.step(field, dt);
    let sum = 0;
    for (let k = 1; k < n; k++) {
      const z = k * h;
      for (let i = 0; i < n; i++) {
        const x = (i + 0.5) * h;
        const index = grid.faceIndex("z", i, 0, k);
        const exact =
          (1 - x * x - h ** 2 / 12) * (z - 3 * z * z + 2 * z ** 3 + (z / 2 - 1 / 4) * h ** 2);
        const derivative = (result.velocity.z[index] - field.z[index]) / dt;
        sum += (derivative - exact) ** 2;
      }
    }
    errors.push(Math.sqrt(sum / (n * (n - 1))));
    near(result.diagnostics.energyIdentityErrorJ, 0);
    near(result.diagnostics.maxDualDivergencePerS, 0, 1e-12);
  }
  const ratios = errors.slice(1).map((error, i) => errors[i] / error);
  for (const ratio of ratios) assert.ok(ratio >= 1.8 && ratio <= 2.2);
  t.diagnostic(JSON.stringify({ kind: "open-momentum-spatial", errors, ratios }));
});

test("balanced partial aperture supports mixed sides, frozen ownership and component bounds", () => {
  for (const axis of ["x", "y"]) {
    for (const sign of [-1, 1]) {
      const grid = fixture(axis, sign, [2, 1.2, 1.5], 0.6, true);
      const mac = createFixedApertureMacOperators(grid);
      const carrier = mac.zeroFaceField();
      const direction = axis === "x" ? 0 : 1;
      const low = [0, 0, 1];
      low[direction] = sign < 0 ? 0 : grid.shape[direction];
      const high = [...low];
      high[2]++;
      const z = [0, 0, 2];
      z[direction] = sign < 0 ? 0 : grid.shape[direction] - 1;
      const f = 0.03;
      carrier[axis][grid.faceIndex(axis, ...low)] = (-sign * f) / grid.faceAreasM2[axis];
      carrier[axis][grid.faceIndex(axis, ...high)] = (sign * f) / grid.faceAreasM2[axis];
      carrier.z[grid.faceIndex("z", ...z)] = f / grid.faceAreasM2.z;
      const op = createFixedApertureMomentumAdvection(grid, carrier, rho);
      const field = mac.zeroFaceField();
      for (const component of axes) {
        for (let i = 0; i < field[component].length; i++) {
          if (grid.faceInfo(component, i).boundary !== "solid") {
            field[component][i] = Math.sin(i * 0.79 + axes.indexOf(component));
          }
        }
        carrier[component].fill(0);
      }
      const result = op.step(field, 0.5);
      const d = result.diagnostics;
      near(d.maxDualDivergencePerS, 0);
      near(d.maxDualDivergenceIdentityErrorPerS, 0);
      for (const error of d.momentumErrorKgMps) near(error, 0);
      near(d.energyIdentityErrorJ, 0);
      assert.ok(d.finalMaxAbsComponentMps <= d.initialMaxAbsComponentMps + 1e-14);
      assert.deepEqual(op.step(field, 0.5), result);
      assert.notEqual(result.velocity.x, field.x);
      for (const component of axes) {
        for (let i = 0; i < field[component].length; i++) {
          if (grid.faceInfo(component, i).boundary === "solid") {
            assert.equal(result.velocity[component][i], 0);
          }
        }
      }
    }
  }
});

test("rest, zero step and permitted tiny incoming volume defect are explicitly accounted", () => {
  const grid = fixture("x", 1, [1, 1, 1]);
  const mac = createFixedApertureMacOperators(grid);
  const carrier = mac.zeroFaceField();
  const field = mac.zeroFaceField();
  field.x[1] = 2;
  const rest = createFixedApertureMomentumAdvection(grid, carrier, rho);
  assert.equal(rest.maxAllowedStepS, Infinity);
  assert.deepEqual(rest.step(field, 100).velocity, field);
  carrier.x[1] = -5e-11;
  const op = createFixedApertureMomentumAdvection(grid, carrier, rho);
  near(op.maxAllowedStepS, 2);
  const zero = op.step(field, 0);
  assert.deepEqual(zero.velocity, field);
  const result = op.step(field, 1);
  near(result.velocity.x[1], 2 + 1e-10, 1e-13);
  near(result.diagnostics.maxVolumeDefect, 5e-11, 1e-20);
  near(result.diagnostics.volumeDefectPowerW, rho * 5e-11, 1e-20);
  near(result.diagnostics.energyIdentityErrorJ, 0);
  assert.throws(() => op.step(field, 2.01), /unstable/);
});

test("open momentum rejects invalid density, fields, carrier and steps without mutation", () => {
  const grid = fixture("x", 1);
  const { velocity, low, high } = exchange(grid, 0.5);
  for (const invalid of [0, -1, Infinity, NaN, Number.MIN_VALUE]) {
    assert.throws(() => createFixedApertureMomentumAdvection(grid, velocity, invalid));
  }
  const op = createFixedApertureMomentumAdvection(grid, velocity, rho);
  const { field } = transported(grid, low, high, 0.5, 2, 1, 3);
  for (const dt of [-1, NaN, Infinity, 1.1]) assert.throws(() => op.step(field, dt));
  assert.throws(() => op.step({ ...field, z: new Float32Array(field.z.length) }, 1));
  assert.ok(Object.isFrozen(op));
  const result = op.step(field, 1);
  assert.ok(Object.isFrozen(result.diagnostics));
  result.velocity.z[1] = 100;
  near(op.step(field, 1).velocity.z[1], 1.5);
  assert.equal(field.z[1], 3);
  field.x[0] = 1;
  assert.throws(() => op.step(field, 1), /solid boundary/);
  velocity.z[1] = 0;
  assert.throws(() => createFixedApertureMomentumAdvection(grid, velocity, rho), /near-solenoidal/);
});
