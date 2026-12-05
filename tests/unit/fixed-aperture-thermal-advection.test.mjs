import test from "node:test";
import assert from "node:assert/strict";
import { scenarioBuildingKey } from "../../dist/packages/domain/src/index.js";
import { createFixedApertureMacGrid } from "../../dist/packages/mesh/src/index.js";
import {
  createFixedApertureMacOperators,
  createFixedApertureThermalAdvection,
  DRY_AIR_CV_J_KG_K,
  DRY_AIR_DENSITY_KG_M3,
} from "../../dist/packages/physics/src/index.js";

const capacity = DRY_AIR_CV_J_KG_K * DRY_AIR_DENSITY_KG_M3;
const axes = ["x", "y", "z"];

function near(actual, expected, tolerance = 1e-9) {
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

function exchange(grid, signedFlow, lowZ = 0) {
  const axis = grid.aperture.axis;
  const sign = grid.aperture.outwardSign;
  const normal = axis === "x" ? 0 : 1;
  const low = [0, 0, lowZ];
  low[normal] = sign === -1 ? 0 : grid.shape[normal];
  const high = [...low];
  high[2]++;
  const z = [0, 0, lowZ + 1];
  z[normal] = sign === -1 ? 0 : grid.shape[normal] - 1;
  const velocity = createFixedApertureMacOperators(grid).zeroFaceField();
  velocity[axis][grid.faceIndex(axis, ...low)] = (-sign * signedFlow) / grid.faceAreasM2[axis];
  velocity[axis][grid.faceIndex(axis, ...high)] = (sign * signedFlow) / grid.faceAreasM2[axis];
  velocity.z[grid.faceIndex("z", ...z)] = signedFlow / grid.faceAreasM2.z;
  return { velocity, low, high, z };
}

function checkEnergy(grid, before, result) {
  const cellCapacity = capacity * grid.cellVolumeM3;
  const sum = (field) => field.reduce((total, value) => total + value, 0);
  const d = result.diagnostics;
  near(d.initialEnergyJ, cellCapacity * sum(before), 1e-8);
  near(d.internalEnergyJ, cellCapacity * sum(result.temperatureK), 1e-8);
  near(d.boundaryThermalEnergyJ, d.dtS * d.boundaryThermalPowerW);
  near(d.internalEnergyJ - d.initialEnergyJ, d.boundaryThermalEnergyJ, 1e-8);
  assert.ok(Math.abs(d.relativeEnergyError) <= 1e-12);
}

test("balanced cool inflow uses reservoir and hot outflow uses interior on every wall", () => {
  for (const axis of ["x", "y"]) {
    for (const sign of [-1, 1]) {
      const grid = fixture(axis, sign);
      const { velocity, low, high, z } = exchange(grid, 0.5);
      const op = createFixedApertureThermalAdvection(grid, velocity, 280);
      const initial = new Float64Array([300, 320]);
      const result = op.step(initial, 1);
      const d = result.diagnostics;
      assert.deepEqual([...result.temperatureK], [290, 310]);
      assert.deepEqual([...initial], [300, 320]);
      assert.equal(op.maxCflStepS, 2);
      assert.equal(op.maxAllowedStepS, 2);
      assert.equal(d.maxCourant, 0.5);
      assert.equal(d.maxDivergencePerS, 0);
      assert.deepEqual(d.volumeFlow, { inflowM3S: 0.5, outflowM3S: 0.5, netOutwardM3S: 0 });
      near(d.inflowKgS, 0.6);
      near(d.outflowKgS, 0.6);
      assert.equal(d.netOutwardKgS, 0);
      near(d.grossInflowThermalPowerW, 140 * capacity);
      near(d.grossOutflowThermalPowerW, 160 * capacity);
      near(d.boundaryThermalPowerW, -20 * capacity);
      near(d.boundarySensiblePowerW, -20 * capacity);
      const flux = op.energyFluxWm2(initial);
      near(flux[axis][grid.faceIndex(axis, ...low)], -sign * 140 * capacity);
      near(flux[axis][grid.faceIndex(axis, ...high)], sign * 160 * capacity);
      near(flux.z[grid.faceIndex("z", ...z)], 150 * capacity);
      for (const a of axes) {
        for (let i = 0; i < flux[a].length; i++) {
          if (grid.faceInfo(a, i).boundary === "solid") assert.equal(flux[a][i], 0);
        }
      }
      checkEnergy(grid, initial, result);
      assert.deepEqual([...op.step(initial, 2).temperatureK], [280, 300]);
      assert.throws(() => op.step(initial, 2.01), /unstable/);
    }
  }
});

test("reversed flow with a hot reservoir warms the room without exceeding the donor range", () => {
  const grid = fixture("x", -1);
  const { velocity } = exchange(grid, -0.5);
  const op = createFixedApertureThermalAdvection(grid, velocity, 360);
  const initial = new Float64Array([300, 320]);
  const result = op.step(initial, 1);
  assert.deepEqual([...result.temperatureK], [310, 340]);
  near(result.diagnostics.boundaryThermalPowerW, 30 * capacity);
  near(result.diagnostics.boundarySensiblePowerW, 30 * capacity);
  checkEnergy(grid, initial, result);
});

test("equal-temperature exchange and rest preserve the uniform field and zero net heat", () => {
  const grid = fixture("y", 1);
  const { velocity } = exchange(grid, 0.5);
  const initial = new Float64Array([300, 300]);
  const op = createFixedApertureThermalAdvection(grid, velocity, 300);
  const result = op.step(initial, 2);
  assert.deepEqual(result.temperatureK, initial);
  assert.notEqual(result.temperatureK, initial);
  assert.equal(result.diagnostics.boundaryThermalPowerW, 0);
  assert.equal(result.diagnostics.boundarySensiblePowerW, 0);
  assert.ok(result.diagnostics.grossInflowThermalPowerW > 0);
  const rest = createFixedApertureThermalAdvection(
    grid,
    createFixedApertureMacOperators(grid).zeroFaceField(),
    250,
  );
  assert.equal(rest.maxAllowedStepS, Infinity);
  assert.deepEqual(rest.step(initial, 100).temperatureK, initial);
  assert.equal(rest.step(initial, 100).diagnostics.boundaryThermalPowerW, 0);
  assert.equal(rest.step(initial, 100).diagnostics.energyErrorJ, 0);
  const zero = op.step(initial, 0);
  assert.deepEqual(zero.temperatureK, initial);
  assert.equal(zero.diagnostics.boundaryThermalEnergyJ, 0);
});

test("anisotropic partial aperture transports heat on full face areas and owns carrier data", () => {
  for (const axis of ["x", "y"]) {
    for (const sign of [-1, 1]) {
      const grid = fixture(axis, sign, [2, 1.2, 1.5], 0.6, true);
      assert.deepEqual(grid.shape, [4, 2, 3]);
      const flow = 0.03;
      const { velocity, low, high } = exchange(grid, flow, 1);
      const normal = axis === "x" ? 0 : 1;
      const insideLow = [...low];
      insideLow[normal] = sign === -1 ? 0 : grid.shape[normal] - 1;
      const insideHigh = [...insideLow];
      insideHigh[2]++;
      const a = grid.cellIndex(...insideLow);
      const b = grid.cellIndex(...insideHigh);
      const initial = new Float64Array(grid.cellCount).fill(310);
      initial[a] = 300;
      initial[b] = 320;
      const op = createFixedApertureThermalAdvection(grid, velocity, 280);
      for (const component of axes) velocity[component].fill(0);
      const fraction = (0.5 * flow) / grid.cellVolumeM3;
      const result = op.step(initial, 0.5);
      const expected = initial.slice();
      expected[a] = 300 * (1 - fraction) + 280 * fraction;
      expected[b] = 320 * (1 - fraction) + 300 * fraction;
      for (let i = 0; i < expected.length; i++) near(result.temperatureK[i], expected[i]);
      near(result.diagnostics.volumeFlow.inflowM3S, flow);
      near(result.diagnostics.volumeFlow.outflowM3S, flow);
      near(result.diagnostics.boundaryThermalPowerW, capacity * flow * (280 - 320));
      const flux = op.energyFluxWm2(initial);
      near(
        flux[axis][grid.faceIndex(axis, ...low)] * grid.faceAreasM2[axis],
        -sign * capacity * flow * 280,
      );
      near(
        flux[axis][grid.faceIndex(axis, ...high)] * grid.faceAreasM2[axis],
        sign * capacity * flow * 320,
      );
      checkEnergy(grid, initial, result);
    }
  }
});

test("two-cell cascade converges to the independent transient solution at first order", (t) => {
  const grid = fixture("x", 1);
  const { velocity } = exchange(grid, 0.5);
  const op = createFixedApertureThermalAdvection(grid, velocity, 280);
  const decay = Math.exp(-0.5);
  const expected = [280 + 20 * decay, 280 + (40 + 10) * decay];
  const errors = [];
  for (const n of [8, 16, 32, 64]) {
    const initial = new Float64Array([300, 320]);
    let field = initial;
    let exchangeEnergy = 0;
    for (let i = 0; i < n; i++) {
      const result = op.step(field, 1 / n);
      field = result.temperatureK;
      exchangeEnergy += result.diagnostics.boundaryThermalEnergyJ;
    }
    const error = Math.hypot(field[0] - expected[0], field[1] - expected[1]) / Math.sqrt(2);
    errors.push(error);
    near(capacity * (field[0] + field[1] - 620), exchangeEnergy, 1e-8);
  }
  const ratios = errors.slice(1).map((error, i) => errors[i] / error);
  for (const ratio of ratios) assert.ok(ratio >= 1.8 && ratio <= 2.2);
  t.diagnostic(JSON.stringify({ errors, ratios }));
});

test("near-solenoidal net inflow is reported rather than cancelled or hidden in sensible heat", () => {
  const grid = fixture("x", 1, [1, 1, 1]);
  const field = createFixedApertureMacOperators(grid).zeroFaceField();
  field.x[1] = -5e-11;
  const op = createFixedApertureThermalAdvection(grid, field, 280);
  const initial = new Float64Array([300]);
  const result = op.step(initial, 1);
  const d = result.diagnostics;
  assert.equal(op.maxCflStepS, Infinity);
  near(op.maxAllowedStepS, 2, 1e-12);
  near(d.volumeFlow.netOutwardM3S, -5e-11, 1e-20);
  near(d.netOutwardKgS, -6e-11, 1e-20);
  assert.equal(d.boundarySensiblePowerW, 0);
  near(d.boundaryThermalPowerW, capacity * 280 * 5e-11, 1e-16);
  near(result.temperatureK[0], 300 + 280 * 5e-11, 1e-12);
  checkEnergy(grid, initial, result);
  assert.throws(() => op.step(initial, 2.01), /unstable/);
});

test("open donor transport rejects invalid state, unstable steps and non-solenoidal carriers", () => {
  const grid = fixture("x", 1);
  const { velocity } = exchange(grid, 0.5);
  for (const invalid of [0, -1, Infinity, NaN]) {
    assert.throws(() => createFixedApertureThermalAdvection(grid, velocity, invalid));
  }
  const op = createFixedApertureThermalAdvection(grid, velocity, 280);
  const initial = new Float64Array([300, 320]);
  for (const dt of [-1, NaN, Infinity, 3]) assert.throws(() => op.step(initial, dt));
  for (const field of [
    new Float32Array([300, 320]),
    new Float64Array([300]),
    new Float64Array([300, 0]),
    new Float64Array([300, NaN]),
    new Float64Array([300, Number.MAX_VALUE]),
  ]) {
    assert.throws(() => op.step(field, 1));
    assert.throws(() => op.energyFluxWm2(field));
    assert.throws(() => op.boundaryThermalPowers(field));
  }
  assert.ok(Object.isFrozen(op));
  assert.ok(Object.isFrozen(op.volumeFlow));
  const result = op.step(initial, 1);
  assert.ok(Object.isFrozen(result.diagnostics));
  result.temperatureK[0] = 100;
  assert.deepEqual([...op.step(initial, 1).temperatureK], [290, 310]);
  assert.deepEqual([...initial], [300, 320]);
  velocity.x[0] = 1;
  assert.throws(() => createFixedApertureThermalAdvection(grid, velocity, 280), /solid boundary/);
  velocity.x[0] = 0;
  velocity.z[1] = 0;
  assert.throws(() => createFixedApertureThermalAdvection(grid, velocity, 280), /near-solenoidal/);
});

test("smooth prescribed exchange gives first-order spatial scalar flux convergence", (t) => {
  const errors = [];
  const grossFlow = 0.01 / 4;
  for (const n of [8, 16, 32, 64]) {
    const h = 1 / n;
    const grid = fixture("x", 1, [1, 0.01, 1], h);
    assert.deepEqual(grid.shape, [n, 1, n]);
    const mac = createFixedApertureMacOperators(grid);
    const velocity = mac.zeroFaceField();
    // Exact face averages of the smooth divergence-free streamfunction x*z*(1-z).
    for (let k = 0; k < n; k++) {
      const z = (k + 0.5) * h;
      for (let i = 0; i <= n; i++) {
        velocity.x[grid.faceIndex("x", i, 0, k)] = i * h * (1 - 2 * z);
      }
    }
    for (let k = 0; k <= n; k++) {
      const z = k * h;
      for (let i = 0; i < n; i++) {
        velocity.z[grid.faceIndex("z", i, 0, k)] = -z * (1 - z);
      }
    }
    const initial = new Float64Array(grid.cellCount);
    for (let k = 0; k < n; k++) {
      for (let i = 0; i < n; i++) {
        const x = (i + 0.5) * h;
        initial[grid.cellIndex(i, 0, k)] = 280 + 40 * ((1 - x) ** 2 + h ** 2 / 12);
      }
    }
    const op = createFixedApertureThermalAdvection(grid, velocity, 280);
    near(op.maxDivergencePerS, 0, 1e-12);
    near(op.volumeFlow.inflowM3S, grossFlow, 1e-14);
    near(op.volumeFlow.outflowM3S, grossFlow, 1e-14);
    near(op.volumeFlow.netOutwardM3S, 0, 1e-14);
    // Compare the implemented flux divergence directly, not a time-discretization error.
    const flux = op.energyFluxWm2(initial);
    const dt = h / 4;
    const result = op.step(initial, dt);
    let sum = 0;
    for (let k = 0; k < n; k++) {
      const z = (k + 0.5) * h;
      for (let i = 0; i < n; i++) {
        const x = (i + 0.5) * h;
        const cell = grid.cellIndex(i, 0, k);
        const left = flux.x[grid.faceIndex("x", i, 0, k)];
        const right = flux.x[grid.faceIndex("x", i + 1, 0, k)];
        const bottom = flux.z[grid.faceIndex("z", i, 0, k)];
        const top = flux.z[grid.faceIndex("z", i, 0, k + 1)];
        const derivative = -(right - left + top - bottom) / (capacity * h);
        const exact = 80 * (x - x ** 2 - h ** 2 / 12) * (1 - 2 * z);
        sum += (derivative - exact) ** 2;
        near((result.temperatureK[cell] - initial[cell]) / dt, derivative, 1e-9);
      }
    }
    errors.push(Math.sqrt(sum / grid.cellCount));
    checkEnergy(grid, initial, result);
  }
  const ratios = errors.slice(1).map((error, i) => errors[i] / error);
  for (const ratio of ratios) assert.ok(ratio >= 1.8 && ratio <= 2.2);
  t.diagnostic(JSON.stringify({ kind: "open-scalar-spatial", errors, ratios }));
});
