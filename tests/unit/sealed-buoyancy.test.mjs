import test from "node:test";
import assert from "node:assert/strict";
import { scenarioBuildingKey } from "../../dist/packages/domain/src/index.js";
import { createSealedMacGrid } from "../../dist/packages/mesh/src/index.js";
import {
  createSealedBuoyancy,
  createSealedMacOperators,
  MAX_BOUSSINESQ_DENSITY_ANOMALY,
  createSealedThermalAdvection,
  projectSealedVelocity,
} from "../../dist/packages/physics/src/index.js";

const axes = ["x", "y", "z"];
const options = Object.freeze({
  referenceTemperatureK: 300,
  densityKgM3: 1.2,
  thermalExpansionPerK: 0.01,
  gravityMps2: 10,
});

function box(widthM, depthM, heightM, cellSizeM) {
  const building = {
    schemaVersion: 1,
    id: "buoyancy-box",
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
    time: { durationS: 1, maxStepS: 1 },
  };
  return createSealedMacGrid(building, scenario);
}

function near(a, b, tolerance = 1e-10) {
  assert.ok(Math.abs(a - b) <= tolerance, a + " != " + b);
}

function fieldNear(a, b, tolerance = 1e-10) {
  for (const axis of axes) a[axis].forEach((value, i) => near(value, b[axis][i], tolerance));
}

function checkWalls(grid, field) {
  for (const axis of axes) {
    for (let i = 0; i < field[axis].length; i++) {
      if (grid.faceInfo(axis, i).boundary === "sealed") assert.equal(field[axis][i], 0);
    }
  }
}

test("warm and cold anomalies accelerate in opposite vertical directions", () => {
  const grid = box(1, 1, 2, 1);
  const mac = createSealedMacOperators(grid);
  const op = createSealedBuoyancy(grid, options);
  for (const [temperatures, expected] of [
    [[305, 305], 0.5],
    [[295, 295], -0.5],
    [[295, 305], 0],
    [[300, 300], 0],
  ]) {
    const field = new Float64Array(temperatures);
    const source = op.acceleration(field);
    assert.deepEqual(source.accelerationMps2.x, mac.zeroFaceField().x);
    assert.deepEqual(source.accelerationMps2.y, mac.zeroFaceField().y);
    near(source.accelerationMps2.z[1], expected);
    near(source.maxAbsAccelerationMps2, Math.abs(expected));
    checkWalls(grid, source.accelerationMps2);
    const step = op.step(mac.zeroFaceField(), field, 0.4);
    near(step.velocity.z[1], expected * 0.4);
    checkWalls(grid, step.velocity);
  }
  assert.equal(MAX_BOUSSINESQ_DENSITY_ANOMALY, 0.1);
});

test("discrete force work accounts for acceleration and deceleration", () => {
  const grid = box(1, 1, 2, 1);
  const mac = createSealedMacOperators(grid);
  const op = createSealedBuoyancy(grid, options);
  const velocity = mac.zeroFaceField();
  velocity.z[1] = -1;
  const temperatures = new Float64Array([305, 305]);
  const d = op.step(velocity, temperatures, 0.4).diagnostics;
  near(d.initialKineticEnergyJ, 0.6);
  near(d.finalKineticEnergyJ, 0.384);
  near(d.kineticEnergyChangeJ, -0.216);
  near(d.forceWorkJ, -0.216);
  near(d.workErrorJ, 0);
  assert.equal(velocity.z[1], -1);
  assert.deepEqual([...temperatures], [305, 305]);
});

test("zero step, disabled buoyancy and a one-cell enclosure preserve velocity", () => {
  const grid = box(1, 1, 2, 1);
  const mac = createSealedMacOperators(grid);
  const velocity = mac.zeroFaceField();
  velocity.z[1] = 0.5;
  const field = new Float64Array([305, 305]);
  const op = createSealedBuoyancy(grid, options);
  assert.deepEqual(op.step(velocity, field, 0).velocity, velocity);
  for (const disabled of [{ gravityMps2: 0 }, { thermalExpansionPerK: 0 }]) {
    const inactive = createSealedBuoyancy(grid, { ...options, ...disabled });
    const result = inactive.step(velocity, new Float64Array([100, 1000]), 100);
    assert.deepEqual(result.velocity, velocity);
    assert.equal(result.diagnostics.maxAbsDensityAnomaly, 0);
    assert.equal(result.diagnostics.forceWorkJ, 0);
  }
  const one = box(1, 1, 1, 2);
  const zero = createSealedMacOperators(one).zeroFaceField();
  const result = createSealedBuoyancy(one, options).step(zero, new Float64Array([305]), 100);
  assert.deepEqual(result.velocity, zero);
  assert.equal(result.diagnostics.forceWorkJ, 0);
});

test("constant and vertically stratified sources are exact discrete gradients", () => {
  const grid = box(2, 3, 4, 1);
  const mac = createSealedMacOperators(grid);
  const op = createSealedBuoyancy(grid, options);
  const [nx, ny, nz] = grid.shape;
  for (const stratified of [false, true]) {
    const temperature = Float64Array.from(
      { length: grid.cellCount },
      (_, i) => 304 - (stratified ? grid.cellCenterM(i)[2] : 0),
    );
    const source = op.acceleration(temperature).accelerationMps2;
    const q = new Float64Array(grid.cellCount);
    const levels = [0];
    for (let k = 1; k < nz; k++) {
      const tBelow = temperature[grid.cellIndex(0, 0, k - 1)];
      const tAbove = temperature[grid.cellIndex(0, 0, k)];
      const a = 0.1 * (0.5 * tBelow + 0.5 * tAbove - 300);
      levels.push(levels[k - 1] + grid.spacingM[2] * a);
    }
    for (let k = 0; k < nz; k++) {
      for (let j = 0; j < ny; j++) {
        for (let i = 0; i < nx; i++) q[grid.cellIndex(i, j, k)] = levels[k];
      }
    }
    fieldNear(source, mac.gradient(q));
  }
});

test("horizontal temperature contrast produces a non-gradient vertical source", () => {
  const grid = box(2, 1, 2, 1);
  const field = new Float64Array([295, 305, 295, 305]);
  const source = createSealedBuoyancy(grid, options).acceleration(field).accelerationMps2;
  const left = source.z[grid.faceIndex("z", 0, 0, 1)];
  const right = source.z[grid.faceIndex("z", 1, 0, 1)];
  near(left, -0.5);
  near(right, 0.5);
  const curlY = -(right - left) / grid.spacingM[0];
  near(curlY, -1);
  checkWalls(grid, source);
});

test("centered buoyancy face interpolation is second order in space", (t) => {
  const errors = [];
  for (const n of [8, 16, 32]) {
    const grid = box(0.01, 0.01, 1, 1 / n);
    const op = createSealedBuoyancy(grid, options);
    const temperature = Float64Array.from(
      { length: grid.cellCount },
      (_, i) => 300 + 5 * Math.sin(Math.PI * grid.cellCenterM(i)[2]),
    );
    const source = op.acceleration(temperature).accelerationMps2;
    let sum = 0;
    for (let k = 1; k < n; k++) {
      const exact = 0.5 * Math.sin((Math.PI * k) / n);
      sum += (source.z[k] - exact) ** 2;
    }
    errors.push(Math.sqrt(sum / (n - 1)));
  }
  const ratios = [errors[0] / errors[1], errors[1] / errors[2]];
  t.diagnostic(JSON.stringify({ kind: "buoyancy-spatial", n: [8, 16, 32], errors, ratios }));
  for (const ratio of ratios) assert.ok(ratio >= 3.5 && ratio <= 4.5);
});

test("frozen force is exact under time partition and does not retain source arrays", () => {
  const grid = box(2, 1, 2, 1);
  const mac = createSealedMacOperators(grid);
  const config = { ...options };
  const op = createSealedBuoyancy(grid, config);
  config.gravityMps2 = 0;
  const field = new Float64Array([295, 305, 295, 305]);
  const zero = mac.zeroFaceField();
  const once = op.step(zero, field, 1);
  let velocity = zero;
  for (let i = 0; i < 10; i++) velocity = op.step(velocity, field, 0.1).velocity;
  fieldNear(once.velocity, velocity);
  const source = op.acceleration(field);
  source.accelerationMps2.z.fill(99);
  once.velocity.z.fill(42);
  fieldNear(op.step(zero, field, 1).velocity, velocity);
  assert.ok(Object.isFrozen(op) && Object.isFrozen(op.options) && Object.isFrozen(source));
});

test("invalid inputs, out-of-domain anomalies, wall leaks and overflow fail safely", () => {
  const grid = box(1, 1, 2, 1);
  const zero = createSealedMacOperators(grid).zeroFaceField();
  for (const key of Object.keys(options)) {
    for (const value of [-1, NaN, Infinity]) {
      assert.throws(() => createSealedBuoyancy(grid, { ...options, [key]: value }));
    }
  }
  assert.throws(() => createSealedBuoyancy(grid, { ...options, densityKgM3: 0 }));
  assert.throws(() => createSealedBuoyancy(grid, { ...options, referenceTemperatureK: 0 }));
  const op = createSealedBuoyancy(grid, options);
  const field = new Float64Array([305, 305]);
  for (const dt of [-1, NaN, Infinity, Number.MAX_VALUE]) {
    assert.throws(() => op.step(zero, field, dt));
  }
  for (const invalid of [
    new Float32Array(field),
    new Float64Array([305]),
    new Float64Array([305, 0]),
    new Float64Array([305, NaN]),
    new Float64Array([305, 311]),
  ]) {
    assert.throws(() => op.acceleration(invalid));
  }
  zero.z[0] = 0.1;
  assert.throws(() => op.step(zero, field, 0), /sealed boundary/);
  assert.equal(zero.z[0], 0.1);
  assert.deepEqual([...field], [305, 305]);
});

test("buoyancy and pressure recover hydrostatic rest for horizontally uniform temperatures", (t) => {
  const grid = box(2, 3, 4, 1);
  const mac = createSealedMacOperators(grid);
  const op = createSealedBuoyancy(grid, options);
  const dt = 0.4;
  for (const [base, slope] of [
    [305, 0],
    [298, 1],
    [302, -1],
  ]) {
    const field = Float64Array.from(
      { length: grid.cellCount },
      (_, i) => base + slope * grid.cellCenterM(i)[2],
    );
    // For linear T(z), the exact antiderivative of rho*g*beta*(T-Tref)
    // at cell centers has the exact discrete face differences.
    const expected = Float64Array.from({ length: grid.cellCount }, (_, i) => {
      const z = grid.cellCenterM(i)[2];
      return 0.12 * ((base - 300) * z + (slope * z * z) / 2);
    });
    const mean = expected.reduce((sum, p) => sum + p, 0) / expected.length;
    const predictor = op.step(mac.zeroFaceField(), field, dt);
    assert.ok(predictor.diagnostics.finalKineticEnergyJ > 0);
    const result = projectSealedVelocity(grid, predictor.velocity, dt, options.densityKgM3);
    fieldNear(result.velocity, mac.zeroFaceField());
    result.pressurePa.forEach((value, i) => near(value, expected[i] - mean));
    checkWalls(grid, result.velocity);
    assert.ok(result.diagnostics.finalMaxDivergencePerS <= result.diagnostics.tolerancePerS);
    near(result.diagnostics.finalKineticEnergyJ, 0);
    t.diagnostic(
      JSON.stringify({
        kind: "hydrostatic-rest",
        baseK: base,
        slopeKPerM: slope,
        ...result.diagnostics,
      }),
    );
  }
});

test("lateral temperature contrast projects to the exact four-cell circulation and transports heat", (t) => {
  const grid = box(2, 1, 2, 1);
  const mac = createSealedMacOperators(grid);
  const field = new Float64Array([295, 305, 295, 305]);
  const dt = 0.4;
  const op = createSealedBuoyancy(grid, options);
  const predictor = op.step(mac.zeroFaceField(), field, dt);
  const result = projectSealedVelocity(grid, predictor.velocity, dt, options.densityKgM3);
  // Four active faces form a single divergence-free loop. The Euclidean
  // projection of (-0.2,+0.2) on the two vertical faces has circulation
  // amplitude (0.2+0.2)/4=0.1 m/s on all four faces.
  const expected = mac.zeroFaceField();
  expected.x[grid.faceIndex("x", 1, 0, 0)] = 0.1;
  expected.x[grid.faceIndex("x", 1, 0, 1)] = -0.1;
  expected.z[grid.faceIndex("z", 0, 0, 1)] = -0.1;
  expected.z[grid.faceIndex("z", 1, 0, 1)] = 0.1;
  fieldNear(result.velocity, expected);
  checkWalls(grid, result.velocity);
  near(result.diagnostics.finalKineticEnergyJ, 0.024);
  assert.ok(result.diagnostics.finalMaxDivergencePerS <= result.diagnostics.tolerancePerS);
  const advection = createSealedThermalAdvection(grid, result.velocity);
  const transported = advection.step(field, dt);
  // Independent donor-cell reference for this loop, CFL 0.04.
  transported.temperatureK.forEach((value, i) => near(value, [295, 304.6, 295.4, 305][i]));
  assert.ok(Math.abs(transported.diagnostics.relativeEnergyError) <= 1e-12);
  assert.deepEqual([...field], [295, 305, 295, 305]);
  t.diagnostic(
    JSON.stringify({
      kind: "buoyancy-pressure-advection",
      velocityMps: result.velocity.z[grid.faceIndex("z", 1, 0, 1)],
      temperatureK: [...transported.temperatureK],
      projection: result.diagnostics,
      advection: transported.diagnostics,
    }),
  );
});
