import test from "node:test";
import assert from "node:assert/strict";
import { scenarioBuildingKey } from "../../dist/packages/domain/src/index.js";
import { createFixedApertureMacGrid } from "../../dist/packages/mesh/src/index.js";
import {
  createFixedApertureBuoyancy,
  createFixedApertureMacOperators,
  createFixedApertureThermalAdvection,
  DRY_AIR_CV_J_KG_K,
  DRY_AIR_DENSITY_KG_M3,
  projectFixedApertureVelocity,
} from "../../dist/packages/physics/src/index.js";

const axes = ["x", "y", "z"];
const options = Object.freeze({
  referenceTemperatureK: 300,
  densityKgM3: DRY_AIR_DENSITY_KG_M3,
  thermalExpansionPerK: 0.01,
  gravityMps2: 10,
});

function near(actual, expected, tolerance = 1e-10) {
  assert.ok(Math.abs(actual - expected) <= tolerance, actual + " != " + expected);
}

function fieldNear(a, b) {
  for (const axis of axes) a[axis].forEach((value, i) => near(value, b[axis][i]));
}

function fixture(axis, sign, lengths = [1, 1, 2], h = 1, partial = false) {
  const [widthM, depthM, heightM] = lengths;
  const normal = axis === "x" ? 0 : 1;
  const tangent = 1 - normal;
  const mm = (value) => Math.round(value * 1000);
  const wallId = [axis, sign === -1 ? 0 : mm(lengths[normal]), 0, mm(lengths[tangent])].join(":");
  const building = {
    schemaVersion: 1,
    id: "open-buoyancy",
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

function checkWalls(grid, field) {
  for (const axis of axes) {
    for (let i = 0; i < field[axis].length; i++) {
      if (grid.faceInfo(axis, i).boundary === "solid") assert.equal(field[axis][i], 0);
    }
  }
}

test("open buoyancy uses exterior reference and centered vertical acceleration", () => {
  for (const axis of ["x", "y"]) {
    for (const sign of [-1, 1]) {
      const grid = fixture(axis, sign);
      const mac = createFixedApertureMacOperators(grid);
      const op = createFixedApertureBuoyancy(grid, options);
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
    }
  }
});

test("buoyancy work accounts for unchanged half-volume aperture kinetic energy", () => {
  const grid = fixture("x", 1);
  const mac = createFixedApertureMacOperators(grid);
  const velocity = mac.zeroFaceField();
  velocity.x[grid.faceIndex("x", 1, 0, 0)] = 2;
  velocity.x[grid.faceIndex("x", 1, 0, 1)] = -1;
  velocity.z[1] = -1;
  const before = Object.fromEntries(axes.map((axis) => [axis, velocity[axis].slice()]));
  const field = new Float64Array([305, 305]);
  const result = createFixedApertureBuoyancy(grid, options).step(velocity, field, 0.4);
  const d = result.diagnostics;
  near(d.initialKineticEnergyJ, 2.1);
  near(d.finalKineticEnergyJ, 1.884);
  near(d.forceWorkJ, -0.216);
  near(d.kineticEnergyChangeJ, -0.216);
  near(d.workErrorJ, 0);
  assert.deepEqual(result.velocity.x, before.x);
  assert.deepEqual(velocity, before);
  assert.deepEqual([...field], [305, 305]);
  checkWalls(grid, result.velocity);
});

test("two-cell buoyancy and mixed pressure generate exact bidirectional exchange from rest", (t) => {
  const reports = [];
  const dt = 0.4;
  const rho = options.densityKgM3;
  for (const axis of ["x", "y"]) {
    for (const sign of [-1, 1]) {
      const grid = fixture(axis, sign);
      const mac = createFixedApertureMacOperators(grid);
      const op = createFixedApertureBuoyancy(grid, options);
      for (const contrast of [-5, 0, 5]) {
        const temp = 300 + contrast;
        const field = new Float64Array([temp, temp]);
        const predictor = op.step(mac.zeroFaceField(), field, dt);
        // A=[[3,-1],[-1,3]], b=[-w,+w], q=[-w/4,+w/4].
        const w = dt * options.gravityMps2 * options.thermalExpansionPerK * contrast;
        const projected = projectFixedApertureVelocity(grid, predictor.velocity, dt, rho);
        const expected = mac.zeroFaceField();
        const low = [0, 0, 0];
        low[axis === "x" ? 0 : 1] = sign < 0 ? 0 : 1;
        const high = [...low];
        high[2]++;
        expected[axis][grid.faceIndex(axis, ...low)] = (-sign * w) / 2;
        expected[axis][grid.faceIndex(axis, ...high)] = (sign * w) / 2;
        expected.z[1] = w / 2;
        fieldNear(projected.velocity, expected);
        near(projected.correctionPotentialM2S[0], -w / 4);
        near(projected.correctionPotentialM2S[1], w / 4);
        near(projected.pressurePa[0], (-rho * w) / (4 * dt));
        near(projected.pressurePa[1], (rho * w) / (4 * dt));
        near(projected.diagnostics.initialKineticEnergyJ, (rho * w ** 2) / 2);
        near(projected.diagnostics.finalKineticEnergyJ, (rho * w ** 2) / 4);
        const flow = projected.diagnostics.finalVolumeFlow;
        near(flow.inflowM3S, Math.abs(w) / 2);
        near(flow.outflowM3S, Math.abs(w) / 2);
        near(flow.netOutwardM3S, 0);
        const transport = createFixedApertureThermalAdvection(grid, projected.velocity, 300);
        const result = transport.step(field, dt);
        const change = dt * (Math.abs(w) / 2) * (300 - temp);
        near(result.temperatureK[0], temp + (w > 0 ? change : 0));
        near(result.temperatureK[1], temp + (w < 0 ? change : 0));
        near(
          result.diagnostics.boundaryThermalEnergyJ,
          rho * DRY_AIR_CV_J_KG_K * change,
        );
        assert.ok(Math.abs(result.diagnostics.relativeEnergyError) <= 1e-12);
        checkWalls(grid, projected.velocity);
        reports.push({
          axis,
          sign,
          contrast,
          grossFlow: flow.inflowM3S,
          divergence: projected.diagnostics.finalMaxDivergencePerS,
          thermalError: result.diagnostics.relativeEnergyError,
        });
      }
    }
  }
  t.diagnostic(JSON.stringify({ kind: "open-buoyancy-projection", reports }));
});

test("anisotropic partial aperture interpolates linear temperatures exactly on vertical faces", () => {
  for (const axis of ["x", "y"]) {
    for (const sign of [-1, 1]) {
      const grid = fixture(axis, sign, [2, 1.2, 1.5], 0.6, true);
      const field = Float64Array.from({ length: grid.cellCount }, (_, i) => {
        const [x, y, z] = grid.cellCenterM(i);
        return 298 + x - y + 2 * z;
      });
      const op = createFixedApertureBuoyancy(grid, options);
      const source = op.acceleration(field);
      for (const component of axes) {
        for (let i = 0; i < source.accelerationMps2[component].length; i++) {
          const face = grid.faceInfo(component, i);
          const [x, y, z] = face.centerM;
          const expected =
            component === "z" && face.boundary === "interior" ? 0.1 * (-2 + x - y + 2 * z) : 0;
          near(source.accelerationMps2[component][i], expected);
        }
      }
      checkWalls(grid, source.accelerationMps2);
    }
  }
});

test("open buoyancy face interpolation retains second-order spatial convergence", (t) => {
  const errors = [];
  for (const n of [8, 16, 32, 64]) {
    const grid = fixture("x", 1, [0.01, 0.01, 1], 1 / n);
    const op = createFixedApertureBuoyancy(grid, options);
    const field = Float64Array.from(
      { length: grid.cellCount },
      (_, i) => 300 + 5 * Math.sin(Math.PI * grid.cellCenterM(i)[2]),
    );
    const source = op.acceleration(field);
    let sum = 0;
    for (let k = 1; k < n; k++) {
      const exact = 0.5 * Math.sin((Math.PI * k) / n);
      sum += (source.accelerationMps2.z[k] - exact) ** 2;
    }
    errors.push(Math.sqrt(sum / (n - 1)));
  }
  const ratios = errors.slice(1).map((error, i) => errors[i] / error);
  for (const ratio of ratios) assert.ok(ratio >= 3.5 && ratio <= 4.5);
  t.diagnostic(JSON.stringify({ kind: "open-buoyancy-spatial", errors, ratios }));
});

test("frozen force is exact under time partition and preserves a one-cell aperture velocity", () => {
  const grid = fixture("x", 1);
  const mac = createFixedApertureMacOperators(grid);
  const config = { ...options };
  const op = createFixedApertureBuoyancy(grid, config);
  config.gravityMps2 = 0;
  const field = new Float64Array([305, 305]);
  const zero = mac.zeroFaceField();
  const once = op.step(zero, field, 1);
  let velocity = zero;
  for (let i = 0; i < 10; i++) velocity = op.step(velocity, field, 0.1).velocity;
  fieldNear(once.velocity, velocity);
  once.velocity.z.fill(42);
  fieldNear(op.step(zero, field, 1).velocity, velocity);
  assert.ok(Object.isFrozen(op));
  assert.ok(Object.isFrozen(op.options));
  const one = fixture("y", -1, [1, 1, 1]);
  const active = createFixedApertureMacOperators(one).zeroFaceField();
  active.y[0] = 2;
  const result = createFixedApertureBuoyancy(one, options).step(
    active,
    new Float64Array([305]),
    100,
  );
  assert.deepEqual(result.velocity, active);
  near(result.diagnostics.initialKineticEnergyJ, options.densityKgM3);
  assert.equal(result.diagnostics.forceWorkJ, 0);
  assert.notEqual(result.velocity.y, active.y);
});

test("disabled or zero-step force preserves inputs and invalid force data fails safely", () => {
  const grid = fixture("x", 1);
  const zero = createFixedApertureMacOperators(grid).zeroFaceField();
  const field = new Float64Array([305, 305]);
  const op = createFixedApertureBuoyancy(grid, options);
  assert.deepEqual(op.step(zero, field, 0).velocity, zero);
  for (const disabled of [{ gravityMps2: 0 }, { thermalExpansionPerK: 0 }]) {
    const inactive = createFixedApertureBuoyancy(grid, { ...options, ...disabled });
    const result = inactive.step(zero, new Float64Array([100, 1000]), 100);
    assert.deepEqual(result.velocity, zero);
    assert.equal(result.diagnostics.maxAbsDensityAnomaly, 0);
  }
  for (const key of Object.keys(options)) {
    for (const value of [-1, NaN, Infinity]) {
      assert.throws(() => createFixedApertureBuoyancy(grid, { ...options, [key]: value }));
    }
  }
  assert.throws(() => createFixedApertureBuoyancy(grid, { ...options, densityKgM3: 0 }));
  assert.throws(() => createFixedApertureBuoyancy(grid, { ...options, referenceTemperatureK: 0 }));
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
  assert.throws(() => op.step(zero, field, 0), /solid boundary/);
  assert.equal(zero.z[0], 0.1);
  assert.deepEqual([...field], [305, 305]);
});
