import test from "node:test";
import assert from "node:assert/strict";
import {
  ADIABATIC_THERMAL_BOUNDARIES,
  scenarioBuildingKey,
  THERMAL_SURFACES,
} from "../../dist/packages/domain/src/index.js";
import {
  createFixedApertureMacGrid,
  createFixedMultiApertureMacGrid,
} from "../../dist/packages/mesh/src/index.js";
import {
  createFixedApertureWallDiffusion,
  createFixedMultiApertureWallDiffusion,
  DRY_AIR_CV_J_KG_K,
  DRY_AIR_DENSITY_KG_M3,
} from "../../dist/packages/physics/src/index.js";

const axes = ["x", "y", "z"];
const rhoCv = DRY_AIR_DENSITY_KG_M3 * DRY_AIR_CV_J_KG_K;

function near(actual, expected, tolerance = 1e-9) {
  assert.ok(Math.abs(actual - expected) <= tolerance, actual + " != " + expected);
}

function fixture(lengths, h, plans, active = plans.map((p) => p[0])) {
  const [widthM, depthM, heightM] = lengths;
  const building = {
    schemaVersion: 1,
    id: "multi-wall-diffusion",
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

function config(surfaces = {}) {
  return {
    schemaVersion: 1,
    surfaces: { ...ADIABATIC_THERMAL_BOUNDARIES.surfaces, ...surfaces },
  };
}

function balance(op, old, result) {
  const capacity = op.cellHeatCapacityJK;
  const sum = (field) => field.reduce((total, value) => total + value, 0);
  near(result.diagnostics.internalEnergyJ, capacity * sum(result.temperatureK), 1e-7);
  near(capacity * (sum(result.temperatureK) - sum(old)), result.netBoundaryEnergyJ, 1e-7);
  near(
    result.netBoundaryEnergyJ,
    Object.values(result.surfaceEnergyJ).reduce((a, b) => a + b, 0),
  );
  assert.ok(Math.abs(result.relativeEnergyError) <= 1e-12);
}

function fourWalls() {
  const { building, scenario } = fixture([2, 1.2, 1.5], 0.6, [
    ["a", "x:0:0:1200", 0, 0.6, 0.5, 1],
    ["b", "x:2000:0:1200", 0, 0.6, 0.5, 1],
    ["c", "y:0:0:2000", 0, 1, 0.5, 1],
    ["d", "y:1200:0:2000", 0, 1, 0.5, 1],
  ]);
  return createFixedMultiApertureMacGrid(building, scenario);
}

function opposite(active = ["left", "right"]) {
  const { building, scenario } = fixture(
    [1, 1, 1],
    1,
    [
      ["left", "x:0:0:1000", 0, 1, 0, 1],
      ["right", "x:1000:0:1000", 0, 1, 0, 1],
    ],
    active,
  );
  return { building, scenario, grid: createFixedMultiApertureMacGrid(building, scenario) };
}

test("four partial openings exclude their areas from signed prescribed wall heat", () => {
  const grid = fourWalls();
  assert.deepEqual(grid.shape, [4, 2, 3]);
  const conditions = Object.fromEntries(
    THERMAL_SURFACES.map((surface, i) => [surface, { kind: "flux", fluxWm2: i - 2 }]),
  );
  const op = createFixedMultiApertureWallDiffusion(grid, 0, config(conditions));
  const areas = { xMin: 1.2, xMax: 1.2, yMin: 2, yMax: 2, floor: 2.4, ceiling: 2.4 };
  const old = new Float64Array(grid.cellCount).fill(300);
  const dt = 0.25;
  const result = op.step(old, dt);
  const flux = op.heatFluxWm2(old);
  assert.equal(op.maxStableStepS, Infinity);
  for (const surface of THERMAL_SURFACES) {
    near(op.solidSurfaceAreaM2[surface], areas[surface]);
    near(result.surfaceEnergyJ[surface], dt * areas[surface] * conditions[surface].fluxWm2);
  }
  const expectedPower = new Float64Array(grid.cellCount);
  for (const [normal, axis] of axes.entries()) {
    for (let i = 0; i < grid.faceCounts[axis]; i++) {
      const face = grid.faceInfo(axis, i);
      if (face.boundary !== "solid") {
        assert.equal(flux[axis][i], 0);
        continue;
      }
      const side = face.minusCell === null ? 0 : 1;
      const prescribed = conditions[THERMAL_SURFACES[2 * normal + side]].fluxWm2;
      near(flux[axis][i], side === 0 ? prescribed : -prescribed);
      expectedPower[face.minusCell ?? face.plusCell] += prescribed * face.areaM2;
    }
  }
  for (let i = 0; i < grid.cellCount; i++) {
    near(result.temperatureK[i], 300 + (dt * expectedPower[i]) / op.cellHeatCapacityJK);
  }
  balance(op, old, result);
});

test("four-wall Dirichlet diffusion matches an independent cell stencil", () => {
  const grid = fourWalls();
  const alpha = 0.01;
  const conditions = Object.fromEntries(
    THERMAL_SURFACES.slice(0, 4).map((surface) => [
      surface,
      { kind: "temperature", temperatureK: 290 },
    ]),
  );
  const op = createFixedMultiApertureWallDiffusion(grid, rhoCv * alpha, config(conditions));
  const old = Float64Array.from({ length: grid.cellCount }, (_, i) => 300 + (i % 7));
  const rates = new Float64Array(grid.cellCount);
  const powers = Object.fromEntries(THERMAL_SURFACES.map((surface) => [surface, 0]));
  let maxRow = 0;
  for (let i = 0; i < grid.cellCount; i++) {
    const c = grid.cellCoordinates(i);
    let row = 0;
    for (const direction of [0, 1, 2]) {
      const rate = alpha / grid.spacingM[direction] ** 2;
      for (const side of [-1, 1]) {
        const adjacent = [...c];
        adjacent[direction] += side;
        if (adjacent[direction] >= 0 && adjacent[direction] < grid.shape[direction]) {
          row += rate;
          rates[i] += rate * (old[grid.cellIndex(...adjacent)] - old[i]);
        } else if (direction < 2) {
          const open = c[2] >= 1 && (direction === 0 ? c[1] === 0 : c[0] < 2);
          if (!open) {
            row += 2 * rate;
            const change = 2 * rate * (290 - old[i]);
            rates[i] += change;
            const surface = THERMAL_SURFACES[2 * direction + (side === 1 ? 1 : 0)];
            powers[surface] += op.cellHeatCapacityJK * change;
          }
        }
      }
    }
    maxRow = Math.max(maxRow, row);
  }
  near(op.maxRowSumPerS, maxRow);
  const dt = op.maxStableStepS;
  const result = op.step(old, dt);
  for (let i = 0; i < old.length; i++) {
    near(result.temperatureK[i], old[i] + dt * rates[i]);
  }
  for (const surface of THERMAL_SURFACES) {
    near(result.surfaceEnergyJ[surface], dt * powers[surface], 1e-8);
  }
  assert.ok(result.diagnostics.minTemperatureK >= 290);
  assert.ok(result.diagnostics.maxTemperatureK <= Math.max(...old));
  balance(op, old, result);
  const flux = op.heatFluxWm2(old);
  for (const axis of axes) {
    for (let i = 0; i < grid.faceCounts[axis]; i++) {
      if (grid.faceInfo(axis, i).boundary === "aperture") assert.equal(flux[axis][i], 0);
    }
  }
  assert.throws(() => op.step(old, dt * 1.01), /unstable/);
});

test("two full opposite windows retain only floor and ceiling heat exchange", () => {
  const { grid } = opposite();
  const op = createFixedMultiApertureWallDiffusion(
    grid,
    rhoCv,
    config({
      floor: { kind: "temperature", temperatureK: 310 },
      ceiling: { kind: "exchange", exteriorTemperatureK: 290, coefficientWm2K: 2 * rhoCv },
    }),
  );
  near(op.maxRowSumPerS, 3);
  assert.equal(op.solidSurfaceAreaM2.xMin, 0);
  assert.equal(op.solidSurfaceAreaM2.xMax, 0);
  const old = new Float64Array([300]);
  const result = op.step(old, 0.25);
  near(result.temperatureK[0], 302.5);
  near(result.surfaceEnergyJ.floor, 5 * rhoCv);
  near(result.surfaceEnergyJ.ceiling, -2.5 * rhoCv);
  near(result.diagnostics.surfacePowerW.floor, 15 * rhoCv);
  near(result.diagnostics.surfacePowerW.ceiling, -12.5 * rhoCv);
  assert.deepEqual([...op.heatFluxWm2(old).x], [0, 0]);
  balance(op, old, result);
});

test("opposite aperture insulated scalar mode converges at second order in space", (t) => {
  const alpha = 0.01;
  const errors = [];
  for (const n of [8, 16, 32, 64]) {
    const { building, scenario } = fixture([1, 0.01, 0.01], 1 / n, [
      ["left", "x:0:0:10", 0, 0.01, 0, 0.01],
      ["right", "x:1000:0:10", 0, 0.01, 0, 0.01],
    ]);
    const grid = createFixedMultiApertureMacGrid(building, scenario);
    assert.deepEqual(grid.shape, [n, 1, 1]);
    const op = createFixedMultiApertureWallDiffusion(grid, rhoCv * alpha);
    const old = Float64Array.from(
      { length: n },
      (_, i) => 300 + 5 * Math.cos((Math.PI * (i + 0.5)) / n),
    );
    const lambda = 4 * alpha * n ** 2 * Math.sin(Math.PI / (2 * n)) ** 2;
    const exactLambda = alpha * Math.PI ** 2;
    const dt = op.maxStableStepS / 4;
    const result = op.step(old, dt);
    let sum = 0;
    for (let i = 0; i < n; i++) {
      const derivative = (result.temperatureK[i] - old[i]) / dt;
      near(derivative, -lambda * (old[i] - 300));
      sum += (derivative + exactLambda * (old[i] - 300)) ** 2;
    }
    errors.push(Math.sqrt(sum / n));
    assert.equal(result.netBoundaryEnergyJ, 0);
    balance(op, old, result);
  }
  const ratios = errors.slice(1).map((error, i) => errors[i] / error);
  for (const ratio of ratios) assert.ok(ratio >= 3.5 && ratio <= 4.5);
  t.diagnostic(JSON.stringify({ kind: "multi-wall-spatial", errors, ratios }));
});

test("solid reservoir cooling converges to the exact one-cell exponential", (t) => {
  const { grid } = opposite();
  const op = createFixedMultiApertureWallDiffusion(
    grid,
    rhoCv,
    config({ floor: { kind: "exchange", exteriorTemperatureK: 280, coefficientWm2K: 2 * rhoCv } }),
  );
  const errors = [];
  for (const n of [8, 16, 32, 64]) {
    let current = new Float64Array([300]);
    let energy = 0;
    for (let i = 0; i < n; i++) {
      const result = op.step(current, 1 / n);
      energy += result.netBoundaryEnergyJ;
      balance(op, current, result);
      current = result.temperatureK;
    }
    near(rhoCv * (current[0] - 300), energy, 1e-8);
    errors.push(Math.abs(current[0] - (280 + 20 * Math.exp(-1))));
  }
  const ratios = errors.slice(1).map((error, i) => errors[i] / error);
  for (const ratio of ratios) assert.ok(ratio >= 1.8 && ratio <= 2.2);
  t.diagnostic(JSON.stringify({ kind: "multi-wall-temporal", errors, ratios }));
});

test("plural one-window diffusion retains exact singular parity", () => {
  for (const id of ["left", "right"]) {
    const { building, scenario, grid } = opposite([id]);
    const single = createFixedApertureMacGrid(building, scenario);
    const boundary = config({ floor: { kind: "temperature", temperatureK: 310 } });
    const plural = createFixedMultiApertureWallDiffusion(grid, rhoCv, boundary);
    const old = createFixedApertureWallDiffusion(single, rhoCv, boundary);
    const field = new Float64Array([300]);
    assert.deepEqual(plural.solidSurfaceAreaM2, old.solidSurfaceAreaM2);
    assert.equal(plural.maxStableStepS, old.maxStableStepS);
    assert.deepEqual(plural.heatFluxWm2(field), old.heatFluxWm2(field));
    assert.deepEqual(plural.step(field, 0.25), old.step(field, 0.25));
    assert.throws(() => createFixedMultiApertureWallDiffusion(single, rhoCv), /validated/);
    assert.throws(() => createFixedApertureWallDiffusion(grid, rhoCv), /validated/);
  }
});

test("fully open walls reject incompatible laws and source failure preserves inputs", () => {
  const { grid } = opposite();
  for (const surface of ["xMin", "xMax"]) {
    for (const condition of [
      { kind: "flux", fluxWm2: 0 },
      { kind: "temperature", temperatureK: 300 },
      { kind: "exchange", exteriorTemperatureK: 300, coefficientWm2K: 0 },
    ]) {
      assert.throws(
        () => createFixedMultiApertureWallDiffusion(grid, rhoCv, config({ [surface]: condition })),
        /without solid faces/,
      );
    }
  }
  const op = createFixedMultiApertureWallDiffusion(
    grid,
    0,
    config({ floor: { kind: "flux", fluxWm2: -rhoCv * 400 } }),
  );
  const old = new Float64Array([300]);
  assert.throws(() => op.step(old, 1), /temperature/);
  assert.equal(old[0], 300);
  assert.deepEqual(op.step(old, 0).temperatureK, old);
  assert.notEqual(op.step(old, 0).temperatureK, old);
  for (const dt of [-1, NaN, Infinity]) assert.throws(() => op.step(old, dt));
  assert.throws(() => op.step(new Float64Array([NaN]), 0));
});
