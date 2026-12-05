import test from "node:test";
import assert from "node:assert/strict";
import {
  ADIABATIC_THERMAL_BOUNDARIES,
  scenarioBuildingKey,
  THERMAL_SURFACES,
} from "../../dist/packages/domain/src/index.js";
import { createFixedApertureMacGrid } from "../../dist/packages/mesh/src/index.js";
import {
  createFixedApertureWallDiffusion,
  DRY_AIR_CV_J_KG_K,
  DRY_AIR_DENSITY_KG_M3,
} from "../../dist/packages/physics/src/index.js";

const axes = ["x", "y", "z"];
const rhoCv = DRY_AIR_DENSITY_KG_M3 * DRY_AIR_CV_J_KG_K;

function near(actual, expected, tolerance = 1e-10) {
  assert.ok(Math.abs(actual - expected) <= tolerance, actual + " != " + expected);
}

function config(surfaces = {}) {
  return {
    schemaVersion: 1,
    surfaces: { ...ADIABATIC_THERMAL_BOUNDARIES.surfaces, ...surfaces },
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
    id: "open-wall-diffusion",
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

test("all four partial apertures exclude exactly their open area from wall power and flux", () => {
  for (const axis of ["x", "y"]) {
    for (const sign of [-1, 1]) {
      const grid = fixture(axis, sign, [2, 1.2, 1.5], 0.6, true);
      const selected = axis + (sign < 0 ? "Min" : "Max");
      const conditions = Object.fromEntries(
        THERMAL_SURFACES.map((surface, i) => [surface, { kind: "flux", fluxWm2: i - 2 }]),
      );
      const op = createFixedApertureWallDiffusion(grid, 0, config(conditions));
      assert.deepEqual(grid.shape, [4, 2, 3]);
      const full = { xMin: 1.8, xMax: 1.8, yMin: 3, yMax: 3, floor: 2.4, ceiling: 2.4 };
      const openingArea = axis === "x" ? 0.6 : 1;
      near(grid.aperture.areaM2, openingArea);
      full[selected] -= openingArea;
      assert.equal(op.maxStableStepS, Infinity);
      assert.equal(op.maxRowSumPerS, 0);
      const field = new Float64Array(grid.cellCount).fill(300);
      const dt = 0.25;
      const flux = op.heatFluxWm2(field);
      const result = op.step(field, dt);
      for (const surface of THERMAL_SURFACES) {
        near(op.solidSurfaceAreaM2[surface], full[surface]);
        near(result.surfaceEnergyJ[surface], dt * full[surface] * conditions[surface].fluxWm2);
      }
      const expectedPower = new Float64Array(grid.cellCount);
      for (const [normal, component] of axes.entries()) {
        for (let i = 0; i < grid.faceCounts[component]; i++) {
          const face = grid.faceInfo(component, i);
          if (face.boundary !== "solid") {
            assert.equal(flux[component][i], 0);
            continue;
          }
          const side = face.minusCell === null ? 0 : 1;
          const prescribed = conditions[THERMAL_SURFACES[2 * normal + side]].fluxWm2;
          near(flux[component][i], side === 0 ? prescribed : -prescribed);
          expectedPower[face.minusCell ?? face.plusCell] += prescribed * face.areaM2;
        }
      }
      for (let i = 0; i < grid.cellCount; i++) {
        near(result.temperatureK[i], 300 + (dt * expectedPower[i]) / op.cellHeatCapacityJK);
      }
      balance(op, field, result);
      assert.ok(Object.isFrozen(op.solidSurfaceAreaM2));
    }
  }
});

test("one-cell floor temperature and ceiling exchange have independent half-cell resistance", () => {
  for (const axis of ["x", "y"]) {
    for (const sign of [-1, 1]) {
      const grid = fixture(axis, sign, [1, 1, 1]);
      const op = createFixedApertureWallDiffusion(
        grid,
        rhoCv,
        config({
          floor: { kind: "temperature", temperatureK: 310 },
          ceiling: { kind: "exchange", exteriorTemperatureK: 290, coefficientWm2K: 2 * rhoCv },
        }),
      );
      const field = new Float64Array([300]);
      near(op.maxRowSumPerS, 3);
      near(op.maxStableStepS, 1 / 3);
      const result = op.step(field, 0.25);
      near(result.temperatureK[0], 302.5);
      near(result.surfaceEnergyJ.floor, 5 * rhoCv);
      near(result.surfaceEnergyJ.ceiling, -2.5 * rhoCv);
      near(result.diagnostics.surfacePowerW.floor, 15 * rhoCv);
      near(result.diagnostics.surfacePowerW.ceiling, -12.5 * rhoCv);
      const flux = op.heatFluxWm2(field);
      near(flux.z[0], 20 * rhoCv);
      near(flux.z[1], 10 * rhoCv);
      assert.equal(flux[axis][sign < 0 ? 0 : 1], 0);
      balance(op, field, result);
      assert.throws(() => op.step(field, 0.34), /unstable/);
    }
  }
});

test("partial solid temperature law and internal diffusion match independent cell stencil", (t) => {
  let checked = 0;
  let maxError = 0;
  for (const axis of ["x", "y"]) {
    for (const sign of [-1, 1]) {
      const grid = fixture(axis, sign, [2, 1.2, 1.5], 0.6, true);
      const normal = axes.indexOf(axis);
      const tangent = 1 - normal;
      const selected = axis + (sign < 0 ? "Min" : "Max");
      const op = createFixedApertureWallDiffusion(
        grid,
        rhoCv * 0.01,
        config({ [selected]: { kind: "temperature", temperatureK: 290 } }),
      );
      const field = Float64Array.from({ length: grid.cellCount }, (_, i) => 300 + (i % 7));
      let maxRow = 0;
      let boundaryPower = 0;
      const rates = new Float64Array(grid.cellCount);
      for (let i = 0; i < grid.cellCount; i++) {
        const c = grid.cellCoordinates(i);
        let row = 0;
        for (const direction of [0, 1, 2]) {
          const rate = 0.01 / grid.spacingM[direction] ** 2;
          for (const side of [-1, 1]) {
            const adjacent = [...c];
            adjacent[direction] += side;
            if (adjacent[direction] >= 0 && adjacent[direction] < grid.shape[direction]) {
              row += rate;
              rates[i] += rate * (field[grid.cellIndex(...adjacent)] - field[i]);
            } else if (direction === normal && side === sign) {
              const open = c[tangent] < grid.shape[tangent] / 2 && c[2] >= 1;
              if (!open) {
                row += 2 * rate;
                const change = 2 * rate * (290 - field[i]);
                rates[i] += change;
                boundaryPower += op.cellHeatCapacityJK * change;
              }
            }
          }
        }
        maxRow = Math.max(maxRow, row);
      }
      near(op.maxRowSumPerS, maxRow);
      const dt = op.maxStableStepS;
      const result = op.step(field, dt);
      near(result.surfaceEnergyJ[selected], dt * boundaryPower, 1e-8);
      for (let i = 0; i < grid.cellCount; i++) {
        const expected = field[i] + dt * rates[i];
        near(result.temperatureK[i], expected);
        maxError = Math.max(maxError, Math.abs(result.temperatureK[i] - expected));
        checked++;
      }
      assert.ok(result.diagnostics.minTemperatureK >= 290);
      assert.ok(result.diagnostics.maxTemperatureK <= Math.max(...field));
      balance(op, field, result);
      const flux = op.heatFluxWm2(field);
      for (let i = 0; i < flux[axis].length; i++) {
        if (grid.faceInfo(axis, i).boundary === "aperture") assert.equal(flux[axis][i], 0);
      }
    }
  }
  t.diagnostic(JSON.stringify({ kind: "open-wall-stencil", checked, maxError }));
});

test("mixed thermal eigenmode gives second-order spatial convergence with no aperture diffusion", (t) => {
  const errors = [];
  const alpha = 0.01;
  for (const n of [8, 16, 32, 64]) {
    const grid = fixture("x", 1, [1, 0.01, 0.01], 1 / n);
    const op = createFixedApertureWallDiffusion(
      grid,
      rhoCv * alpha,
      config({ xMin: { kind: "temperature", temperatureK: 300 } }),
    );
    assert.deepEqual(grid.shape, [n, 1, 1]);
    const field = Float64Array.from(
      { length: n },
      (_, i) => 300 + 5 * Math.sin((Math.PI * (i + 0.5)) / (2 * n)),
    );
    const lambda = 4 * alpha * n ** 2 * Math.sin(Math.PI / (4 * n)) ** 2;
    const exactLambda = alpha * (Math.PI / 2) ** 2;
    const dt = op.maxStableStepS / 4;
    const result = op.step(field, dt);
    let sum = 0;
    for (let i = 0; i < n; i++) {
      const derivative = (result.temperatureK[i] - field[i]) / dt;
      near(derivative, -lambda * (field[i] - 300));
      sum += (derivative + exactLambda * (field[i] - 300)) ** 2;
    }
    errors.push(Math.sqrt(sum / n));
    assert.equal(op.heatFluxWm2(field).x[n], 0);
    balance(op, field, result);
  }
  const ratios = errors.slice(1).map((error, i) => errors[i] / error);
  for (const ratio of ratios) assert.ok(ratio >= 3.5 && ratio <= 4.5);
  t.diagnostic(JSON.stringify({ kind: "open-wall-spatial", errors, ratios }));
});

test("solid reservoir exchange follows the exact one-cell exponential at first order in time", (t) => {
  const grid = fixture("x", 1, [1, 1, 1]);
  const op = createFixedApertureWallDiffusion(
    grid,
    rhoCv,
    config({ floor: { kind: "exchange", exteriorTemperatureK: 280, coefficientWm2K: 2 * rhoCv } }),
  );
  const exact = 280 + 20 * Math.exp(-1);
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
    errors.push(Math.abs(current[0] - exact));
  }
  const ratios = errors.slice(1).map((error, i) => errors[i] / error);
  for (const ratio of ratios) assert.ok(ratio >= 1.8 && ratio <= 2.2);
  t.diagnostic(JSON.stringify({ kind: "open-wall-temporal", errors, ratios }));
});

test("adiabatic conduction preserves uniform temperatures and conserves internal heat", () => {
  const grid = fixture("x", 1);
  const op = createFixedApertureWallDiffusion(grid, rhoCv);
  const uniform = new Float64Array([300, 300]);
  assert.deepEqual(op.step(uniform, 1).temperatureK, uniform);
  const initial = new Float64Array([290, 310]);
  const result = op.step(initial, 0.25);
  assert.deepEqual([...result.temperatureK], [295, 305]);
  assert.equal(result.netBoundaryEnergyJ, 0);
  assert.equal(result.diagnostics.boundaryThermalPowerW, 0);
  near(op.heatFluxWm2(initial).z[1], -20 * rhoCv);
  balance(op, initial, result);
});

test("invalid inputs, full-aperture wall laws and negative temperatures fail transactionally", () => {
  const grid = fixture("x", 1, [1, 1, 1]);
  for (const condition of [
    { kind: "flux", fluxWm2: 0 },
    { kind: "temperature", temperatureK: 300 },
    { kind: "exchange", exteriorTemperatureK: 300, coefficientWm2K: 0 },
  ]) {
    assert.throws(
      () => createFixedApertureWallDiffusion(grid, rhoCv, config({ xMax: condition })),
      /without solid faces/,
    );
  }
  for (const value of [-1, NaN, Infinity, Number.MIN_VALUE]) {
    assert.throws(() => createFixedApertureWallDiffusion(grid, value));
  }
  const raw = config({ floor: { kind: "flux", fluxWm2: -rhoCv * 400 } });
  const op = createFixedApertureWallDiffusion(grid, 0, raw);
  raw.surfaces.floor.fluxWm2 = 0;
  const field = new Float64Array([300]);
  assert.throws(() => op.step(field, 1), /temperature/);
  assert.equal(field[0], 300);
  const zero = op.step(field, 0);
  assert.deepEqual(zero.temperatureK, field);
  assert.notEqual(zero.temperatureK, field);
  assert.equal(zero.netBoundaryEnergyJ, 0);
  near(op.step(field, 0.25).temperatureK[0], 200);
  assert.ok(Object.isFrozen(op.boundaries.surfaces.floor));
  for (const dt of [-1, NaN, Infinity]) assert.throws(() => op.step(field, dt));
  for (const invalid of [
    new Float32Array(field),
    new Float64Array([0]),
    new Float64Array([NaN]),
    new Float64Array([300, 300]),
  ]) {
    assert.throws(() => op.step(invalid, 0));
    assert.throws(() => op.diagnose(invalid));
    assert.throws(() => op.heatFluxWm2(invalid));
  }
});
