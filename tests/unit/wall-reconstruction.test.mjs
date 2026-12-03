import test from "node:test";
import assert from "node:assert/strict";
import { scenarioBuildingKey } from "../../dist/packages/domain/src/index.js";
import { createSealedMacGrid } from "../../dist/packages/mesh/src/index.js";
import { estimateIsothermalXWallPower } from "../../dist/packages/experiments/src/index.js";
import { createThermalBoundaryDiffusion } from "../../dist/packages/physics/src/index.js";

function box(cellSizeM) {
  const building = {
    schemaVersion: 1,
    id: "wall-reconstruction",
    heightM: 0.75,
    rooms: [{ id: "room", xM: 3, yM: 5, widthM: 2, depthM: 1.3 }],
    openings: [],
  };
  const scenario = {
    schemaVersion: 1,
    buildingId: building.id,
    buildingKey: scenarioBuildingKey(building),
    roomTemperatures: [{ roomId: "room", temperatureK: 300 }],
    exteriorTemperatureK: 280,
    openingStates: [],
    mesh: { cellSizeM },
    time: { durationS: 1, maxStepS: 0.125 },
  };
  return createSealedMacGrid(building, scenario);
}

function averagedPolynomial(grid, b, c, d = 0) {
  const h = grid.spacingM[0];
  return Float64Array.from({ length: grid.cellCount }, (_, i) => {
    const x = (grid.cellCoordinates(i)[0] + 0.5) * h;
    return 300 + b * x + c * (x ** 2 + h ** 2 / 12) + d * (x ** 3 + (x * h ** 2) / 4);
  });
}

function near(value, expected, tolerance = 1e-9) {
  assert.ok(Math.abs(value - expected) <= tolerance, value + " != " + expected);
}

test("quadratic wall reconstruction gives analytic signed powers on both isothermal walls", () => {
  const grid = box(0.7);
  const t = averagedPolynomial(grid, 3, 2);
  const before = new Float64Array(t);
  const area = grid.lengthsM[1] * grid.lengthsM[2];
  const conductivity = 4;
  const estimate = estimateIsothermalXWallPower(grid, t, conductivity, 300, 314);
  near(estimate.xMinW, -conductivity * 3 * area);
  near(estimate.xMaxW, conductivity * 11 * area);
  assert.deepEqual(t, before);
  const actual = createThermalBoundaryDiffusion(grid, conductivity, {
    schemaVersion: 1,
    surfaces: {
      xMin: { kind: "temperature", temperatureK: 300 },
      xMax: { kind: "temperature", temperatureK: 314 },
      yMin: { kind: "adiabatic" },
      yMax: { kind: "adiabatic" },
      floor: { kind: "adiabatic" },
      ceiling: { kind: "adiabatic" },
    },
  }).diagnose(t).surfacePowerW;
  const h = grid.spacingM[0];
  near(actual.xMin, -conductivity * area * (3 + (4 * h) / 3));
  near(actual.xMax, conductivity * area * (11 - (4 * h) / 3));
  assert.notEqual(estimate.xMinW, actual.xMin);
  assert.notEqual(estimate.xMaxW, actual.xMax);
});

test("cubic manufactured cell averages give second-order wall gradient error", (t) => {
  const errors = [];
  for (const n of [4, 8, 16]) {
    const grid = box(2 / n);
    const field = averagedPolynomial(grid, 2, 0, 1);
    const area = grid.lengthsM[1] * grid.lengthsM[2];
    const estimate = estimateIsothermalXWallPower(grid, field, 1, 300, 312);
    const lowError = estimate.xMinW / area + 2;
    const highError = estimate.xMaxW / area - 14;
    near(lowError, grid.spacingM[0] ** 2);
    near(highError, -(grid.spacingM[0] ** 2));
    errors.push(Math.abs(lowError));
  }
  const ratios = [errors[0] / errors[1], errors[1] / errors[2]];
  for (const ratio of ratios) near(ratio, 4);
  t.diagnostic(JSON.stringify({ kind: "wall-gradient-refinement", errors, ratios }));
});

test("linear and uniform states, zero conductivity and invalid reconstruction inputs", () => {
  const grid = box(0.7);
  const field = averagedPolynomial(grid, -5, 0);
  const area = grid.lengthsM[1] * grid.lengthsM[2];
  const estimated = estimateIsothermalXWallPower(grid, field, 2, 300, 290);
  near(estimated.xMinW, 10 * area);
  near(estimated.xMaxW, -10 * area);
  assert.deepEqual(estimateIsothermalXWallPower(grid, field, 0, 300, 290), {
    xMinW: 0,
    xMaxW: 0,
  });
  const uniform = new Float64Array(grid.cellCount).fill(300);
  assert.deepEqual(estimateIsothermalXWallPower(grid, uniform, 1, 300, 300), {
    xMinW: 0,
    xMaxW: 0,
  });
  assert.throws(() => estimateIsothermalXWallPower(grid, field, -1, 300, 290), RangeError);
  assert.throws(() => estimateIsothermalXWallPower(grid, field, 1, NaN, 290), RangeError);
  assert.throws(() => estimateIsothermalXWallPower(grid, new Float64Array(1), 1, 300, 290));
  field[0] = NaN;
  assert.throws(() => estimateIsothermalXWallPower(grid, field, 1, 300, 290), RangeError);
  const one = box(3);
  assert.throws(
    () => estimateIsothermalXWallPower(one, new Float64Array(one.cellCount).fill(300), 1, 300, 300),
    /two cells/,
  );
});
