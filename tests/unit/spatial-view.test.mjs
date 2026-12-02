import test from "node:test";
import assert from "node:assert/strict";
import { getTemplate } from "../../dist/packages/templates/src/index.js";
import { createSealedDiffusionCosineCase } from "../../dist/packages/simulation/src/index.js";
import {
  extractTemperatureSlice,
  sliceCell,
  temperatureColor,
} from "../../dist/apps/web/src/thermal-slice.js";

function lab(axis = "x", amplitude = 10) {
  const { building, scenario } = getTemplate("sealed-room-v1");
  return createSealedDiffusionCosineCase(building, scenario, 8.616, axis, amplitude);
}

test("cosine laboratory uses exact cell averages and advances the validated physical solver", () => {
  const simulation = lab();
  const g = simulation.grid;
  const before = simulation.snapshot();
  assert.deepEqual(g.shape, [20, 15, 13]);
  const angle = Math.PI / 40;
  const expected = 293.15 + 10 * (Math.sin(angle) / angle) * Math.cos(angle);
  assert.ok(Math.abs(before.temperatureK[g.cellIndex(0, 7, 6)] - expected) < 1e-12);
  assert.ok(Math.abs(before.meanTemperatureK - 293.15) < 1e-10);
  simulation.advanceTo(5);
  const after = simulation.snapshot();
  assert.equal(after.elapsedS, 5);
  assert.ok(after.maxTemperatureK < before.maxTemperatureK);
  assert.ok(after.minTemperatureK > before.minTemperatureK);
  assert.ok(Math.abs(after.relativeEnergyError) <= 1e-12);
  assert.equal(before.elapsedS, 0);
  assert.equal(before.temperatureK[g.cellIndex(0, 7, 6)], expected);
  simulation.reset();
  assert.deepEqual(simulation.snapshot(), before);
});

test("uniform and vertical cosine cases use independent fields and reject invalid modes", () => {
  const uniform = lab("x", 0);
  const start = uniform.snapshot();
  uniform.advanceTo(5);
  assert.deepEqual(uniform.snapshot().temperatureK, start.temperatureK);
  const vertical = lab("z");
  const g = vertical.grid;
  const t = vertical.snapshot().temperatureK;
  assert.equal(t[g.cellIndex(0, 0, 0)], t[g.cellIndex(19, 14, 0)]);
  assert.ok(t[g.cellIndex(0, 0, 0)] > t[g.cellIndex(0, 0, 12)]);
  t.fill(1);
  assert.ok(vertical.snapshot().minTemperatureK > 1);
  assert.throws(() => lab("bad"), /axis/);
  assert.throws(() => lab("x", -1), /amplitude/);
  assert.throws(() => lab("x", 300), /amplitude/);
});

test("all three orthogonal slices preserve aspect, cell-centre location and top-row orientation", () => {
  const g = lab().grid;
  const field = Float64Array.from({ length: g.cellCount }, (_, i) => 273.15 + i / 100);
  const cases = [
    ["xy", 3, 20, 15, [0, 14, 3], [19, 0, 3], 4, 3],
    ["xz", 4, 20, 13, [0, 4, 12], [19, 4, 0], 4, 2.6],
    ["yz", 5, 15, 13, [5, 0, 12], [5, 14, 0], 3, 2.6],
  ];
  for (const [plane, layer, columns, rows, first, last, width, height] of cases) {
    const result = extractTemperatureSlice(g, field, plane, layer);
    assert.deepEqual([result.columns, result.rows], [columns, rows]);
    assert.deepEqual([result.widthM, result.heightM], [width, height]);
    assert.ok(Math.abs(result.positionM - (layer + 0.5) * 0.2) < 1e-12);
    assert.deepEqual(sliceCell(g, plane, layer, 0, 0), first);
    assert.deepEqual(sliceCell(g, plane, layer, columns - 1, rows - 1), last);
    assert.equal(result.temperatureK[0], field[g.cellIndex(...first)]);
    assert.equal(result.temperatureK.at(-1), field[g.cellIndex(...last)]);
    for (let row = 0; row < rows; row++) {
      for (let col = 0; col < columns; col++) {
        const cell = sliceCell(g, plane, layer, col, row);
        assert.equal(result.temperatureK[row * columns + col], field[g.cellIndex(...cell)]);
      }
    }
    result.temperatureK.fill(0);
    assert.ok(field[g.cellIndex(...first)] > 0);
  }
});

test("invalid slice coordinates and temperature fields fail instead of inventing pixels", () => {
  const simulation = lab();
  const g = simulation.grid;
  const field = simulation.snapshot().temperatureK;
  for (const layer of [-1, 13, 0.5, NaN]) {
    assert.throws(() => extractTemperatureSlice(g, field, "xy", layer), /bounds/);
  }
  assert.throws(() => extractTemperatureSlice(g, field, "bad", 0), /plane/);
  assert.throws(() => extractTemperatureSlice(g, new Float64Array(1), "xy", 0), /snapshot/);
  assert.throws(() => sliceCell(g, "xy", 0, 20, 0), /bounds/);
  field[g.cellIndex(0, 14, 0)] = NaN;
  assert.throws(() => extractTemperatureSlice(g, field, "xy", 0), /Invalid temperature/);
});

test("color mapping is fixed and only saturates presentation colors", () => {
  assert.deepEqual(temperatureColor(283.15, 283.15, 303.15), [42, 91, 166]);
  assert.deepEqual(temperatureColor(293.15, 283.15, 303.15), [238, 236, 220]);
  assert.deepEqual(temperatureColor(303.15, 283.15, 303.15), [180, 51, 35]);
  assert.deepEqual(temperatureColor(250, 283.15, 303.15), [42, 91, 166]);
  assert.throws(() => temperatureColor(293.15, 293.15, 293.15), /scale/);
});
