import test from "node:test";
import assert from "node:assert/strict";
import { getTemplate } from "../../dist/packages/templates/src/index.js";
import {
  createSealedConvectionCosineCase,
  createSealedDiffusionCosineCase,
} from "../../dist/packages/simulation/src/index.js";
import {
  arrowDelta,
  cellVelocity,
  flowSlice,
  maxDisplaySpeed,
} from "../../dist/apps/web/src/flow-slice.js";

const template = getTemplate("sealed-room-v1");
const scenario = {
  ...template.scenario,
  mesh: { cellSizeM: 0.7 },
  time: { durationS: 10, maxStepS: 0.0625 },
};
const options = {
  conductivityWmK: 8.616,
  viscosityM2S: 0.01,
  referenceTemperatureK: 293.15,
  thermalExpansionPerK: 1 / 293.15,
  gravityMps2: 9.81,
};

function simulation(axis = "x", amplitude = 5, gravityMps2 = 9.81) {
  return createSealedConvectionCosineCase(
    template.building,
    scenario,
    { ...options, gravityMps2 },
    axis,
    amplitude,
  );
}

test("MAC display samples average adjacent faces and preserve all three slice orientations", () => {
  const s = simulation();
  const g = s.grid;
  s.advanceTo(0.25);
  const field = s.snapshot().velocity;
  const cell = [2, 1, 1];
  const expected = [
    (field.x[g.faceIndex("x", 2, 1, 1)] + field.x[g.faceIndex("x", 3, 1, 1)]) / 2,
    (field.y[g.faceIndex("y", 2, 1, 1)] + field.y[g.faceIndex("y", 2, 2, 1)]) / 2,
    (field.z[g.faceIndex("z", 2, 1, 1)] + field.z[g.faceIndex("z", 2, 1, 2)]) / 2,
  ];
  assert.deepEqual(cellVelocity(g, field, cell), expected);
  const xz = flowSlice(g, field, "xz", 1);
  const xy = flowSlice(g, field, "xy", 1);
  const yz = flowSlice(g, field, "yz", 2);
  assert.equal(xz[0].index, g.cellIndex(0, 1, 3));
  assert.equal(xy[0].index, g.cellIndex(0, 4, 1));
  assert.equal(yz[0].index, g.cellIndex(2, 0, 3));
  assert.deepEqual(xz[2 * 6 + 2].velocity, expected);
  assert.equal(xz[2 * 6 + 2].speedMps, Math.hypot(...expected));
  assert.ok(maxDisplaySpeed(g, field) > 0);
  xz[2 * 6 + 2].velocity.fill(100);
  assert.deepEqual(cellVelocity(g, s.snapshot().velocity, cell), expected);
  assert.throws(() => flowSlice(g, field, "xy", 4), /bounds/);
});

test("arrow directions, lengths and rest suppression are presentation-only", () => {
  assert.deepEqual(arrowDelta([1, 0, 0], "xz", 2, 1), [0.5, -0]);
  assert.deepEqual(arrowDelta([0, 0, 1], "xz", 2, 1), [0, -0.5]);
  assert.deepEqual(arrowDelta([0, -2, 0], "xy", 1, 1), [0, 1]);
  assert.deepEqual(arrowDelta([0, 1, 0], "yz", 2, 1), [0.5, -0]);
  assert.equal(arrowDelta([0, 1, 0], "xz", 1, 1), null);
  assert.equal(arrowDelta([0, 0, 1e-11], "xz", 1, 1), null);
  assert.throws(() => arrowDelta([1, 0, 0], "xz", 0, 1), /scale/);
});

test("convection cosine case shares initial averages and gravity-off matches diffusion", () => {
  const coupled = simulation("x", 5, 0);
  const diffusion = createSealedDiffusionCosineCase(
    template.building,
    scenario,
    options.conductivityWmK,
    "x",
    5,
  );
  assert.deepEqual(coupled.snapshot().temperatureK, diffusion.snapshot().temperatureK);
  coupled.advanceTo(0.25);
  diffusion.advanceTo(0.25);
  assert.deepEqual(coupled.snapshot().temperatureK, diffusion.snapshot().temperatureK);
  assert.equal(maxDisplaySpeed(coupled.grid, coupled.snapshot().velocity), 0);
  const stable = simulation("z", -5);
  const initial = stable.snapshot().temperatureK;
  assert.ok(initial[stable.grid.cellIndex(0, 0, 0)] < initial[stable.grid.cellIndex(0, 0, 3)]);
  stable.advanceTo(0.25);
  assert.ok(maxDisplaySpeed(stable.grid, stable.snapshot().velocity) <= 1e-10);
  assert.throws(() => simulation("z", -300), /amplitude/);
});
