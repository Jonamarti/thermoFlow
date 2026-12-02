import test from "node:test";
import assert from "node:assert/strict";
import { createSealedMacGrid } from "../../dist/packages/mesh/src/index.js";
import {
  createSealedDiffusion,
  DRY_AIR_CV_J_KG_K,
  DRY_AIR_DENSITY_KG_M3,
  sealedState,
} from "../../dist/packages/physics/src/index.js";
import {
  SealedDiffusionSimulation,
  MAX_ADVANCE_SUBSTEPS,
  MAX_ADVANCE_CELL_UPDATES,
} from "../../dist/packages/simulation/src/index.js";
import { getTemplate } from "../../dist/packages/templates/src/index.js";

const template = getTemplate("sealed-room-v1");
const conductivity = DRY_AIR_CV_J_KG_K * DRY_AIR_DENSITY_KG_M3 * 0.01;
const scenario = (h = 1, durationS = 10, maxStepS = 1) => ({
  ...template.scenario,
  mesh: { cellSizeM: h },
  time: { durationS, maxStepS },
});

function make(s = scenario(), k = conductivity, initial) {
  return new SealedDiffusionSimulation(template.building, s, k, initial);
}

function near(a, b, tolerance = 1e-10) {
  assert.ok(Math.abs(a - b) <= tolerance, a + " != " + b);
}

function nonuniform(s) {
  const g = createSealedMacGrid(template.building, s);
  return Float64Array.from({ length: g.cellCount }, (_, i) => 280 + ((i * 13) % 40));
}

test("default field conserves sealed temperature and independent reference energy", () => {
  const sim = make();
  const initial = sim.snapshot();
  assert.ok(initial.temperatureK.every((t) => t === 293.15));
  near(initial.internalEnergyJ / sealedState(293.15, 31.2).internalEnergyJ, 1, 1e-12);
  sim.advanceTo(10);
  const end = sim.snapshot();
  assert.equal(end.elapsedS, 10);
  assert.equal(end.substeps, 10);
  assert.equal(end.lastStepS, 1);
  assert.equal(end.energyErrorJ, 0);
  assert.equal(end.boundaryThermalPowerW, 0);
  assert.deepEqual(end.temperatureK, initial.temperatureK);
});

test("configured step bound partitions one interval into equal Euler steps", () => {
  const s = scenario(1, 10, 0.3);
  const initial = nonuniform(s);
  const sim = make(s, conductivity, initial);
  const operator = createSealedDiffusion(sim.grid, conductivity);
  assert.ok(operator.maxStableStepS > 0.3);
  sim.advanceTo(1);
  const actual = sim.snapshot();
  assert.equal(actual.substeps, 4);
  assert.equal(actual.lastStepS, 0.25);
  assert.equal(actual.effectiveMaxStepS, 0.3);
  let expected = initial;
  for (let i = 0; i < 4; i++) expected = operator.step(expected, 0.25).temperatureK;
  assert.deepEqual(actual.temperatureK, expected);
  assert.ok(Math.abs(actual.relativeEnergyError) <= 1e-12);
});

test("diffusion stability bound takes precedence over requested step", () => {
  const s = scenario(0.5, 10, 10);
  const initial = nonuniform(s);
  const sim = make(s, conductivity * 100, initial);
  const operator = createSealedDiffusion(sim.grid, conductivity * 100);
  const stable = operator.maxStableStepS;
  assert.ok(stable < 10);
  const target = 2.5 * stable;
  sim.advanceTo(target);
  const snap = sim.snapshot();
  assert.equal(snap.elapsedS, target);
  assert.equal(snap.substeps, 3);
  assert.equal(snap.effectiveMaxStepS, stable);
  assert.ok(snap.lastStepS <= stable);
  let expected = initial;
  for (let i = 0; i < 3; i++) expected = operator.step(expected, target / 3).temperatureK;
  assert.deepEqual(snap.temperatureK, expected);
});

test("absolute fractional targets reach the duration exactly and replay deterministically", () => {
  const s = scenario(1, 1, 0.07);
  const initial = nonuniform(s);
  const a = make(s, conductivity, initial);
  const b = make(s, conductivity, initial);
  for (const target of [0.1, 0.3, 0.30000000000000004, 0.8, 1]) {
    a.advanceTo(target);
    b.advanceTo(target);
    assert.equal(a.snapshot().elapsedS, target);
    assert.deepEqual(a.snapshot(), b.snapshot());
    assert.ok(a.snapshot().lastStepS <= 0.07);
  }
  const done = a.snapshot();
  a.advanceTo(1);
  assert.deepEqual(a.snapshot(), done);
});

test("exterior changes do not affect closed diffusion, and reset restores original field", () => {
  const s = scenario();
  const initial = nonuniform(s);
  const a = make(s, conductivity, initial);
  const b = make(s, conductivity, initial);
  a.advanceTo(2);
  b.advanceTo(2);
  a.setExterior(243.15);
  a.advanceTo(5);
  b.advanceTo(5);
  assert.equal(a.snapshot().exteriorK, 243.15);
  assert.deepEqual(a.snapshot().temperatureK, b.snapshot().temperatureK);
  assert.ok(Math.abs(a.snapshot().relativeEnergyError) <= 1e-12);
  a.reset();
  const reset = a.snapshot();
  assert.equal(reset.elapsedS, 0);
  assert.equal(reset.substeps, 0);
  assert.equal(reset.lastAdvanceSubsteps, 0);
  assert.equal(reset.lastStepS, 0);
  assert.equal(reset.maxUsedStepS, 0);
  assert.equal(reset.energyErrorJ, 0);
  assert.equal(reset.maxAbsStepRelativeEnergyError, 0);
  assert.equal(reset.exteriorK, 243.15);
  assert.deepEqual(reset.temperatureK, initial);
});

test("caller-owned inputs and snapshots cannot mutate the simulation", () => {
  const s = scenario();
  const input = nonuniform(s);
  const expected = new Float64Array(input);
  const sim = make(s, conductivity, input);
  input.fill(1);
  const first = sim.snapshot();
  assert.ok(Object.isFrozen(first) && Object.isFrozen(sim.grid));
  first.temperatureK.fill(2);
  assert.deepEqual(sim.snapshot().temperatureK, expected);
  sim.advanceTo(2);
  const after = sim.snapshot();
  const saved = new Float64Array(after.temperatureK);
  after.temperatureK.fill(3);
  assert.deepEqual(sim.snapshot().temperatureK, saved);
  sim.reset();
  assert.deepEqual(sim.snapshot().temperatureK, expected);
});

test("invalid targets, inputs and exterior fail without changing committed state", () => {
  const sim = make();
  sim.advanceTo(2);
  const before = sim.snapshot();
  for (const target of [-1, 1, 10.1, Infinity, NaN]) {
    assert.throws(() => sim.advanceTo(target));
    assert.deepEqual(sim.snapshot(), before);
  }
  for (const exterior of [0, -1, Infinity, NaN]) {
    assert.throws(() => sim.setExterior(exterior));
    assert.deepEqual(sim.snapshot(), before);
  }
  assert.throws(() => make(scenario(), conductivity, new Float32Array(sim.grid.cellCount)));
  assert.throws(() => make(scenario(), conductivity, new Float64Array(1)));
  assert.throws(() => make(scenario(), -1));
  const open = getTemplate("kitchen-v1");
  assert.throws(() => new SealedDiffusionSimulation(open.building, open.scenario, conductivity));
});

test("resource guards reject oversized advances before changing state", () => {
  const small = make(scenario(10, 1, 1 / (MAX_ADVANCE_SUBSTEPS + 1)), 0);
  const before = small.snapshot();
  assert.throws(() => small.advanceTo(1), /budget/);
  assert.deepEqual(small.snapshot(), before);
  const large = make(scenario(0.1, 10, 0.1), 0);
  assert.ok(large.grid.cellCount * 100 > MAX_ADVANCE_CELL_UPDATES);
  const previous = large.snapshot();
  assert.throws(() => large.advanceTo(10), /budget/);
  assert.deepEqual(large.snapshot(), previous);
  large.advanceTo(0.1);
  assert.equal(large.snapshot().substeps, 1);
});

test("disabled diffusion uses configured clock and serializable unconstrained metadata", () => {
  const s = scenario(1, 1, 0.2);
  const initial = nonuniform(s);
  const sim = make(s, 0, initial);
  sim.advanceTo(1);
  const end = sim.snapshot();
  assert.equal(end.maxStableStepS, null);
  assert.equal(end.effectiveMaxStepS, 0.2);
  assert.equal(end.substeps, 5);
  assert.equal(end.energyErrorJ, 0);
  assert.deepEqual(end.temperatureK, initial);
});
