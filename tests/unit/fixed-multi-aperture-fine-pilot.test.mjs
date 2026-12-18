import test from "node:test";
import assert from "node:assert/strict";
import { runFixedMultiApertureFinePilot } from "../../dist/packages/experiments/src/index.js";

test("fourth aligned mesh pilot preserves physical clocks and opening geometry", () => {
  const result = runFixedMultiApertureFinePilot("smoke");
  assert.deepEqual(
    result.cases.map((c) => c.h),
    [0.25, 0.125, 0.0625],
  );
  assert.deepEqual(
    result.cases.map((c) => c.cellCount),
    [256, 2048, 16384],
  );
  assert.deepEqual(
    result.cases.map((c) => c.apertureFaces),
    [8, 32, 128],
  );
  assert.equal(result.durationS, 1 / 256);
  for (const c of result.cases) {
    assert.equal(c.apertureAreaM2, 0.5);
    assert.equal(c.dt, 1 / 256);
    assert.equal(c.steps, 1);
    assert.equal(c.rows.at(-1).work.accepted, 1);
    assert.equal(c.rows.at(-1).work.attempts, 1);
    assert.ok(c.maxDivergencePerS < 1e-10);
  }
  assert.deepEqual(
    result.comparisons.map((c) => c.supportH),
    [0.25, 0.25, 0.125],
  );
  for (const c of result.comparisons) {
    assert.equal(c.rows[0].temperatureRmsK, 0);
    assert.equal(c.rows[0].velocityRmsMps, 0);
    assert.ok(c.rows.at(-1).temperatureRmsK > 0);
    assert.ok(c.rows.at(-1).velocityRmsMps > 0);
    assert.equal(c.rows.at(-1).regions.length, 2);
  }
  assert.equal(result.spatialRatios[0].temperatureRatio, null);
  assert.equal(result.spatialRatios[0].velocityRatio, null);
  assert.ok(Number.isFinite(result.spatialRatios.at(-1).temperatureRatio));
  assert.ok(Number.isFinite(result.spatialRatios.at(-1).velocityRatio));
  assert.throws(() => runFixedMultiApertureFinePilot("other"), /Unknown/);
});
