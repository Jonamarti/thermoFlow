import test from "node:test";
import assert from "node:assert/strict";
import { runFixedMultiApertureFineTemporalPilot } from "../../dist/packages/experiments/src/index.js";

test("fourth-mesh paired time sensitivity uses six cases and matched physical support", () => {
  const result = runFixedMultiApertureFineTemporalPilot("smoke");
  assert.equal(result.cases.length, 6);
  assert.equal(result.comparisons.length, 11);
  assert.equal(result.durationS, 1 / 256);
  const meshes = [0.25, 0.125, 0.0625];
  const steps = [1 / 256, 1 / 512];
  assert.deepEqual(
    result.cases.map((c) => [c.h, c.dt]),
    meshes.flatMap((h) => steps.map((dt) => [h, dt])),
  );
  for (const c of result.cases) {
    assert.equal(c.apertureAreaM2, 0.5);
    assert.equal(c.steps, result.durationS / c.dt);
    assert.equal(c.rows.at(-1).work.accepted, c.steps);
    assert.equal(c.rows.at(-1).work.attempts, c.steps);
    assert.ok(c.maxDivergencePerS < 1e-10);
    assert.deepEqual(
      c.rows.map((r) => r.elapsedS),
      [0, 1 / 256],
    );
  }
  for (const pair of result.comparisons) {
    assert.equal(pair.rows[0].temperatureRmsK, 0);
    assert.equal(pair.rows[0].velocityRmsMps, 0);
    assert.ok(Number.isFinite(pair.rows[1].temperatureRmsK));
    assert.ok(Number.isFinite(pair.rows[1].velocityRmsMps));
    assert.equal(pair.rows[1].regions.length, 2);
    if (pair.kind === "time") {
      assert.equal(pair.a.h, pair.b.h);
      assert.notEqual(pair.a.dt, pair.b.dt);
    } else {
      assert.notEqual(pair.a.h, pair.b.h);
      assert.equal(pair.a.dt, pair.b.dt);
    }
  }
  assert.deepEqual(
    result.comparisons.filter((c) => c.kind === "time").map((c) => c.supportH),
    [0.25, 0.25, 0.25, 0.125, 0.0625],
  );
  for (const row of result.spatialRatios) {
    assert.equal(row.rows[0].temperatureRatio, null);
    assert.equal(row.rows[0].velocityRatio, null);
  }
  assert.equal(result.temporalToSpatialRatios.length, 2);
  for (const pair of result.temporalToSpatialRatios) {
    assert.equal(pair.rows[0].temperatureRatio, null);
    assert.equal(pair.rows[0].velocityRatio, null);
    const spatial = result.comparisons.find(
      (c) =>
        c.kind === "space" &&
        c.supportH === pair.supportH &&
        c.a.h === pair.aH &&
        c.b.h === pair.bH &&
        c.a.dt === steps[1],
    );
    const temporal = result.comparisons.filter(
      (c) =>
        c.kind === "time" && c.supportH === pair.supportH && [pair.aH, pair.bH].includes(c.a.h),
    );
    assert.equal(temporal.length, 2);
    for (const [key, rms] of [
      ["temperatureRatio", "temperatureRmsK"],
      ["velocityRatio", "velocityRmsMps"],
    ]) {
      const denominator = spatial.rows[1][rms];
      const numerator = Math.max(...temporal.map((c) => c.rows[1][rms]));
      assert.equal(pair.rows[1][key], denominator === 0 ? null : numerator / denominator);
    }
  }
  assert.throws(() => runFixedMultiApertureFineTemporalPilot("other"), /Unknown/);
});
