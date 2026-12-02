import test from "node:test";
import assert from "node:assert/strict";
import { runConvectionBenchmark } from "../../dist/packages/experiments/src/index.js";

test(
  "sealed convection benchmark verifies initial projection and temporal convergence, reports spatial limitations",
  { timeout: 90000 },
  () => {
    const report = runConvectionBenchmark();
    const { metrics } = report;
    assert.equal(report.schemaVersion, 1);
    assert.equal(metrics.cases, 15);
    assert.equal(metrics.samples, metrics.totalSubsteps + metrics.cases);
    assert.ok(metrics.maxAbsRelativeEnergyError <= 1e-10);
    assert.ok(metrics.maxDivergencePerS <= 5e-11);
    assert.ok(metrics.maxDualDivergencePerS <= 1e-10);
    assert.ok(metrics.maxCourant <= 1);
    assert.deepEqual(metrics.initialProjection.cellsPerAxis, [4, 8, 16]);
    for (const ratio of metrics.initialProjection.accelerationRatios) {
      assert.ok(ratio >= 3.5 && ratio <= 4.5);
    }
    for (const ratio of [
      ...metrics.temporal.temperatureRatios,
      ...metrics.temporal.velocityRatios,
    ]) {
      assert.ok(ratio >= 1.8 && ratio <= 2.2);
    }
    assert.equal(metrics.spatialTransient.acceptance, "diagnostic-only");
    assert.ok(Number.isFinite(metrics.spatialTransient.spatialVelocityRatio));
    const room = report.cases.find((c) => c.plan.id === "reference-room");
    assert.deepEqual(room.plan.shape, [20, 15, 13]);
    assert.equal(room.rows.at(-1).cells, 3900);
    assert.equal(room.rows.at(-1).elapsedS, 0.125);
    assert.ok(room.rows.at(-1).warmRiseMps > 0);
    assert.ok(room.rows.at(-1).coldDescentMps < 0);
  },
);
