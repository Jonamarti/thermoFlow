import test from "node:test";
import assert from "node:assert/strict";
import { runFastTemporalVelocitySensitivity } from "../../dist/packages/experiments/src/index.js";

test("paired temporal sensitivity uses matched steps and common spatial supports", () => {
  const events = [];
  const report = runFastTemporalVelocitySensitivity("smoke", (event) => events.push(event));
  assert.equal(report.acceptance, "diagnostic-only");
  assert.deepEqual(report.cellsPerAxis, [4, 8, 16]);
  assert.equal(report.durationS, 1 / 128);
  assert.equal(report.coarseDtS, 1 / 512);
  assert.equal(report.fineDtS, 1 / 1024);
  assert.equal(report.coarseSteps, 4);
  assert.equal(report.fineSteps, 8);
  assert.equal(report.metrics.requestedSteps, 36);
  assert.equal(report.metrics.acceptedSteps, 36);
  assert.equal(report.cases.length, 6);
  assert.equal(report.temporalChanges.length, 6);
  assert.equal(report.spatialChanges.length, 2);
  assert.equal(report.spatialSeries.length, 2);
  assert.equal(events.length, 42);
  for (const c of report.cases) {
    const final = c.rows.at(-1);
    const n = c.plan.shape[0];
    const units = 15 * n + n ** 3 + 2 * n ** 3 * (3 * Math.log2(2 * n) + 15);
    assert.equal(c.plan.options.pressureMethod, "separable-fft");
    assert.equal(final.elapsedS, report.durationS);
    assert.equal(c.rows.length, c.plan.steps + 1);
    assert.equal(final.steps, c.plan.steps);
    assert.equal(final.pressureIterations, 0);
    assert.equal(final.pressureFftWorkUnits, c.plan.steps * units);
    assert.equal(final.pressureTransformTerms, undefined);
  }
  for (const c of report.spatialChanges) {
    assert.deepEqual(c.cellsPerAxis, [8, 16]);
    const temporal = report.temporalChanges.find(
      (t) => t.cellsPerAxis === 16 && t.observationCellsPerAxis === c.observationCellsPerAxis,
    );
    assert.equal(temporal.velocityRmsMps, c.highTemporal.velocityRmsMps);
    assert.equal(temporal.temperatureRmsK, c.highTemporal.temperatureRmsK);
    assert.equal(
      c.highTemporalToCoarseSpatialVelocityRatio,
      c.highTemporal.velocityRmsMps / c.coarseSpatial.velocityRmsMps,
    );
    assert.equal(
      c.fineToCoarseSpatialTemperatureRatio,
      c.fineSpatial.temperatureRmsK / c.coarseSpatial.temperatureRmsK,
    );
  }
  assert.throws(() => runFastTemporalVelocitySensitivity("unbounded"), RangeError);
});
