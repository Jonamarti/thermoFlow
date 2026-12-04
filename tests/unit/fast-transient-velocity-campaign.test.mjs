import test from "node:test";
import assert from "node:assert/strict";
import { runFastTransientVelocityCampaign } from "../../dist/packages/experiments/src/index.js";

test("fast campaign smoke matches the dense control and preserves all fixed-step checks", () => {
  const events = [];
  const report = runFastTransientVelocityCampaign("smoke", (event) => events.push(event));
  assert.equal(report.acceptance, "diagnostic-only");
  assert.equal(report.pressureMethod, "separable-fft");
  assert.deepEqual(report.cellsPerAxis, [4, 8, 16]);
  assert.equal(report.dtS, 1 / 512);
  assert.equal(report.durationS, 1 / 64);
  assert.equal(report.metrics.acceptedSteps, 32);
  assert.equal(report.metrics.requestedSteps, 32);
  assert.equal(report.matchedPressureMethods.cellsPerAxis, 8);
  assert.ok(report.matchedPressureMethods.temperatureRmsK <= 1e-8);
  assert.ok(report.matchedPressureMethods.velocityRmsMps <= 1e-10);
  assert.equal(report.series.length, 1);
  assert.equal(report.series[0].observationCellsPerAxis, 4);
  assert.equal(report.series[0].regions.length, 6);
  assert.equal(events.length, 36);
  for (const c of report.cases) {
    const n = c.plan.shape[0];
    const final = c.rows.at(-1);
    assert.equal(c.rows.length, 9);
    assert.equal(final.steps, 8);
    assert.equal(final.elapsedS, 1 / 64);
    assert.equal(final.pressureIterations, 0);
    if (c.plan.options.pressureMethod === "separable-fft") {
      const units = 15 * n + n ** 3 + 2 * n ** 3 * (3 * Math.log2(2 * n) + 15);
      assert.equal(final.pressureFftWorkUnits, 8 * units);
      assert.equal(final.pressureTransformTerms, undefined);
    } else {
      assert.equal(c.plan.options.pressureMethod, "separable-dct");
      assert.ok(final.pressureTransformTerms > 0);
      assert.equal(final.pressureFftWorkUnits, undefined);
    }
    const progress = events.filter((event) => event.caseId === c.plan.id);
    assert.deepEqual(
      progress.map((event) => event.completedSteps),
      [0, 1, 2, 3, 4, 5, 6, 7, 8],
    );
  }
  assert.throws(() => runFastTransientVelocityCampaign("unbounded"), RangeError);
});
