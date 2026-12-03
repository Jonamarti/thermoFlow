import test from "node:test";
import assert from "node:assert/strict";
import { runThermalBoundaryBenchmark } from "../../dist/packages/experiments/src/index.js";

test("sealed thermal experiments verify heat transfer and record stratification diagnostics", () => {
  const report = runThermalBoundaryBenchmark();
  const { metrics } = report;
  assert.equal(report.schemaVersion, 1);
  assert.equal(metrics.cases, 7);
  assert.equal(metrics.totalSubsteps, 288);
  assert.equal(metrics.samples, 295);
  assert.ok(metrics.maxAbsEnergyErrorJ <= 1e-6);
  assert.ok(metrics.maxAbsRelativeEnergyError <= 1e-10);
  assert.ok(metrics.maxDivergencePerS <= 5e-11);
  assert.ok(metrics.maxDualDivergencePerS <= 1e-10);
  assert.ok(metrics.maxCourant <= 1);
  assert.equal(metrics.verticalComparison, "diagnostic-only");
  const final = (id) => report.cases.find((c) => c.plan.id === id).rows.at(-1);
  assert.ok(Math.abs(final("prescribed-flux").netEnergyJ - 960) <= 1e-8);
  assert.ok(final("robin-one-cell").netEnergyJ < 0);
  assert.equal(final("lateral-gravity-off").maxComponentMps, 0);
  assert.ok(final("lateral-buoyant").warmRiseMps > 0);
  assert.ok(final("lateral-buoyant").coldDescentMps < 0);
  assert.equal(final("vertical-stable").elapsedS, 4);
  assert.equal(final("vertical-unstable").elapsedS, 4);
});
