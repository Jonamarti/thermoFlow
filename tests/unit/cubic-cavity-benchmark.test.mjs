import test from "node:test";
import assert from "node:assert/strict";
import { runCubicCavityBenchmark } from "../../dist/packages/experiments/src/index.js";

const config = {
  rayleigh: 1000,
  cellsPerAxis: 4,
  stepsPerDiffusionTime: 256,
  durationDiffusionTimes: 1 / 8,
};

test("cubic reference pilot uses similarity scales and does not claim steady validation", (t) => {
  const report = runCubicCavityBenchmark(config);
  const p = report.physical;
  const rayleigh =
    (p.gravityMps2 * p.thermalExpansionPerK * p.deltaTemperatureK * p.lengthM ** 3) /
    (p.viscosityM2S * p.diffusivityM2S);
  assert.ok(Math.abs(rayleigh - 1000) <= 1e-10);
  assert.equal(p.viscosityM2S / p.diffusivityM2S, 0.71);
  assert.equal(p.timeScaleS, 64);
  assert.equal(report.rows.length, 3);
  assert.equal(report.reference.nusselt, 1.07);
  assert.equal(report.reference.table, 3);
  assert.ok(Math.abs(report.rows[0].nusseltCold - 1) <= 1e-10);
  assert.ok(Math.abs(report.rows[0].nusseltHot - 1) <= 1e-10);
  assert.ok(Math.abs(report.rows[0].reconstructedNusseltCold - 1) <= 1e-10);
  assert.ok(Math.abs(report.rows[0].reconstructedNusseltHot - 1) <= 1e-10);
  assert.ok(Number.isFinite(report.final.reconstructedNusseltCold));
  assert.equal(report.rows[0].maxNumericalDiffusivityM2S, 0);
  assert.equal(report.rows[0].numericalInteriorDissipationK2M3S, 0);
  assert.ok(report.final.numericalInteriorDissipationK2M3S > 0);
  assert.ok(report.final.molecularInteriorDissipationK2M3S > 0);
  assert.ok(report.final.numericalToMolecularDissipation > 0);
  assert.equal(
    report.reconstructedNusseltColdRelativeDiscrepancy,
    (report.final.reconstructedNusseltCold - report.reference.nusselt) / report.reference.nusselt,
  );
  assert.equal(report.final.timeStar, 1 / 8);
  assert.equal(report.final.massFlowKgS, 0);
  assert.ok(report.final.uMax > 0);
  assert.ok(report.final.wMax > 0);
  assert.equal(report.approximateSteady, false);
  assert.equal(report.comparisonStatus, "transient-ineligible");
  assert.ok(Math.abs(report.final.relativeEnergyError) <= 1e-10);
  assert.equal(report.requestedSteps, 32);
  t.diagnostic(JSON.stringify({ kind: "cavity-reference-pilot", ...report.final }));
  assert.deepEqual(runCubicCavityBenchmark(config), report);
});

test("cavity runner rejects unsupported geometry, Rayleigh and work budgets", () => {
  for (const patch of [
    { rayleigh: 0 },
    { cellsPerAxis: 2 },
    { stepsPerDiffusionTime: 300 },
    { durationDiffusionTimes: 0.1 },
    { cellsPerAxis: 16, stepsPerDiffusionTime: 8192, durationDiffusionTimes: 2 },
  ]) {
    assert.throws(() => runCubicCavityBenchmark({ ...config, ...patch }), RangeError);
  }
});
