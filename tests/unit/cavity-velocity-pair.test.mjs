import test from "node:test";
import assert from "node:assert/strict";
import { runCubicCavityBenchmark } from "../../dist/packages/experiments/src/index.js";
import { compareCavityPair } from "../../scripts/compare-cavity-pair.mjs";
import { compareCavityVelocityPair } from "../../scripts/compare-cavity-velocity-pair.mjs";

const config = {
  rayleigh: 1000,
  cellsPerAxis: 4,
  stepsPerDiffusionTime: 256,
  durationDiffusionTimes: 1 / 8,
};
const provenance = {
  sha: "local",
  node: process.version,
  host: { platform: process.platform, arch: process.arch, cpu: "test" },
  wallSeconds: 1,
};
const donor = { ...runCubicCavityBenchmark(config, true), ...provenance };
const fct = {
  ...runCubicCavityBenchmark({ ...config, thermalAdvectionScheme: "fct-ssprk2" }, true),
  ...provenance,
};

test("matched velocity diagnostics preserve native pair results and separate sampling uplift", () => {
  const { velocityDiagnostics, ...pair } = compareCavityVelocityPair(donor, fct);
  assert.deepEqual(pair, compareCavityPair(donor, fct));
  assert.equal(pair.comparisonStatus, "paired-fixed-time-only");
  for (const [report, d] of [
    [donor, velocityDiagnostics.donor],
    [fct, velocityDiagnostics.fct],
  ]) {
    assert.equal(d.interpretation, "isolated-frozen-snapshot");
    assert.equal(d.peakInterpretation, "local-line-sampling-sensitivity");
    assert.equal(d.components.y.nativeVelocityStar, report.final.vMax);
    assert.ok(d.components.y.samplingUpliftFraction > 0);
    assert.equal(
      d.components.y.samplingUpliftFraction,
      (d.components.y.bestLineVelocityStar - report.final.vMax) / report.final.vMax,
    );
    assert.equal(
      d.totalNumericalToViscousDissipation,
      report.finalVelocityDiagnostics.dissipation.totalNumericalToViscousDissipation,
    );
  }
});

test("velocity pair rejects missing diagnostics, inconsistent clocks and changed native peaks", () => {
  assert.throws(
    () => compareCavityVelocityPair(donor, { ...fct, finalVelocityDiagnostics: undefined }),
    /diagnostic clock or screening/,
  );
  const badClock = structuredClone(fct);
  badClock.finalVelocityDiagnostics.elapsedS += 1;
  assert.throws(() => compareCavityVelocityPair(donor, badClock), /diagnostic clock or screening/);
  const badPeak = structuredClone(fct);
  badPeak.finalVelocityDiagnostics.peaks.y.native.valueMps *= 2;
  assert.throws(() => compareCavityVelocityPair(donor, badPeak), /native\/line peak/);
  const badRatio = structuredClone(fct);
  badRatio.finalVelocityDiagnostics.dissipation.numericalToViscousDissipation[1] = -1;
  assert.throws(() => compareCavityVelocityPair(donor, badRatio), /dissipation ratio/);
});
