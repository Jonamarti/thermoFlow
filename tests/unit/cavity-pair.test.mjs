import test from "node:test";
import assert from "node:assert/strict";
import { runCubicCavityBenchmark } from "../../dist/packages/experiments/src/index.js";
import { compareCavityPair } from "../../scripts/compare-cavity-pair.mjs";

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
const donor = { ...runCubicCavityBenchmark(config), ...provenance };
const fct = {
  ...runCubicCavityBenchmark({ ...config, thermalAdvectionScheme: "fct-ssprk2" }),
  ...provenance,
};

test("matched real transient cavity pair preserves observables without steady claims", () => {
  const summary = compareCavityPair(donor, fct);
  assert.equal(summary.matchedSteps, 32);
  assert.equal(summary.comparisonStatus, "paired-fixed-time-only");
  assert.equal(summary.observedWallTimeRatio, 1);
  assert.equal(summary.donorMassFlowKgS, 0);
  assert.equal(summary.fctMassFlowKgS, 0);
  assert.equal(summary.observables.nusseltCold.donor, donor.final.nusseltCold);
  assert.equal(summary.observables.nusseltCold.fct, fct.final.nusseltCold);
  assert.equal(
    summary.observables.nusseltCold.difference,
    fct.final.nusseltCold - donor.final.nusseltCold,
  );
  for (const value of Object.values(summary.observables)) {
    assert.equal(value.donorReferenceError, null);
    assert.equal(value.fctReferenceError, null);
    assert.equal(value.absoluteErrorChange, null);
  }
  assert.ok(summary.fctLastLimitedFaces >= 0);
});

test("pair rejects mismatched configuration, provenance, reference and sample clock", () => {
  for (const patch of [
    { config: { ...fct.config, rayleigh: 10000 } },
    { physical: { ...fct.physical, gravityMps2: 99 } },
    { sha: "different" },
    { reference: { ...fct.reference, nusselt: 2 } },
    { rows: fct.rows.slice(1) },
    { requestedSteps: fct.requestedSteps + 1 },
    { extraAcceptedSteps: 1 },
    { wallSeconds: 0 },
  ]) {
    assert.throws(() => compareCavityPair(donor, { ...fct, ...patch }), /Unmatched cavity pair/);
  }
  assert.throws(() => compareCavityPair(fct, donor), /schemes/);
});

test("full-horizon eligible pair reports signed reference errors and absolute error changes", () => {
  const steadyConfig = { ...config, durationDiffusionTimes: 1 };
  const a = { ...runCubicCavityBenchmark(steadyConfig), ...provenance };
  const b = {
    ...runCubicCavityBenchmark({ ...steadyConfig, thermalAdvectionScheme: "fct-ssprk2" }),
    ...provenance,
  };
  const summary = compareCavityPair(a, b);
  assert.equal(summary.comparisonStatus, "paired-steady-screening-only");
  for (const [key, value] of Object.entries(summary.observables)) {
    assert.equal(value.donorReferenceError, a.relativeDiscrepancies[key]);
    assert.equal(value.fctReferenceError, b.relativeDiscrepancies[key]);
    assert.equal(
      value.absoluteErrorChange,
      Math.abs(b.relativeDiscrepancies[key]) - Math.abs(a.relativeDiscrepancies[key]),
    );
  }
  const ineligible = compareCavityPair(a, { ...b, approximateSteady: false });
  assert.equal(ineligible.comparisonStatus, "paired-fixed-time-only");
  assert.equal(ineligible.observables.nusseltCold.absoluteErrorChange, null);
});
