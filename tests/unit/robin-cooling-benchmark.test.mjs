import test from "node:test";
import assert from "node:assert/strict";
import { runRobinCoolingBenchmark } from "../../dist/packages/experiments/src/index.js";

test("Robin cooling produces a cold layer and buoyant return flow without leakage", () => {
  for (const scheme of ["donor-cell", "fct-ssprk2"]) {
    const report = runRobinCoolingBenchmark(scheme, "coarse");
    assert.equal(report.comparisonStatus, "fixed-time-only");
    assert.equal(report.configuration.thermalAdvectionScheme, scheme);
    assert.equal(report.cases.length, 2);
    const [control, buoyant] = report.cases;
    assert.equal(control.gravityMps2, 0);
    assert.equal(buoyant.gravityMps2, 9.81);
    assert.deepEqual(control.shape, [6, 5, 4]);
    for (const c of report.cases) {
      assert.equal(c.rows.length, 9);
      assert.equal(c.final.elapsedS, 4);
      assert.equal(c.final.accepted, 64);
      assert.equal(c.final.attempts, 64);
      assert.equal(c.final.massFlowKgS, 0);
      assert.ok(c.final.netEnergyJ < 0);
      assert.ok(c.final.meanTemperatureK < 293.15);
      assert.ok(c.final.nearWallMeanK < c.final.farWallMeanK);
      assert.ok(Math.abs(c.final.relativeEnergyError) <= 1e-10);
    }
    assert.ok(control.final.maxComponentMps <= 1e-10);
    assert.ok(control.final.referenceTemperatureErrorK <= 1e-8);
    assert.ok(Math.abs(control.final.referenceHeatErrorJ) <= 1e-6);
    assert.ok(buoyant.final.coldDescentMps < -1e-10);
    assert.ok(buoyant.final.warmRiseMps > 1e-10);
    assert.equal(buoyant.final.referenceTemperatureErrorK, null);
    assert.equal(buoyant.final.referenceHeatErrorJ, null);
    assert.deepEqual(runRobinCoolingBenchmark(scheme, "coarse"), report);
  }
});

test("Robin cooling rejects unbounded or unsupported experiment selectors", () => {
  assert.throws(() => runRobinCoolingBenchmark("unknown", "coarse"), RangeError);
  assert.throws(() => runRobinCoolingBenchmark("donor-cell", "unbounded"), RangeError);
  assert.throws(() => runRobinCoolingBenchmark(null, "coarse"), RangeError);
});
