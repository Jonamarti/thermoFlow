import test from "node:test";
import assert from "node:assert/strict";
import { runFineTransientVelocityPilot } from "../../dist/packages/experiments/src/index.js";

test("fine coupled velocity pilot smoke preserves the physical schedule and common support", () => {
  const report = runFineTransientVelocityPilot("smoke");
  assert.equal(report.acceptance, "diagnostic-only");
  assert.equal(report.scheme, "fct-ssprk2");
  assert.equal(report.dtS, 1 / 256);
  assert.deepEqual(report.cellsPerAxis, [4, 8, 16]);
  assert.equal(report.series.length, 1);
  const series = report.series[0];
  assert.equal(series.observationCellsPerAxis, 4);
  assert.deepEqual(series.cellsPerAxis, [4, 8, 16]);
  assert.equal(series.differences.length, 2);
  assert.equal(series.regions.length, 6);
  assert.equal(
    series.regions.reduce((sum, region) => sum + region.count, 0),
    144,
  );
  for (const [i, key] of ["firstRmsMps", "secondRmsMps"].entries()) {
    const squares = series.regions.reduce((sum, row) => sum + row.count * row[key] ** 2, 0);
    assert.ok(Math.abs(Math.sqrt(squares / 240) - series.differences[i].velocityRmsMps) < 1e-15);
  }
  for (const c of report.cases) {
    assert.equal(c.rows.length, 33);
    assert.equal(c.rows.at(-1).steps, 32);
    assert.equal(c.rows.at(-1).elapsedS, 0.125);
    assert.ok(c.rows.at(-1).pressureFaceVisits > 0);
  }
  assert.throws(() => runFineTransientVelocityPilot("unbounded"), RangeError);
});
