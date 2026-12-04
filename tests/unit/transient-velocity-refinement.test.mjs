import test from "node:test";
import assert from "node:assert/strict";
import { runTransientVelocityRefinement } from "../../dist/packages/experiments/src/index.js";

test("transient velocity diagnostic preserves the original nonmonotone spatial result", () => {
  const report = runTransientVelocityRefinement("baseline");
  assert.equal(report.acceptance, "diagnostic-only");
  assert.equal(report.families.length, 1);
  assert.deepEqual(report.temporalChanges, []);
  const family = report.families[0];
  assert.equal(family.scheme, "donor-cell");
  assert.equal(family.viscosityM2S, 0.01);
  assert.equal(family.dtS, 1 / 64);
  assert.deepEqual(family.differences, [
    { temperatureRmsK: 0.0011630472880802295, velocityRmsMps: 0.00006312978511410621 },
    { temperatureRmsK: 0.0003744464050744557, velocityRmsMps: 0.00016832365755331045 },
  ]);
  assert.equal(family.velocityRatio, 0.3750499842490182);
  assert.equal(family.regions.length, 6);
  for (const axis of ["x", "y", "z"]) {
    const rows = family.regions.filter((row) => row.axis === axis);
    assert.equal(rows.find((row) => row.region === "wall-adjacent").count, 44);
    assert.equal(rows.find((row) => row.region === "interior").count, 4);
  }
  for (const [i, key] of ["firstRmsMps", "secondRmsMps"].entries()) {
    const squares = family.regions.reduce((sum, row) => sum + row.count * row[key] ** 2, 0);
    const allFaceRms = Math.sqrt(squares / 240);
    assert.ok(Math.abs(allFaceRms - family.differences[i].velocityRmsMps) < 1e-15);
  }
  for (const row of family.regions) {
    assert.ok(row.differenceCosine === null || Math.abs(row.differenceCosine) <= 1 + 1e-12);
  }
  assert.throws(() => runTransientVelocityRefinement("unbounded"), RangeError);
});
