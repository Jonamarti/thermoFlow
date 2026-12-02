import test from "node:test";
import assert from "node:assert/strict";
import { parseExperimentConfig } from "../../scripts/experiment-config.mjs";

test("default experiment preserves the original 125 samples", () => {
  const c = parseExperimentConfig();
  assert.equal((c.hours + 1) * c.exteriorsC.length, 125);
  assert.deepEqual(c.exteriorsC, [-30, 0, 5, 20, 50]);
  assert.equal(c.initialC, 20);
  assert.equal(c.advances, 120);
});
test("custom experiment supports fractional temperatures and smaller steps", () => {
  const c = parseExperimentConfig({
    EXPERIMENT_HOURS: "2",
    EXPERIMENT_STEP_S: "60",
    EXPERIMENT_INITIAL_C: "22.5",
    EXPERIMENT_EXTERIORS_C: "-5.5,35",
  });
  assert.equal(c.advances, 240);
  assert.deepEqual(c.exteriorsC, [-5.5, 35]);
  assert.equal(c.initialC, 22.5);
  assert.ok(Object.isFrozen(c.exteriorsC));
});
test("invalid or unbounded experiment configurations are rejected", () => {
  for (const env of [
    { EXPERIMENT_HOURS: "0" },
    { EXPERIMENT_HOURS: "NaN" },
    { EXPERIMENT_HOURS: "169" },
    { EXPERIMENT_STEP_S: "7" },
    { EXPERIMENT_STEP_S: "0" },
    { EXPERIMENT_INITIAL_C: "51" },
    { EXPERIMENT_EXTERIORS_C: "" },
    { EXPERIMENT_EXTERIORS_C: "1,1" },
    { EXPERIMENT_EXTERIORS_C: "1,Infinity" },
    { EXPERIMENT_EXTERIORS_C: "1,,2" },
    { EXPERIMENT_HOURS: "168", EXPERIMENT_STEP_S: "1" },
  ])
    assert.throws(() => parseExperimentConfig(env), RangeError);
});
