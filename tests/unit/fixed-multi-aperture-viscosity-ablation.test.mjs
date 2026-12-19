import test from "node:test";
import assert from "node:assert/strict";
import { runFixedMultiApertureViscosityAblation } from "../../dist/packages/experiments/src/index.js";

test("viscosity ablation smoke changes only the coefficient on a matched clock and geometry", () => {
  const result = runFixedMultiApertureViscosityAblation("smoke");
  assert.deepEqual(
    result.arms.map((arm) => arm.viscosityM2S),
    [0.05, 0.025, 0],
  );
  assert.equal(result.dt, 1 / 256);
  for (const { cases } of result.arms) {
    assert.equal(cases.length, 1);
    const c = cases[0];
    assert.deepEqual([c.h, c.steps, c.apertureAreaM2], [0.25, 1, 0.5]);
    assert.equal(c.rows.at(-1).elapsedS, result.dt);
    assert.deepEqual(
      c.rows.at(-1).heightProfiles.map((p) => p.openingId),
      ["high", "low"],
    );
    assert.ok(c.maxDivergencePerS < 1e-8 && c.maxThermalRelativeError < 1e-10);
  }
  assert.throws(() => runFixedMultiApertureViscosityAblation("unknown"), /Unknown/);
});
