import test from "node:test";
import assert from "node:assert/strict";
import { runManufacturedWallViscosity } from "../../dist/packages/experiments/src/index.js";

test("manufactured solenoidal wall profiles isolate viscous derivative errors", (t) => {
  const result = runManufacturedWallViscosity();
  assert.equal(result.acceptance, "diagnostic-only");
  assert.deepEqual(result.cellsPerAxis, [8, 16, 32]);
  assert.equal(result.cases.length, 6);
  for (const c of result.cases) {
    const n = c.cellsPerAxis;
    assert.equal(c.raw.count, 3 * n ** 2 * (n - 1));
    assert.equal(c.projected.count, c.raw.count);
    assert.ok(c.inputDivergencePerS <= 5e-11);
    assert.ok(c.exactDerivativeDivergencePerS2 <= 5e-11);
    assert.ok(c.correctedDivergencePerS <= 5e-11);
    assert.ok(c.residualPerS <= 5e-11);
    assert.ok(c.fftWorkUnits >= 0);
    assert.ok(c.raw.rmsMps2 > 0);
    assert.ok(c.projected.rmsMps2 > 0);
    assert.equal(c.regions.length, 9);
    for (const field of ["raw", "projected"]) {
      const count = c.regions.reduce((sum, region) => sum + region[field].count, 0);
      assert.equal(count, c[field].count);
      const squareSum = c.regions.reduce(
        (sum, region) => sum + region[field].count * region[field].rmsMps2 ** 2,
        0,
      );
      assert.ok(Math.abs(Math.sqrt(squareSum / count) - c[field].rmsMps2) < 1e-12);
    }
  }
  const smooth = result.cases.filter((c) => c.profile === "linear-wall");
  const curved = result.cases.filter((c) => c.profile === "curved-wall");
  // A smooth odd continuation has zero wall curvature. Its global raw derivative
  // error should decrease. The curved profile has a distinct boundary closure.
  assert.ok(smooth[2].raw.rmsMps2 < smooth[1].raw.rmsMps2);
  assert.ok(smooth[1].raw.rmsMps2 < smooth[0].raw.rmsMps2);
  const wallX = (c) => c.regions.find((r) => r.axis === "x" && r.region === "y-wall");
  const innerX = (c) => c.regions.find((r) => r.axis === "x" && r.region === "interior");
  assert.ok(wallX(curved[2]).raw.rmsMps2 > innerX(curved[2]).raw.rmsMps2);
  assert.ok(wallX(curved[2]).raw.rmsMps2 > wallX(smooth[2]).raw.rmsMps2);
  t.diagnostic(JSON.stringify({ kind: "manufactured-wall-viscosity", ...result }));
});
