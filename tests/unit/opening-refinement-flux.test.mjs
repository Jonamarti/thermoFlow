import test from "node:test";
import assert from "node:assert/strict";
import {
  compareNamedOpenings,
  groupFluxBands,
} from "../../scripts/summarize-opening-refinement.mjs";

const band = (zLowM, zHighM, inflowM3S, outflowM3S) => ({
  zLowM,
  zHighM,
  inflowM3S,
  outflowM3S,
});

test("groups physical bands without splitting or canceling gross flux", () => {
  const native = [band(0, 0.125, 3, 0), band(0.125, 0.25, 0, 2)];
  const support = [band(0, 0.25, 0, 0)];
  assert.deepEqual(groupFluxBands(native, support), [band(0, 0.25, 3, 2)]);
  assert.throws(() => groupFluxBands(support, native), /without splitting/);
  assert.throws(() => groupFluxBands(native.slice(1), support), /without splitting/);
});

test("finds vertical redistribution even when opening totals do not change", () => {
  const a = [{ openingId: "low", bands: [band(0, 0.25, 4, 0), band(0.25, 0.5, 0, 0)] }];
  const b = [{ openingId: "low", bands: [band(0, 0.25, 0, 0), band(0.25, 0.5, 4, 0)] }];
  const [row] = compareNamedOpenings(a, b);
  assert.equal(row.inflowDeltaM3S, 0);
  assert.equal(row.outflowDeltaM3S, 0);
  assert.equal(row.grossProfileMismatchM3S, 8);
  assert.throws(
    () => compareNamedOpenings(a, [{ ...b[0], openingId: "high" }]),
    /matching opening/,
  );
});
