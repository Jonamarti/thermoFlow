import test from "node:test";
import assert from "node:assert/strict";
import { runFixedMultiApertureRefinement } from "../../dist/packages/experiments/src/index.js";

function near(actual, expected, tolerance = 1e-10) {
  assert.ok(Math.abs(actual - expected) <= tolerance, actual + " != " + expected);
}

test("paired multiventilation smoke uses identical clocks and native opening ledgers", () => {
  const result = runFixedMultiApertureRefinement("smoke");
  assert.equal(result.cases.length, 4);
  assert.equal(result.comparisons.length, 5);
  assert.equal(result.durationS, 1 / 32);
  assert.deepEqual(
    result.spatialRatios.map((x) => x.rows),
    [[], []],
  );
  assert.equal(result.temporalToSpatialRatios.length, 1);
  for (const c of result.cases) {
    assert.equal(c.apertureAreaM2, 0.5);
    assert.equal(c.apertureFaces, c.h === 0.5 ? 2 : 8);
    assert.deepEqual(
      c.rows.map((r) => r.elapsedS),
      [0, 1 / 64, 1 / 32],
    );
    assert.equal(c.rows[0].meanTemperatureK, 305);
    assert.equal(c.rows[0].kineticEnergyJ, 0);
    assert.equal(c.rows[0].inflowM3S, 0);
    assert.equal(c.rows[0].outflowM3S, 0);
    for (const row of c.rows) {
      assert.deepEqual(
        row.heightProfiles.map((p) => p.openingId),
        ["high", "low"],
      );
      assert.deepEqual(
        row.balanceByOpening.map((p) => p.openingId),
        ["high", "low"],
      );
      for (const [i, p] of row.heightProfiles.entries()) {
        assert.equal(p.bands.length, 0.5 / c.h);
        assert.equal(p.bands[0].zLowM, i === 0 ? 1.5 : 0);
        assert.equal(p.bands.at(-1).zHighM, i === 0 ? 2 : 0.5);
        for (const key of ["inflowM3S", "outflowM3S", "netOutwardM3S"]) {
          near(
            p.bands.reduce((sum, b) => sum + b[key], 0),
            p[key],
          );
        }
        near(p.outflowM3S - p.inflowM3S, p.netOutwardM3S);
        const b = row.balanceByOpening[i];
        near(b.grossOutflowM3 - b.grossInflowM3, b.netOutwardM3);
        near(
          b.grossInflowThermalEnergyJ - b.grossOutflowThermalEnergyJ,
          b.apertureThermalEnergyJ,
          1e-8,
        );
      }
      for (const key of ["inflowM3S", "outflowM3S", "netOutwardM3S"]) {
        near(
          row.heightProfiles.reduce((sum, p) => sum + p[key], 0),
          row[key],
        );
      }
      for (const key of [
        "grossInflowM3",
        "grossOutflowM3",
        "netOutwardM3",
        "apertureThermalEnergyJ",
      ]) {
        near(
          row.balanceByOpening.reduce((sum, p) => sum + p[key], 0),
          row.balance[key],
          1e-8,
        );
      }
      assert.ok(Math.abs(row.balance.thermalRelativeError) <= 1e-10);
      assert.ok(
        Math.abs(row.balance.volumeBalanceErrorM3) <= row.balance.volumeRoundoffToleranceM3,
      );
    }
    const final = c.rows.at(-1);
    assert.equal(final.work.attempts, c.steps);
    assert.equal(final.work.accepted, c.steps);
    assert.ok(final.inflowM3S > 0 && final.outflowM3S > 0);
    assert.ok(final.balance.grossInflowM3 > 0);
    assert.ok(final.balance.apertureThermalEnergyJ < 0);
    assert.ok(final.meanTemperatureK < 305);
    assert.ok(c.maxDivergencePerS < 1e-10);
  }
  for (const pair of result.comparisons) {
    assert.equal(pair.rows[0].temperatureRmsK, 0);
    assert.equal(pair.rows[0].velocityRmsMps, 0);
    assert.ok(pair.rows.at(-1).temperatureRmsK > 0);
    assert.ok(pair.rows.at(-1).velocityRmsMps > 0);
  }
  const contamination = result.temporalToSpatialRatios[0].rows;
  assert.equal(contamination[0].temperatureRatio, null);
  assert.equal(contamination[0].velocityRatio, null);
  assert.ok(Number.isFinite(contamination.at(-1).temperatureRatio));
  assert.ok(Number.isFinite(contamination.at(-1).velocityRatio));
  assert.throws(() => runFixedMultiApertureRefinement("other"), /Unknown/);
});

test("regional errors partition the common-support global norm without dropping weights", () => {
  const result = runFixedMultiApertureRefinement("smoke");
  for (const pair of result.comparisons) {
    for (const row of pair.rows) {
      assert.deepEqual(
        row.regions.map((r) => r.region),
        ["near", "bulk"],
      );
      for (const r of row.regions) {
        assert.ok(r.temperatureWeightM3 > 0);
        assert.ok(r.velocityWeightM3 > 0);
        near(r.temperatureRmsK ** 2 * r.temperatureWeightM3, r.temperatureSquareK2M3);
        near(r.velocityRmsMps ** 2 * r.velocityWeightM3, r.velocitySquareM5S2);
      }
      const sum = (key) => row.regions.reduce((total, r) => total + r[key], 0);
      near(sum("temperatureWeightM3"), 4);
      near(
        row.temperatureRmsK ** 2 * sum("temperatureWeightM3"),
        sum("temperatureSquareK2M3"),
      );
      near(row.velocityRmsMps ** 2 * sum("velocityWeightM3"), sum("velocitySquareM5S2"));
    }
  }
});
