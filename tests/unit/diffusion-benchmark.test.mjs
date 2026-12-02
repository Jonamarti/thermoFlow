import test from "node:test";
import assert from "node:assert/strict";
import { spawnSync } from "node:child_process";
import { mkdtemp, readFile, rm, writeFile } from "node:fs/promises";
import { tmpdir } from "node:os";
import { join } from "node:path";
import { fileURLToPath } from "node:url";
import {
  parseDiffusionBenchmarkConfig,
  runDiffusionBenchmark,
} from "../../dist/packages/experiments/src/index.js";

const config = JSON.parse(
  await readFile(new URL("../../experiments/sealed-diffusion-v1.json", import.meta.url), "utf8"),
);
const script = fileURLToPath(new URL("../../scripts/diffusion-experiment.mjs", import.meta.url));

test("versioned diffusion benchmark reproduces the independent operator verification", () => {
  const report = runDiffusionBenchmark(config);
  const { metrics } = report;
  assert.equal(metrics.cases, 7);
  assert.equal(metrics.samples, 21);
  assert.equal(metrics.uniformTemperatureDriftK, 0);
  assert.ok(metrics.maxAbsRelativeEnergyError <= 1e-12);
  assert.ok(metrics.maxAbsStepRelativeEnergyError <= 1e-12);
  assert.deepEqual(report.cases[0].shape, [20, 15, 13]);
  assert.equal(report.cases[0].finalTemperatureK.length, 3900);
  for (const [actual, expected] of [
    [metrics.spatialErrorsK, [0.007564092807856712, 0.00190489830943139, 0.00047709410246649716]],
    [
      metrics.temporalErrorsK,
      [0.0031159745013409684, 0.0015530446959060144, 0.0007752933670906935],
    ],
  ]) {
    actual.forEach((value, i) => assert.ok(Math.abs(value - expected[i]) < 1e-10));
  }
  for (const c of report.cases) {
    assert.deepEqual(
      c.rows.map((r) => r.elapsedS),
      [0, 0.5, 1],
    );
    assert.deepEqual(
      c.rows.map((r) => r.substeps),
      [0, c.expectedSteps / 2, c.expectedSteps],
    );
    assert.ok(c.rows.every((r) => r.boundaryThermalPowerW === 0));
  }
  assert.deepEqual(runDiffusionBenchmark(config), report);
});

test("benchmark configuration rejects unknown versions, malformed fields and excessive work", () => {
  assert.ok(Object.isFrozen(parseDiffusionBenchmarkConfig(config)));
  for (const invalid of [
    null,
    { ...config, schemaVersion: 2 },
    { ...config, tolerance: 1 },
    { ...config, amplitudeK: 1000 },
    { ...config, meanTemperatureK: "293.15" },
    { ...config, conductivityWmK: Infinity },
    { ...config, temporalCoarseSteps: 3 },
    { ...config, spatialCoarseCells: 32 },
    { ...config, uniformCellSizeM: 0.01 },
  ]) {
    assert.throws(() => parseDiffusionBenchmarkConfig(invalid));
  }
  assert.throws(
    () => runDiffusionBenchmark({ ...config, uniformCellSizeM: 0.1, uniformSteps: 1000 }),
    /budget/,
  );
  assert.throws(() => runDiffusionBenchmark({ ...config, conductivityWmK: 100 }), /schedule/);
});

test("CLI exports matching benchmark JSON and CSV and records the commit", async () => {
  const cwd = await mkdtemp(join(tmpdir(), "thermoflow-diffusion-"));
  try {
    const sha = "a".repeat(40);
    const run = spawnSync(process.execPath, [script], {
      cwd,
      env: { ...process.env, GITHUB_SHA: sha },
      encoding: "utf8",
      timeout: 30000,
    });
    assert.equal(run.status, 0, run.stderr);
    const report = JSON.parse(
      await readFile(join(cwd, "artifacts/diffusion-experiment.json"), "utf8"),
    );
    assert.equal(report.sha, sha);
    assert.deepEqual(report.config, config);
    assert.equal(report.metrics.samples, 21);
    assert.ok(report.wallSeconds >= 0);
    const csv = await readFile(join(cwd, "artifacts/diffusion-experiment.csv"), "utf8");
    const rows = report.cases.flatMap((c) => c.rows);
    const columns = Object.keys(rows[0]);
    assert.deepEqual(csv.trimEnd().split("\n"), [
      columns.join(","),
      ...rows.map((r) => columns.map((key) => r[key]).join(",")),
    ]);
  } finally {
    await rm(cwd, { recursive: true, force: true });
  }
});

test("failed CLI benchmark produces no new reports", async () => {
  const cwd = await mkdtemp(join(tmpdir(), "thermoflow-diffusion-invalid-"));
  try {
    const invalid = join(cwd, "invalid.json");
    await writeFile(invalid, JSON.stringify({ ...config, schemaVersion: 2 }));
    const run = spawnSync(process.execPath, [script, invalid], {
      cwd,
      encoding: "utf8",
      timeout: 10000,
    });
    assert.equal(run.status, 1);
    assert.match(run.stderr, /Unsupported benchmark schema version/);
    await assert.rejects(readFile(join(cwd, "artifacts/diffusion-experiment.json")), {
      code: "ENOENT",
    });
    await assert.rejects(readFile(join(cwd, "artifacts/diffusion-experiment.csv")), {
      code: "ENOENT",
    });
  } finally {
    await rm(cwd, { recursive: true, force: true });
  }
});
