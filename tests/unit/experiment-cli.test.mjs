import test from "node:test";
import assert from "node:assert/strict";
import { spawnSync } from "node:child_process";
import { mkdtemp, readFile, rm } from "node:fs/promises";
import { tmpdir } from "node:os";
import { join } from "node:path";
import { fileURLToPath } from "node:url";

const script = fileURLToPath(new URL("../../scripts/experiment.mjs", import.meta.url));
const config = {
  EXPERIMENT_HOURS: "2",
  EXPERIMENT_STEP_S: "60",
  EXPERIMENT_INITIAL_C: "22.5",
  EXPERIMENT_EXTERIORS_C: "-5.5,35",
};

test("custom CPU experiment exports consistent JSON and CSV", async () => {
  const cwd = await mkdtemp(join(tmpdir(), "thermoflow-experiment-"));
  try {
    const run = spawnSync(process.execPath, [script], {
      cwd,
      env: { ...process.env, ...config },
      encoding: "utf8",
      timeout: 10000,
    });
    assert.equal(run.status, 0, run.stderr);
    const report = JSON.parse(
      await readFile(join(cwd, "artifacts/sealed-experiment.json"), "utf8"),
    );
    assert.deepEqual(report.config, {
      hours: 2,
      stepS: 60,
      initialC: 22.5,
      exteriorsC: [-5.5, 35],
      advances: 240,
    });
    assert.equal(report.metrics.samples, 6);
    assert.equal(report.metrics.advances, 240);
    assert.equal(report.metrics.simulatedSeconds, 14400);
    assert.equal(report.metrics.maxTemperatureDriftK, 0);
    assert.equal(report.metrics.maxEnergyErrorJ, 0);
    assert.equal(report.rows.length, 6);
    assert.deepEqual(
      report.rows.map((row) => row.elapsedS),
      [0, 3600, 7200, 0, 3600, 7200],
    );
    for (const row of report.rows) {
      assert.equal(row.interiorC, 22.5);
      assert.equal(row.energyErrorJ, 0);
    }
    const csv = await readFile(join(cwd, "artifacts/sealed-experiment.csv"), "utf8");
    const expected = [
      "exteriorC,elapsedS,interiorC,energyErrorJ",
      "-5.5,0,22.5,0",
      "-5.5,3600,22.5,0",
      "-5.5,7200,22.5,0",
      "35,0,22.5,0",
      "35,3600,22.5,0",
      "35,7200,22.5,0",
      "",
    ].join("\n");
    assert.equal(csv, expected);
  } finally {
    await rm(cwd, { recursive: true, force: true });
  }
});

test("invalid CPU experiment fails without publishing result files", async () => {
  const cwd = await mkdtemp(join(tmpdir(), "thermoflow-invalid-"));
  try {
    const run = spawnSync(process.execPath, [script], {
      cwd,
      env: { ...process.env, ...config, EXPERIMENT_STEP_S: "7" },
      encoding: "utf8",
      timeout: 10000,
    });
    assert.equal(run.status, 1, run.stderr);
    assert.match(run.stderr, /stepS must divide 3600 exactly/);
    await assert.rejects(readFile(join(cwd, "artifacts/sealed-experiment.json")), {
      code: "ENOENT",
    });
    await assert.rejects(readFile(join(cwd, "artifacts/sealed-experiment.csv")), {
      code: "ENOENT",
    });
  } finally {
    await rm(cwd, { recursive: true, force: true });
  }
});
