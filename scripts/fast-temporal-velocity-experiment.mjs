import { mkdir, writeFile } from "node:fs/promises";
import { arch, cpus, platform, release, totalmem } from "node:os";
import { performance } from "node:perf_hooks";
import { runFastTemporalVelocitySensitivity } from "../dist/packages/experiments/src/index.js";

const args = process.argv.slice(2);
if (args.length > 1) {
  throw new Error("Usage: node scripts/fast-temporal-velocity-experiment.mjs [smoke|temporal]");
}
const suite = args[0] ?? "temporal";
const sha = process.env.GITHUB_SHA ?? "local";
if (sha !== "local" && !/^[0-9a-f]{40}$/.test(sha)) throw new Error("Invalid experiment SHA.");
const start = performance.now();
const stem = "artifacts/fast-temporal-velocity-" + suite;
const progress = [];
await mkdir("artifacts", { recursive: true });

function onProgress(event) {
  if (event.completedSteps % 8 === 0 || event.completedSteps === event.totalSteps) {
    const sample = {
      ...event,
      elapsedWallSeconds: (performance.now() - start) / 1000,
      rssBytes: process.memoryUsage().rss,
    };
    progress.push(sample);
    console.log(JSON.stringify({ kind: "fast-temporal-progress", ...sample }));
  }
}

let result;
try {
  result = runFastTemporalVelocitySensitivity(suite, onProgress);
} catch (error) {
  await writeFile(
    stem + "-failure.json",
    JSON.stringify({ sha, suite, error: String(error), progress }, null, 2) + "\n",
  );
  throw error;
}
const wallSeconds = (performance.now() - start) / 1000;
const report = {
  ...result,
  sha,
  node: process.version,
  host: {
    platform: platform(),
    arch: arch(),
    release: release(),
    cpu: cpus()[0]?.model ?? "unknown",
    totalMemoryBytes: totalmem(),
  },
  wallSeconds,
  progress,
};
const rows = result.spatialSeries.flatMap((s) =>
  s.regions.map((region) => ({
    observationCellsPerAxis: s.observationCellsPerAxis,
    cellsPerAxis: s.cellsPerAxis.join("-"),
    dtS: s.dtS,
    temperatureRatio: s.temperatureRatio,
    velocityRatio: s.velocityRatio,
    ...region,
  })),
);
const columns = Object.keys(rows[0]);
await writeFile(stem + ".json", JSON.stringify(report, null, 2) + "\n");
await writeFile(
  stem + ".csv",
  columns.join(",") +
    "\n" +
    rows.map((row) => columns.map((key) => row[key]).join(",")).join("\n") +
    "\n",
);
const temporalColumns = Object.keys(result.temporalChanges[0]);
await writeFile(
  stem + "-temporal.csv",
  temporalColumns.join(",") +
    "\n" +
    result.temporalChanges
      .map((row) => temporalColumns.map((key) => row[key]).join(","))
      .join("\n") +
    "\n",
);
console.log(
  JSON.stringify({
    acceptance: result.acceptance,
    temporalChanges: result.temporalChanges,
    spatialChanges: result.spatialChanges,
    spatialSeries: result.spatialSeries,
    metrics: result.metrics,
    final: result.cases.map((c) => c.rows.at(-1)),
    wallSeconds,
  }),
);
