import { mkdir, writeFile } from "node:fs/promises";
import { arch, cpus, platform, release, totalmem } from "node:os";
import { performance } from "node:perf_hooks";
import { runFastTransientVelocityCampaign } from "../dist/packages/experiments/src/index.js";

const args = process.argv.slice(2);
if (args.length > 1) {
  throw new Error("Usage: node scripts/fast-transient-velocity-experiment.mjs [smoke|spatial]");
}
const suite = args[0] ?? "spatial";
const sha = process.env.GITHUB_SHA ?? "local";
if (sha !== "local" && !/^[0-9a-f]{40}$/.test(sha)) throw new Error("Invalid experiment SHA.");
const start = performance.now();
const progress = [];
const timings = new Map();
const stem = "artifacts/fast-transient-velocity-" + suite;
await mkdir("artifacts", { recursive: true });

function onProgress(event) {
  const now = performance.now();
  let time = timings.get(event.caseId);
  if (!time) {
    time = { startMs: now, peakSampledRssBytes: 0 };
    timings.set(event.caseId, time);
  }
  const rss = process.memoryUsage().rss;
  time.peakSampledRssBytes = Math.max(time.peakSampledRssBytes, rss);
  if (event.completedSteps === event.totalSteps)
    time.checkedStepSeconds = (now - time.startMs) / 1000;
  if (event.completedSteps % 8 === 0 || event.completedSteps === event.totalSteps) {
    const sample = { ...event, elapsedWallSeconds: (now - start) / 1000, rssBytes: rss };
    progress.push(sample);
    console.log(JSON.stringify({ kind: "fast-transient-progress", ...sample }));
  }
}

let result;
try {
  result = runFastTransientVelocityCampaign(suite, onProgress);
} catch (error) {
  await writeFile(
    stem + "-failure.json",
    JSON.stringify({ sha, suite, error: String(error), progress }, null, 2) + "\n",
  );
  throw error;
}
const wallSeconds = (performance.now() - start) / 1000;
const caseTimings = [...timings].map(([caseId, { checkedStepSeconds, peakSampledRssBytes }]) => ({
  caseId,
  checkedStepSeconds,
  peakSampledRssBytes,
}));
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
  caseTimings,
  progress,
};
const rows = result.series.flatMap((s) =>
  s.regions.map((region) => ({
    observationCellsPerAxis: s.observationCellsPerAxis,
    cellsPerAxis: s.cellsPerAxis.join("-"),
    dtS: result.dtS,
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
console.log(
  JSON.stringify({
    acceptance: result.acceptance,
    pressureMethod: result.pressureMethod,
    series: result.series,
    matchedPressureMethods: result.matchedPressureMethods,
    metrics: result.metrics,
    final: result.cases.map((c) => c.rows.at(-1)),
    caseTimings,
    wallSeconds,
  }),
);
