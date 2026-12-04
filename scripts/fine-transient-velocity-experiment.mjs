import { mkdir, writeFile } from "node:fs/promises";
import { arch, cpus, platform, release } from "node:os";
import { performance } from "node:perf_hooks";
import { runFineTransientVelocityPilot } from "../dist/packages/experiments/src/index.js";

const args = process.argv.slice(2);
if (args.length > 1) {
  throw new Error(
    "Usage: node scripts/fine-transient-velocity-experiment.mjs [smoke|spatial|direct-smoke|direct-spatial]",
  );
}
const suite = args[0] ?? "spatial";
const sha = process.env.GITHUB_SHA ?? "local";
if (sha !== "local" && !/^[0-9a-f]{40}$/.test(sha)) throw new Error("Invalid experiment SHA.");
const start = performance.now();
const result = runFineTransientVelocityPilot(suite);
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
  },
  wallSeconds,
};
const stem = "artifacts/fine-transient-velocity-" + suite;
const rows = result.series.flatMap((s) =>
  s.regions.map((region) => ({
    observationCellsPerAxis: s.observationCellsPerAxis,
    cellsPerAxis: s.cellsPerAxis.join("-"),
    dtS: result.dtS,
    pressureMethod: result.pressureMethod,
    temperatureRatio: s.temperatureRatio,
    velocityRatio: s.velocityRatio,
    ...region,
  })),
);
const columns = Object.keys(rows[0]);
await mkdir("artifacts", { recursive: true });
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
    temporalChanges: result.temporalChanges,
    final: result.cases.map((c) => c.rows.at(-1)),
    wallSeconds,
  }),
);
