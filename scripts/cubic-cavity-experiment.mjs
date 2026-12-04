import { mkdir, writeFile } from "node:fs/promises";
import { arch, cpus, platform, release } from "node:os";
import { performance } from "node:perf_hooks";
import { runCubicCavityBenchmark } from "../dist/packages/experiments/src/index.js";

const args = process.argv.slice(2);
if (
  args.length < 4 ||
  args.length > 6 ||
  (args.length === 6 && args[5] !== "velocity-diagnostics")
) {
  throw new Error(
    "Usage: npm run experiment:cavity -- <Ra> <n> <stepsPerDiffusionTime> <duration> [donor-cell|fct-ssprk2] [velocity-diagnostics]",
  );
}
const [rayleigh, cellsPerAxis, stepsPerDiffusionTime, durationDiffusionTimes] = args
  .slice(0, 4)
  .map(Number);
const thermalAdvectionScheme = args[4] ?? "donor-cell";
const includeFinalVelocityDiagnostics = args[5] === "velocity-diagnostics";
const sha = process.env.GITHUB_SHA ?? "local";
if (sha !== "local" && !/^[0-9a-f]{40}$/.test(sha)) throw new Error("Invalid experiment SHA.");
const start = performance.now();
const result = runCubicCavityBenchmark(
  {
    rayleigh,
    cellsPerAxis,
    stepsPerDiffusionTime,
    durationDiffusionTimes,
    thermalAdvectionScheme,
  },
  includeFinalVelocityDiagnostics,
);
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
const stem =
  "artifacts/cavity-" +
  [rayleigh, cellsPerAxis, stepsPerDiffusionTime, durationDiffusionTimes].join("-") +
  (thermalAdvectionScheme === "donor-cell" ? "" : "-" + thermalAdvectionScheme) +
  (includeFinalVelocityDiagnostics ? "-velocity-diagnostics" : "");
const columns = Object.keys(result.rows[0]);
await mkdir("artifacts", { recursive: true });
await writeFile(stem + ".json", JSON.stringify(report, null, 2) + "\n");
await writeFile(
  stem + ".csv",
  columns.join(",") +
    "\n" +
    result.rows.map((row) => columns.map((key) => row[key]).join(",")).join("\n") +
    "\n",
);
console.log(
  JSON.stringify({
    config: result.config,
    final: result.final,
    comparisonStatus: result.comparisonStatus,
    relativeDiscrepancies: result.relativeDiscrepancies,
    ...(result.finalVelocityDiagnostics === undefined
      ? {}
      : { finalVelocityDiagnostics: result.finalVelocityDiagnostics }),
    wallSeconds,
  }),
);
