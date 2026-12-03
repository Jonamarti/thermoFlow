import { mkdir, writeFile } from "node:fs/promises";
import { arch, cpus, platform, release } from "node:os";
import { performance } from "node:perf_hooks";
import {
  runConvectionBenchmark,
  runThermalBoundaryBenchmark,
} from "../dist/packages/experiments/src/index.js";

if (process.argv.length !== 2) throw new Error("Usage: convection-experiment.mjs");
const sha = process.env.GITHUB_SHA ?? "local";
if (sha !== "local" && !/^[0-9a-f]{40}$/.test(sha)) throw new Error("Invalid experiment SHA.");
const start = performance.now();
const result = runConvectionBenchmark();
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
const rows = result.cases.flatMap((c) => c.rows);
const columns = Object.keys(rows[0]);
await mkdir("artifacts", { recursive: true });
await writeFile("artifacts/convection-experiment.json", JSON.stringify(report, null, 2) + "\n");
await writeFile(
  "artifacts/convection-experiment.csv",
  columns.join(",") +
    "\n" +
    rows.map((r) => columns.map((key) => r[key]).join(",")).join("\n") +
    "\n",
);
console.log(JSON.stringify({ metrics: result.metrics, wallSeconds }));

const thermalStart = performance.now();
const thermal = runThermalBoundaryBenchmark();
const thermalWallSeconds = (performance.now() - thermalStart) / 1000;
const thermalRows = thermal.cases.flatMap((c) =>
  c.rows.map(({ surfacePowerW, surfaceEnergyJ, profileK, ...row }) => ({
    ...row,
    profileK: profileK.join(";"),
    ...Object.fromEntries(Object.entries(surfacePowerW).map(([s, value]) => [s + "PowerW", value])),
    ...Object.fromEntries(
      Object.entries(surfaceEnergyJ).map(([s, value]) => [s + "EnergyJ", value]),
    ),
  })),
);
const thermalColumns = Object.keys(thermalRows[0]);
await writeFile(
  "artifacts/thermal-boundary-experiment.json",
  JSON.stringify(
    { ...thermal, sha, node: process.version, host: report.host, wallSeconds: thermalWallSeconds },
    null,
    2,
  ) + "\n",
);
await writeFile(
  "artifacts/thermal-boundary-experiment.csv",
  thermalColumns.join(",") +
    "\n" +
    thermalRows.map((r) => thermalColumns.map((key) => r[key]).join(",")).join("\n") +
    "\n",
);
console.log(
  JSON.stringify({
    thermalMetrics: thermal.metrics,
    thermalFinalRows: thermal.cases.map((c) => c.rows.at(-1)),
    wallSeconds: thermalWallSeconds,
  }),
);
