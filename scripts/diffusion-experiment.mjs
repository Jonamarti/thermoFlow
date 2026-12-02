import { mkdir, readFile, writeFile } from "node:fs/promises";
import { arch, platform, release, cpus } from "node:os";
import { performance } from "node:perf_hooks";
import { runDiffusionBenchmark } from "../dist/packages/experiments/src/index.js";

if (process.argv.length > 3) throw new Error("Usage: diffusion-experiment.mjs [config.json]");
const configPath =
  process.argv[2] ?? new URL("../experiments/sealed-diffusion-v1.json", import.meta.url);
const input = JSON.parse(await readFile(configPath, "utf8"));
const sha = process.env.GITHUB_SHA ?? "local";
if (sha !== "local" && !/^[0-9a-f]{40}$/.test(sha)) throw new Error("Invalid experiment SHA.");

const start = performance.now();
const result = runDiffusionBenchmark(input);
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
await writeFile("artifacts/diffusion-experiment.json", JSON.stringify(report, null, 2) + "\n");
await writeFile(
  "artifacts/diffusion-experiment.csv",
  columns.join(",") +
    "\n" +
    rows.map((r) => columns.map((key) => r[key]).join(",")).join("\n") +
    "\n",
);
console.log(JSON.stringify({ config: result.config, metrics: result.metrics, wallSeconds }));
