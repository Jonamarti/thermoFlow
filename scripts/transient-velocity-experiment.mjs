import { mkdir, writeFile } from "node:fs/promises";
import { arch, cpus, platform, release } from "node:os";
import { performance } from "node:perf_hooks";
import { runTransientVelocityRefinement } from "../dist/packages/experiments/src/index.js";

const args = process.argv.slice(2);
if (args.length > 1) {
  throw new Error("Usage: node scripts/transient-velocity-experiment.mjs [baseline|matrix]");
}
const suite = args[0] ?? "matrix";
const sha = process.env.GITHUB_SHA ?? "local";
if (sha !== "local" && !/^[0-9a-f]{40}$/.test(sha)) throw new Error("Invalid experiment SHA.");
const start = performance.now();
const result = runTransientVelocityRefinement(suite);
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
const stem = "artifacts/transient-velocity-" + suite;
const rows = result.families.flatMap((f) =>
  f.regions.map((region) => ({
    scheme: f.scheme,
    viscosityM2S: f.viscosityM2S,
    dtS: f.dtS,
    temperatureRatio: f.temperatureRatio,
    velocityRatio: f.velocityRatio,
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
    families: result.families.map(({ cases, ...f }) => f),
    temporalChanges: result.temporalChanges,
    wallSeconds,
  }),
);
