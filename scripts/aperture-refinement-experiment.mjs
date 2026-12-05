import { mkdir, writeFile } from "node:fs/promises";
import { arch, cpus, platform, release, totalmem } from "node:os";
import { performance } from "node:perf_hooks";
import { runApertureRefinement } from "../dist/packages/experiments/src/index.js";

const args = process.argv.slice(2);
if (args.length > 1) {
  throw new Error("Usage: node scripts/aperture-refinement-experiment.mjs [smoke|refinement]");
}
const suite = args[0] ?? "refinement";
if (suite !== "smoke" && suite !== "refinement") throw new Error("Unknown aperture suite.");
const sha = process.env.GITHUB_SHA ?? "local";
if (sha !== "local" && !/^[0-9a-f]{40}$/.test(sha)) throw new Error("Invalid experiment SHA.");
const start = performance.now();
const stem = "artifacts/aperture-refinement-" + suite;
await mkdir("artifacts", { recursive: true });

let result;
try {
  result = runApertureRefinement(suite);
} catch (error) {
  await writeFile(stem + "-failure.json", JSON.stringify({ sha, suite, error: String(error) }) + "\n");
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
};
await writeFile(stem + ".json", JSON.stringify(report, null, 2) + "\n");
for (const name of ["spatial", "temporal", "spatialRatios", "temporalToSpatial"]) {
  const rows = result[name];
  if (rows.length === 0) continue;
  const columns = Object.keys(rows[0]);
  const csv = [columns.join(","), ...rows.map((row) => columns.map((key) => row[key]).join(","))];
  await writeFile(stem + "-" + name + ".csv", csv.join("\n") + "\n");
}
console.log(JSON.stringify({
  kind: "aperture-refinement",
  configuration: result.configuration,
  cases: result.cases.map((c) => ({
    ...c,
    rows: c.rows.slice(-1),
  })),
  spatial: result.spatial,
  temporal: result.temporal,
  spatialRatios: result.spatialRatios,
  temporalToSpatial: result.temporalToSpatial,
  wallSeconds,
}));
