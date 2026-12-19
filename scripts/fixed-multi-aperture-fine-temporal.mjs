import { mkdir, writeFile } from "node:fs/promises";
import { arch, cpus, platform, release } from "node:os";
import { performance } from "node:perf_hooks";
import { runFixedMultiApertureFineTemporalPilot } from "../dist/packages/experiments/src/index.js";
import { summarizeOpeningRefinement } from "./summarize-opening-refinement.mjs";

const mode = process.argv[2] ?? "full";
if (process.argv.length > 3 || !["smoke", "full"].includes(mode)) {
  throw new Error("Usage: fixed-multi-aperture-fine-temporal.mjs [smoke|full]");
}
const sha = process.env.GITHUB_SHA ?? "local";
if (sha !== "local" && !/^[0-9a-f]{40}$/.test(sha)) throw new Error("Invalid experiment SHA.");
const start = performance.now();
const result = runFixedMultiApertureFineTemporalPilot(mode);
const wallSeconds = (performance.now() - start) / 1000;
const openingRefinement = summarizeOpeningRefinement(result);
const report = {
  ...result,
  openingRefinement,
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
await mkdir("artifacts", { recursive: true });
await writeFile(
  "artifacts/fixed-multi-aperture-fine-temporal.json",
  JSON.stringify(report, null, 2) + "\n",
);
console.log(
  JSON.stringify({
    mode,
    cases: result.cases.map(({ rows, ...c }) => ({ ...c, final: rows.at(-1) })),
    comparisons: result.comparisons.map(({ rows, ...c }) => ({ ...c, final: rows.at(-1) })),
    openingRefinement,
    spatialRatios: result.spatialRatios,
    temporalToSpatialRatios: result.temporalToSpatialRatios,
    wallSeconds,
  }),
);
