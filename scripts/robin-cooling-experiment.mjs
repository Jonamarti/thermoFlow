import { mkdir, writeFile } from "node:fs/promises";
import { arch, cpus, platform, release } from "node:os";
import { performance } from "node:perf_hooks";
import { runRobinCoolingBenchmark } from "../dist/packages/experiments/src/index.js";

const args = process.argv.slice(2);
if (args.length > 2) {
  throw new Error("Usage: npm run experiment:robin -- [donor-cell|fct-ssprk2] [coarse|refinement]");
}
const scheme = args[0] ?? "donor-cell";
const suite = args[1] ?? "refinement";
const sha = process.env.GITHUB_SHA ?? "local";
if (sha !== "local" && !/^[0-9a-f]{40}$/.test(sha)) throw new Error("Invalid experiment SHA.");
const start = performance.now();
const result = runRobinCoolingBenchmark(scheme, suite);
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
const stem = "artifacts/robin-cooling-" + scheme + "-" + suite;
const rows = result.cases.flatMap((c) =>
  c.rows.map(({ profileK, ...row }) => ({
    mesh: c.plan.id,
    dtS: c.plan.dtS,
    gravityMps2: c.gravityMps2,
    ...row,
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
    config: result.configuration,
    comparisonStatus: result.comparisonStatus,
    cases: result.cases.map((c) => ({
      plan: c.plan,
      gravityMps2: c.gravityMps2,
      shape: c.shape,
      final: c.final,
    })),
    wallSeconds,
  }),
);
