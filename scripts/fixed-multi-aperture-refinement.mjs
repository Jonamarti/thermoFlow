import { mkdir, writeFile } from "node:fs/promises";
import { arch, cpus, platform, release } from "node:os";
import { performance } from "node:perf_hooks";
import { runFixedMultiApertureRefinement } from "../dist/packages/experiments/src/index.js";

const mode = process.argv[2] ?? "full";
if (process.argv.length > 3 || !["smoke", "full"].includes(mode)) {
  throw new Error("Usage: fixed-multi-aperture-refinement.mjs [smoke|full]");
}
const sha = process.env.GITHUB_SHA ?? "local";
if (sha !== "local" && !/^[0-9a-f]{40}$/.test(sha)) throw new Error("Invalid experiment SHA.");
const start = performance.now();
const result = runFixedMultiApertureRefinement(mode);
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
const rows = result.cases.flatMap((c) =>
  c.rows.flatMap((row) =>
    row.heightProfiles.map((p, i) => ({
      h: c.h,
      dt: c.dt,
      cells: c.cellCount,
      elapsedS: row.elapsedS,
      openingId: p.openingId,
      openingInflowM3S: p.inflowM3S,
      openingOutflowM3S: p.outflowM3S,
      openingNetOutwardM3S: p.netOutwardM3S,
      ...row.balanceByOpening[i],
      globalInflowM3S: row.inflowM3S,
      globalOutflowM3S: row.outflowM3S,
      globalNetOutwardM3S: row.netOutwardM3S,
      globalThermalEnergyJ: row.balance.apertureThermalEnergyJ,
      meanTemperatureK: row.meanTemperatureK,
      kineticEnergyJ: row.kineticEnergyJ,
      thermalRelativeError: row.balance.thermalRelativeError,
      mechanicalErrorJ: row.balance.mechanicalErrorJ,
      volumeBalanceErrorM3: row.balance.volumeBalanceErrorM3,
      attempts: row.work.attempts,
      accepted: row.work.accepted,
      pressureIterations: row.work.pressureIterations,
      pressureFaceVisits: row.work.pressureFaceVisits,
    })),
  ),
);
const columns = Object.keys(rows[0]);
await mkdir("artifacts", { recursive: true });
const stem = "artifacts/fixed-multi-aperture-refinement";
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
    mode,
    cases: result.cases.map(({ rows, ...c }) => ({ ...c, final: rows.at(-1) })),
    comparisons: result.comparisons.map(({ rows, ...c }) => ({ ...c, final: rows.at(-1) })),
    spatialRatios: result.spatialRatios,
    temporalToSpatialRatios: result.temporalToSpatialRatios,
    wallSeconds,
  }),
);
