import { readFile, writeFile } from "node:fs/promises";
import { pathToFileURL } from "node:url";
import { isDeepStrictEqual } from "node:util";

const metrics = ["nusseltCold", "uMax", "vMax", "wMax"];

function requireMatch(condition, label) {
  if (!condition) throw new Error("Unmatched cavity pair: " + label);
}

function withoutScheme({ thermalAdvectionScheme, ...rest }) {
  return rest;
}

export function compareCavityPair(donor, fct) {
  requireMatch(donor.schemaVersion === 1 && fct.schemaVersion === 1, "schema");
  requireMatch(
    donor.model === "sealed-3d-cubic-cavity" && donor.model === fct.model,
    "model",
  );
  requireMatch(
    donor.config.thermalAdvectionScheme === "donor-cell" &&
      fct.config.thermalAdvectionScheme === "fct-ssprk2",
    "schemes",
  );
  requireMatch(
    isDeepStrictEqual(withoutScheme(donor.config), withoutScheme(fct.config)),
    "configuration",
  );
  requireMatch(
    isDeepStrictEqual(withoutScheme(donor.physical), withoutScheme(fct.physical)),
    "physical parameters",
  );
  requireMatch(isDeepStrictEqual(donor.reference, fct.reference), "reference");
  requireMatch(
    typeof donor.sha === "string" &&
      donor.sha === fct.sha &&
      donor.node === fct.node &&
      isDeepStrictEqual(donor.host, fct.host),
    "provenance",
  );
  requireMatch(
    donor.rows.length > 1 &&
      isDeepStrictEqual(
        donor.rows.map((row) => [row.elapsedS, row.timeStar]),
        fct.rows.map((row) => [row.elapsedS, row.timeStar]),
      ),
    "sample times",
  );
  requireMatch(
    donor.requestedSteps === fct.requestedSteps &&
      Number.isSafeInteger(donor.requestedSteps) &&
      donor.requestedSteps > 0,
    "requested steps",
  );
  for (const report of [donor, fct]) {
    const final = report.final;
    requireMatch(isDeepStrictEqual(final, report.rows.at(-1)), "final sample");
    requireMatch(
      report.extraAcceptedSteps === 0 &&
        final.accepted === report.requestedSteps &&
        final.attempts === report.requestedSteps,
      "step partition",
    );
    requireMatch(
      final.massFlowKgS === 0 &&
        Number.isFinite(final.relativeEnergyError) &&
        Math.abs(final.relativeEnergyError) <= 1e-10,
      "mass and energy",
    );
    requireMatch(
      final.timeStar === report.config.durationDiffusionTimes &&
        Number.isFinite(report.wallSeconds) &&
        report.wallSeconds > 0 &&
        Number.isSafeInteger(final.pressureIterations) &&
        Number.isSafeInteger(final.pressureFaceVisits),
      "horizon and work",
    );
    for (const key of metrics) {
      requireMatch(Number.isFinite(final[key]), key);
      requireMatch(Number.isFinite(report.relativeDiscrepancies[key]), key + " discrepancy");
    }
  }
  requireMatch(
    donor.final.thermalMixingScheme === "donor-cell" &&
      fct.final.thermalMixingScheme === "donor-cell-reference" &&
      donor.final.lastLimitedFaces === null &&
      Number.isSafeInteger(fct.final.lastLimitedFaces) &&
      fct.final.lastLimitedFaces >= 0,
    "diagnostic semantics",
  );
  const steady =
    donor.config.durationDiffusionTimes >= 1 &&
    donor.approximateSteady === true &&
    fct.approximateSteady === true &&
    donor.comparisonStatus === "steady-screening-only" &&
    fct.comparisonStatus === "steady-screening-only";
  const observables = Object.fromEntries(
    metrics.map((key) => {
      const a = donor.relativeDiscrepancies[key];
      const b = fct.relativeDiscrepancies[key];
      return [
        key,
        {
          donor: donor.final[key],
          fct: fct.final[key],
          difference: fct.final[key] - donor.final[key],
          donorReferenceError: steady ? a : null,
          fctReferenceError: steady ? b : null,
          absoluteErrorChange: steady ? Math.abs(b) - Math.abs(a) : null,
        },
      ];
    }),
  );
  return {
    schemaVersion: 1,
    sha: donor.sha,
    node: donor.node,
    host: donor.host,
    config: withoutScheme(donor.config),
    matchedSteps: donor.requestedSteps,
    comparisonStatus: steady ? "paired-steady-screening-only" : "paired-fixed-time-only",
    observables,
    donorWallSeconds: donor.wallSeconds,
    fctWallSeconds: fct.wallSeconds,
    observedWallTimeRatio: fct.wallSeconds / donor.wallSeconds,
    donorRelativeEnergyError: donor.final.relativeEnergyError,
    fctRelativeEnergyError: fct.final.relativeEnergyError,
    donorMassFlowKgS: donor.final.massFlowKgS,
    fctMassFlowKgS: fct.final.massFlowKgS,
    donorPressureIterations: donor.final.pressureIterations,
    fctPressureIterations: fct.final.pressureIterations,
    donorPressureFaceVisits: donor.final.pressureFaceVisits,
    fctPressureFaceVisits: fct.final.pressureFaceVisits,
    fctLastLimitedFaces: fct.final.lastLimitedFaces,
  };
}

async function main() {
  const args = process.argv.slice(2);
  if (args.length !== 4 || args.some((arg) => !/^\d+(\.\d+)?$/.test(arg))) {
    throw new Error("Usage: node scripts/compare-cavity-pair.mjs Ra n steps duration");
  }
  const stem = "artifacts/cavity-" + args.join("-");
  const donor = JSON.parse(await readFile(stem + ".json", "utf8"));
  const fct = JSON.parse(await readFile(stem + "-fct-ssprk2.json", "utf8"));
  const summary = compareCavityPair(donor, fct);
  const c = summary.config;
  requireMatch(
    isDeepStrictEqual(
      [c.rayleigh, c.cellsPerAxis, c.stepsPerDiffusionTime, c.durationDiffusionTimes],
      args.map(Number),
    ),
    "requested file configuration",
  );
  await writeFile(stem + "-paired.json", JSON.stringify(summary, null, 2) + "\n");
  console.log(JSON.stringify(summary));
}

if (process.argv[1] && import.meta.url === pathToFileURL(process.argv[1]).href) {
  await main();
}
