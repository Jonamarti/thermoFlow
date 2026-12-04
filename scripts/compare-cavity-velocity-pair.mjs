import { readFile, writeFile } from "node:fs/promises";
import { pathToFileURL } from "node:url";
import { isDeepStrictEqual } from "node:util";
import { compareCavityPair } from "./compare-cavity-pair.mjs";

const axes = ["x", "y", "z"];
const metrics = ["uMax", "vMax", "wMax"];

function requireMatch(condition, label) {
  if (!condition) throw new Error("Invalid cavity velocity pair: " + label);
}

function summarize(report) {
  const d = report.finalVelocityDiagnostics;
  requireMatch(
    d?.elapsedS === report.final.elapsedS && d?.comparisonStatus === report.comparisonStatus,
    "diagnostic clock or screening",
  );
  const power = d.dissipation;
  requireMatch(
    power.interpretation === "isolated-frozen-snapshot" && power.elapsedS === d.elapsedS,
    "dissipation semantics",
  );
  const components = Object.fromEntries(
    axes.map((axis, i) => {
      const peak = d.peaks[axis];
      const native = report.final[metrics[i]];
      const line = d.bestLineVelocityStar[axis];
      const scale = report.physical.velocityScaleMps;
      requireMatch(
        Number.isFinite(scale) &&
          scale > 0 &&
          Number.isFinite(native) &&
          native >= 0 &&
          Number.isFinite(line) &&
          line >= native &&
          peak.native.valueMps / scale === native &&
          peak.bestLineValueMps / scale === line,
        axis + " native/line peak",
      );
      const ratio = power.numericalToViscousDissipation[i];
      requireMatch(
        ratio === null || (Number.isFinite(ratio) && ratio >= 0),
        axis + " dissipation ratio",
      );
      return [
        axis,
        {
          nativeVelocityStar: native,
          nativePositionM: peak.native.positionM,
          bestLineVelocityStar: line,
          samplingUpliftFraction: native === 0 ? null : (line - native) / native,
          numericalInteriorW: power.momentum.interiorDissipationW[i],
          numericalConstraintAdjacentW: power.momentum.constraintAdjacentDissipationW[i],
          volumeDefectPowerW: power.momentum.volumeDefectPowerW[i],
          viscousKineticEnergyRateW: power.viscousKineticEnergyRateW[i],
          numericalToViscousDissipation: ratio,
        },
      ];
    }),
  );
  const totalRatio = power.totalNumericalToViscousDissipation;
  requireMatch(
    totalRatio === null || (Number.isFinite(totalRatio) && totalRatio >= 0),
    "total dissipation ratio",
  );
  return {
    interpretation: "isolated-frozen-snapshot",
    peakInterpretation: "local-line-sampling-sensitivity",
    components,
    totalNumericalInteriorW: power.momentum.totalInteriorDissipationW,
    totalNumericalConstraintAdjacentW: power.momentum.totalConstraintAdjacentDissipationW,
    totalVolumeDefectPowerW: power.momentum.totalVolumeDefectPowerW,
    totalViscousKineticEnergyRateW: power.totalViscousKineticEnergyRateW,
    totalNumericalToViscousDissipation: totalRatio,
  };
}

export function compareCavityVelocityPair(donor, fct) {
  const pair = compareCavityPair(donor, fct);
  return {
    ...pair,
    velocityDiagnostics: { donor: summarize(donor), fct: summarize(fct) },
  };
}

async function main() {
  const args = process.argv.slice(2);
  if (args.length !== 4 || args.some((arg) => !/^\d+(\.\d+)?$/.test(arg))) {
    throw new Error("Usage: node scripts/compare-cavity-velocity-pair.mjs Ra n steps duration");
  }
  const stem = "artifacts/cavity-" + args.join("-");
  const donor = JSON.parse(await readFile(stem + "-velocity-diagnostics.json", "utf8"));
  const fct = JSON.parse(await readFile(stem + "-fct-ssprk2-velocity-diagnostics.json", "utf8"));
  const summary = compareCavityVelocityPair(donor, fct);
  const c = summary.config;
  requireMatch(
    isDeepStrictEqual(
      [c.rayleigh, c.cellsPerAxis, c.stepsPerDiffusionTime, c.durationDiffusionTimes],
      args.map(Number),
    ),
    "requested file configuration",
  );
  await writeFile(
    stem + "-paired-velocity-diagnostics.json",
    JSON.stringify(summary, null, 2) + "\n",
  );
  console.log(JSON.stringify(summary));
}

if (process.argv[1] && import.meta.url === pathToFileURL(process.argv[1]).href) {
  await main();
}
