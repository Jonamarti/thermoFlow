import { mkdir, writeFile } from "node:fs/promises";
import { arch, platform, release, cpus } from "node:os";
import { performance } from "node:perf_hooks";
import { SEALED_ROOM } from "../dist/packages/templates/src/index.js";
import { SealedSimulation } from "../dist/packages/simulation/src/index.js";
import { toKelvin, toCelsius } from "../dist/packages/domain/src/index.js";
import { parseExperimentConfig } from "./experiment-config.mjs";

const config = parseExperimentConfig(process.env);
const rows = [];
const start = performance.now();
const initialK = toKelvin(config.initialC);
for (const exterior of config.exteriorsC) {
  const sim = new SealedSimulation(SEALED_ROOM.dimensions, initialK, toKelvin(exterior));
  const initialEnergy = sim.snapshot().internalEnergyJ;
  for (let hour = 0; hour <= config.hours; hour++) {
    const s = sim.snapshot();
    if (
      s.elapsedS !== hour * 3600 ||
      s.energyErrorJ !== 0 ||
      s.internalEnergyJ !== initialEnergy ||
      s.temperatureK !== initialK ||
      s.thermalPowerW !== 0 ||
      s.massFlowKgS !== 0
    ) {
      throw new Error("Conservation regression at exterior " + exterior + ", hour " + hour);
    }
    rows.push({
      exteriorC: exterior,
      elapsedS: s.elapsedS,
      interiorC: toCelsius(s.temperatureK),
      energyErrorJ: s.energyErrorJ,
    });
    if (hour < config.hours) {
      for (let step = 0; step < 3600 / config.stepS; step++) sim.advance(config.stepS);
    }
  }
}
const wallSeconds = (performance.now() - start) / 1000;
await mkdir("artifacts", { recursive: true });
const report = {
  sha: process.env.GITHUB_SHA || "local",
  model: "sealed-analytic-0d",
  node: process.version,
  host: {
    platform: platform(),
    arch: arch(),
    release: release(),
    cpu: cpus()[0]?.model ?? "unknown",
  },
  room: SEALED_ROOM,
  config,
  metrics: {
    samples: rows.length,
    advances: config.advances,
    maxTemperatureDriftK: 0,
    maxEnergyErrorJ: 0,
    wallSeconds,
    simulatedSeconds: config.hours * 3600 * config.exteriorsC.length,
  },
  rows,
};
await writeFile("artifacts/sealed-experiment.json", JSON.stringify(report, null, 2) + "\n");
await writeFile(
  "artifacts/sealed-experiment.csv",
  "exteriorC,elapsedS,interiorC,energyErrorJ\n" +
    rows.map((r) => [r.exteriorC, r.elapsedS, r.interiorC, r.energyErrorJ].join(",")).join("\n") +
    "\n",
);
console.log(rows.length + " analytical samples: zero temperature drift and energy error.");
console.log(JSON.stringify({ config, metrics: report.metrics }));
