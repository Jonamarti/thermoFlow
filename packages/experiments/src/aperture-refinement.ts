import { scenarioBuildingKey, type BuildingDocument } from "../../domain/src/index.js";
import {
  FixedApertureConvectionSimulation,
  type FixedApertureConvectionSnapshot,
} from "../../simulation/src/index.js";
import {
  type ApertureObservation,
  compareApertureObservations,
  restrictApertureObservation,
} from "./aperture-observation.js";

const WIDTH = 2;
const DEPTH = 1;
const HEIGHT = 2;
const T0 = 305;
const EXTERIOR = 300;
const CAPACITY = 1.2 * 718 * WIDTH * DEPTH * HEIGHT;
const OPTIONS = Object.freeze({
  conductivityWmK: 1.2 * 718 * 0.01,
  viscosityM2S: 0.05,
  gravityMps2: 10,
  thermalExpansionPerK: 0.01,
});
const STEPS = [1 / 64, 1 / 128] as const;
const AXES = ["x", "y", "z"] as const;
export type ApertureRefinementSuite = "smoke" | "refinement";
type Grid = FixedApertureConvectionSimulation["grid"];

function requireCase(condition: boolean, message: string): void {
  if (!condition) throw new Error("Aperture refinement: " + message);
}

function fixture(cellSizeM: number, dtS: number, durationS: number) {
  const building: BuildingDocument = {
    schemaVersion: 1,
    id: "aligned-aperture-refinement",
    heightM: HEIGHT,
    rooms: [{ id: "room", xM: 0, yM: 0, widthM: WIDTH, depthM: DEPTH }],
    openings: [
      {
        id: "window",
        wallId: "x:2000:0:1000",
        kind: "window",
        offsetM: 0,
        widthM: 0.5,
        sillM: 0.5,
        heightM: 1,
        operation: "casement",
        hinge: "start",
        swing: "positive",
        shutter: false,
      },
    ],
  };
  return {
    building,
    scenario: {
      schemaVersion: 1,
      buildingId: building.id,
      buildingKey: scenarioBuildingKey(building),
      roomTemperatures: [{ roomId: "room", temperatureK: T0 }],
      exteriorTemperatureK: EXTERIOR,
      openingStates: [
        { openingId: "window", mode: "casement", angleRad: Math.PI / 2, shutter: null },
      ],
      mesh: { cellSizeM },
      time: { durationS, maxStepS: dtS },
    },
  };
}

function observe(grid: Grid, s: FixedApertureConvectionSnapshot) {
  const b = s.balance;
  const last = s.lastStep;
  requireCase(
    Math.abs(b.thermalRelativeError) <= 1e-10 &&
      Math.abs(b.mechanicalErrorJ) <=
        1e-10 * Math.max(b.initialKineticEnergyJ, b.finalKineticEnergyJ, b.absoluteMechanicalExchangeJ),
    "Energy ledger.",
  );
  requireCase(
    Math.abs(b.netOutwardM3) <= b.maxNetVolumeImbalanceM3 + b.volumeRoundoffToleranceM3 &&
      Math.abs(b.volumeBalanceErrorM3) <= b.volumeRoundoffToleranceM3 &&
      Math.abs(b.grossVolumeIdentityErrorM3) <= b.volumeRoundoffToleranceM3,
    "Volume ledger.",
  );
  requireCase(
    Math.abs(s.meanTemperatureK - (T0 + b.apertureThermalEnergyJ / CAPACITY)) <= 1e-8 &&
      b.wallThermalEnergyJ === 0,
    "Independent room heat balance.",
  );
  const bands = [
    { lowerZM: 0.5, upperZM: 1, inflowM3S: 0, outflowM3S: 0 },
    { lowerZM: 1, upperZM: 1.5, inflowM3S: 0, outflowM3S: 0 },
  ];
  let maxComponentMps = 0;
  for (const axis of AXES) {
    for (const value of s.velocity[axis]) {
      requireCase(Number.isFinite(value), "Nonfinite component.");
      maxComponentMps = Math.max(maxComponentMps, Math.abs(value));
    }
  }
  let netM3S = 0;
  for (let i = 0; i < grid.faceCounts.x; i++) {
    const face = grid.faceInfo("x", i);
    if (face.boundary !== "aperture") continue;
    const flow = face.areaM2 * s.velocity.x[i]!;
    const band = bands[face.centerM[2] < 1 ? 0 : 1]!;
    band.inflowM3S += Math.max(-flow, 0);
    band.outflowM3S += Math.max(flow, 0);
    netM3S += flow;
  }
  const inflowM3S = bands.reduce((sum, band) => sum + band.inflowM3S, 0);
  const outflowM3S = bands.reduce((sum, band) => sum + band.outflowM3S, 0);
  if (last !== null) {
    const p = last.projection;
    const f = p.finalVolumeFlow;
    const tolerance = p.volumeRoundoffToleranceM3S;
    requireCase(
      Math.abs(inflowM3S - f.inflowM3S) <= tolerance &&
        Math.abs(outflowM3S - f.outflowM3S) <= tolerance &&
        Math.abs(netM3S - f.netOutwardM3S) <= tolerance,
      "Independent face flux.",
    );
    requireCase(
      p.finalMaxDivergencePerS <= p.tolerancePerS &&
        last.momentum.maxCourant <= 1 &&
        last.thermalAdvection.maxCourant <= 1,
      "Residual or CFL.",
    );
  }
  return {
    timeS: s.elapsedS,
    inflowM3S,
    outflowM3S,
    netM3S,
    bands,
    grossInflowM3: b.grossInflowM3,
    apertureHeatJ: b.apertureThermalEnergyJ,
    netVolumeM3: b.netOutwardM3,
    meanK: s.meanTemperatureK,
    minK: s.minTemperatureK,
    maxK: s.maxTemperatureK,
    maxComponentMps,
    kineticEnergyJ: s.kineticEnergyJ,
    thermalRelativeError: b.thermalRelativeError,
    mechanicalErrorJ: b.mechanicalErrorJ,
    divergencePerS: last?.projection.finalMaxDivergencePerS ?? 0,
    dualDivergencePerS: last?.finalMaxDualDivergencePerS ?? 0,
    momentumCfl: last?.momentum.maxCourant ?? 0,
    thermalCfl: last?.thermalAdvection.maxCourant ?? 0,
    work: s.work,
  };
}

type Row = ReturnType<typeof observe>;
type Case = ReturnType<typeof runCase>;

function runCase(h: number, dtS: number, durationS: number, sampleS: number, supports: number[]) {
  const { building, scenario } = fixture(h, dtS, durationS);
  const sim = new FixedApertureConvectionSimulation(building, scenario, OPTIONS);
  const grid = sim.grid;
  requireCase(
    grid.spacingM.every((d) => d === h) && grid.aperture.areaM2 === 0.5,
    "Geometry changed.",
  );
  const rows: Row[] = [];
  const observations: Record<string, ApertureObservation[]> = {};
  for (const support of supports) observations[String(support)] = [];
  let maxDivergencePerS = 0;
  let maxDualDivergencePerS = 0;
  let maxThermalError = 0;
  let maxCfl = 0;
  const totalSteps = durationS / dtS;
  const sampleEvery = sampleS / dtS;
  requireCase(
    Number.isSafeInteger(totalSteps) && Number.isSafeInteger(sampleEvery),
    "Incompatible schedule.",
  );
  for (let step = 0; step <= totalSteps; step++) {
    if (step > 0) sim.advanceTo(step * dtS);
    const s = sim.snapshot();
    requireCase(
      s.elapsedS === step * dtS &&
        s.work.accepted === step &&
        s.work.attempts === step &&
        (step === 0 ? s.lastStep === null : s.lastStep?.dtS === dtS),
      "Unexpected adaptive step or physical clock.",
    );
    const row = observe(grid, s);
    maxDivergencePerS = Math.max(maxDivergencePerS, row.divergencePerS);
    maxDualDivergencePerS = Math.max(maxDualDivergencePerS, row.dualDivergencePerS);
    maxThermalError = Math.max(maxThermalError, Math.abs(row.thermalRelativeError));
    maxCfl = Math.max(maxCfl, row.momentumCfl, row.thermalCfl);
    if (step % sampleEvery === 0 || step === totalSteps) {
      rows.push(row);
      for (const support of supports) {
        observations[String(support)]!.push(restrictApertureObservation(grid, s, support / h));
      }
    }
  }
  const final = rows.at(-1)!;
  requireCase(
    final.grossInflowM3 > 0 && final.apertureHeatJ < 0 && final.kineticEnergyJ > 0,
    "Warm exchange not generated.",
  );
  return {
    h,
    dtS,
    shape: grid.shape,
    cells: grid.cellCount,
    apertureFaces: grid.aperture.faceCount,
    apertureAreaM2: grid.aperture.areaM2,
    totalSteps,
    rows,
    observations,
    maxDivergencePerS,
    maxDualDivergencePerS,
    maxThermalError,
    maxCfl,
  };
}

function difference(a: Case, b: Case, supportM: number, i: number) {
  const ra = a.rows[i]!;
  const rb = b.rows[i]!;
  requireCase(ra.timeS === rb.timeS, "Mismatched sample time.");
  const fields = compareApertureObservations(
    a.observations[String(supportM)]![i]!,
    b.observations[String(supportM)]![i]!,
  );
  return {
    ...fields,
    grossInflowDifferenceM3: Math.abs(ra.grossInflowM3 - rb.grossInflowM3),
    apertureHeatDifferenceJ: Math.abs(ra.apertureHeatJ - rb.apertureHeatJ),
    kineticEnergyDifferenceJ: Math.abs(ra.kineticEnergyJ - rb.kineticEnergyJ),
    bandFlowRmsM3S: Math.sqrt(
      ra.bands.reduce((sum, band, j) => {
        const other = rb.bands[j]!;
        return sum +
          (band.inflowM3S - other.inflowM3S) ** 2 +
          (band.outflowM3S - other.outflowM3S) ** 2;
      }, 0) / 4,
    ),
  };
}

type Difference = ReturnType<typeof difference>;

function ratios(a: Difference, b: Difference) {
  function ratio(x: number, y: number) {
    return y > 0 && Number.isFinite(x / y) ? x / y : null;
  }
  return {
    temperature: ratio(a.temperatureRmsK, b.temperatureRmsK),
    velocity: ratio(a.velocityRmsMps, b.velocityRmsMps),
    grossInflow: ratio(a.grossInflowDifferenceM3, b.grossInflowDifferenceM3),
    apertureHeat: ratio(a.apertureHeatDifferenceJ, b.apertureHeatDifferenceJ),
    kineticEnergy: ratio(a.kineticEnergyDifferenceJ, b.kineticEnergyDifferenceJ),
    bandFlow: ratio(a.bandFlowRmsM3S, b.bandFlowRmsM3S),
  };
}

/** Bounded pilot; no assumed convergence order or physical validation threshold. */
export function runApertureRefinement(suite: ApertureRefinementSuite) {
  if (suite !== "smoke" && suite !== "refinement") throw new RangeError("Unknown aperture suite.");
  const meshes = suite === "smoke" ? [0.5, 0.25] : [0.5, 0.25, 0.125];
  const durationS = suite === "smoke" ? 1 / 32 : 0.5;
  const sampleS = suite === "smoke" ? 1 / 64 : 0.125;
  const cases: Case[] = [];
  for (const h of meshes) {
    for (const dtS of STEPS) {
      cases.push(runCase(h, dtS, durationS, sampleS, meshes.filter((m) => m >= h)));
    }
  }
  const sampleCount = cases[0]!.rows.length;
  const spatial = [];
  const temporal = [];
  const spatialRatios = [];
  const temporalToSpatial = [];
  for (let i = 1; i < sampleCount; i++) {
    const timeS = cases[0]!.rows[i]!.timeS;
    for (let m = 0; m < meshes.length; m++) {
      const a = cases[2 * m]!;
      const b = cases[2 * m + 1]!;
      for (const supportM of meshes.slice(0, m + 1)) {
        temporal.push({ timeS, h: a.h, supportM, ...difference(a, b, supportM, i) });
      }
    }
    for (let d = 0; d < STEPS.length; d++) {
      const common = [];
      for (let m = 0; m < meshes.length - 1; m++) {
        const a = cases[2 * m + d]!;
        const b = cases[2 * (m + 1) + d]!;
        for (const supportM of meshes.slice(0, m + 1)) {
          const delta = difference(a, b, supportM, i);
          spatial.push({ timeS, dtS: a.dtS, coarseH: a.h, fineH: b.h, supportM, ...delta });
          if (supportM === meshes[0]) common.push(delta);
          if (d === 1) {
            const timeDelta = difference(cases[2 * (m + 1)]!, b, supportM, i);
            temporalToSpatial.push({
              timeS,
              coarseH: a.h,
              fineH: b.h,
              supportM,
              ...ratios(timeDelta, delta),
            });
          }
        }
      }
      if (common.length === 2) {
        spatialRatios.push({ timeS, dtS: STEPS[d], ...ratios(common[0]!, common[1]!) });
      }
    }
  }
  return {
    suite,
    configuration: { ...OPTIONS, durationS, sampleS, initialK: T0, exteriorK: EXTERIOR },
    cases: cases.map(({ observations: _observations, ...report }) => report),
    spatial,
    temporal,
    spatialRatios,
    temporalToSpatial,
  };
}
