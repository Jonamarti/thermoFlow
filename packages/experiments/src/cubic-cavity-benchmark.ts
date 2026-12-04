import {
  ADIABATIC_THERMAL_BOUNDARIES,
  scenarioBuildingKey,
  type BuildingDocument,
  type ThermalBoundarySet,
} from "../../domain/src/index.js";
import {
  SealedConvectionSimulation,
  diagnoseConvectionVelocityDissipation,
  type ConvectionSnapshot,
  type SealedConvectionOptions,
  type ThermalAdvectionScheme,
} from "../../simulation/src/index.js";
import { diagnoseDonorCellThermalMixing } from "./thermal-mixing-diagnostics.js";
import { estimateIsothermalXWallPower } from "./wall-reconstruction.js";
import { diagnoseVelocityPeakSampling } from "./velocity-peak-sampling.js";

const AXES = ["x", "y", "z"] as const;
const H = 1;
const T0 = 300;
const DELTA_T = 10;
const ALPHA = 1 / 64;
const PR = 0.71;
const RHO = 1.2;
const CV = 718;
const NU = PR * ALPHA;
const K = RHO * CV * ALPHA;
const BETA = 1 / T0;
const TIME_SCALE_S = H ** 2 / ALPHA;
const VELOCITY_SCALE_MPS = ALPHA / H;
const SAMPLE_INTERVAL = 1 / 16;
const POWER_SCALE_W = K * DELTA_T * H;
const REFERENCE = Object.freeze({
  1000: Object.freeze({ nusselt: 1.07, uMax: 3.54356, vMax: 0.17331, wMax: 3.54469 }),
  10000: Object.freeze({ nusselt: 2.0542, uMax: 16.71986, vMax: 2.15657, wMax: 18.98359 }),
});

export interface CubicCavityConfig {
  readonly thermalAdvectionScheme?: ThermalAdvectionScheme;
  readonly rayleigh: 1000 | 10000;
  readonly cellsPerAxis: 4 | 8 | 16;
  readonly stepsPerDiffusionTime: number;
  readonly durationDiffusionTimes: number;
}

function checkConfig(config: CubicCavityConfig) {
  const {
    rayleigh,
    cellsPerAxis: n,
    stepsPerDiffusionTime: steps,
    durationDiffusionTimes: duration,
  } = config;
  if (rayleigh !== 1000 && rayleigh !== 10000) throw new RangeError("Unsupported Rayleigh number.");
  if (n !== 4 && n !== 8 && n !== 16) throw new RangeError("Unsupported cavity mesh.");
  if (!Number.isInteger(steps) || steps < 256 || steps > 8192 || (steps & (steps - 1)) !== 0) {
    throw new RangeError("Expected dyadic steps per diffusion time, 256 to 8192.");
  }
  if (!Number.isInteger(duration * 16) || duration < SAMPLE_INTERVAL || duration > 2) {
    throw new RangeError("Expected duration in multiples of 1/16 diffusion time, up to 2.");
  }
  if (n ** 3 * steps * duration > 33_554_432) {
    throw new RangeError("Cavity experiment exceeds requested cell-step budget.");
  }
  const thermalAdvectionScheme =
    config.thermalAdvectionScheme === undefined ? "donor-cell" : config.thermalAdvectionScheme;
  if (thermalAdvectionScheme !== "donor-cell" && thermalAdvectionScheme !== "fct-ssprk2") {
    throw new RangeError("Unsupported cavity thermal advection scheme.");
  }
  return Object.freeze({ ...config, thermalAdvectionScheme });
}

function requireCase(condition: boolean, message: string): void {
  if (!condition) throw new Error("Cubic cavity: " + message);
}

function maxPositive(field: Float64Array): number {
  let maximum = 0;
  for (const value of field) {
    requireCase(Number.isFinite(value), "Nonfinite component.");
    maximum = Math.max(maximum, value);
  }
  return maximum;
}

function maxDifference(current: Float64Array, previous: Float64Array): number {
  requireCase(current.length === previous.length, "Inconsistent field shape.");
  let maximum = 0;
  for (let i = 0; i < current.length; i++) {
    maximum = Math.max(maximum, Math.abs(current[i]! - previous[i]!));
  }
  return maximum;
}

function observe(
  grid: SealedConvectionSimulation["grid"],
  state: ConvectionSnapshot,
  previous: ConvectionSnapshot | null,
) {
  const timeStar = state.elapsedS / TIME_SCALE_S;
  const interval = previous === null ? 0 : (state.elapsedS - previous.elapsedS) / TIME_SCALE_S;
  const nusseltHot = state.surfacePowerW.xMin / POWER_SCALE_W;
  const nusseltCold = -state.surfacePowerW.xMax / POWER_SCALE_W;
  const estimate = estimateIsothermalXWallPower(
    grid,
    state.temperatureK,
    K,
    T0 + DELTA_T / 2,
    T0 - DELTA_T / 2,
  );
  const reconstructedNusseltHot = estimate.xMinW / POWER_SCALE_W;
  const reconstructedNusseltCold = -estimate.xMaxW / POWER_SCALE_W;
  return {
    timeStar,
    elapsedS: state.elapsedS,
    nusseltHot,
    nusseltCold,
    reconstructedNusseltHot,
    reconstructedNusseltCold,
    thermalMixingScheme:
      state.configuration.thermalAdvectionScheme === "fct-ssprk2"
        ? "donor-cell-reference"
        : "donor-cell",
    ...diagnoseDonorCellThermalMixing(grid, state.temperatureK, state.velocity, ALPHA),
    nusseltImbalance: Math.abs(nusseltHot - nusseltCold) / Math.max(1, nusseltHot, nusseltCold),
    uMax: maxPositive(state.velocity.x) / VELOCITY_SCALE_MPS,
    vMax: maxPositive(state.velocity.y) / VELOCITY_SCALE_MPS,
    wMax: maxPositive(state.velocity.z) / VELOCITY_SCALE_MPS,
    temperatureRate:
      previous === null
        ? null
        : maxDifference(state.temperatureK, previous.temperatureK) / DELTA_T / interval,
    velocityRate:
      previous === null
        ? null
        : Math.max(
            ...AXES.map((axis) => maxDifference(state.velocity[axis], previous.velocity[axis])),
          ) /
          VELOCITY_SCALE_MPS /
          interval,
    minTemperatureK: state.minTemperatureK,
    maxTemperatureK: state.maxTemperatureK,
    meanTemperatureK: state.meanTemperatureK,
    internalEnergyJ: state.internalEnergyJ,
    netBoundaryEnergyJ: state.netBoundaryEnergyJ,
    energyErrorJ: state.energyErrorJ,
    relativeEnergyError: state.relativeEnergyError,
    maxDivergencePerS: state.lastStep?.projection.finalMaxDivergencePerS ?? 0,
    maxDualDivergencePerS: state.lastStep?.maxFinalDualDivergencePerS ?? 0,
    maxCourant: Math.max(
      state.lastStep?.momentum.maxCourant ?? 0,
      state.lastStep?.thermalAdvection.maxCourant ?? 0,
    ),
    massKg: state.massKg,
    massFlowKgS: state.massFlowKgS,
    accepted: state.work.accepted,
    attempts: state.work.attempts,
    pressureIterations: state.work.pressureIterations,
    pressureFaceVisits: state.work.pressureFaceVisits,
    lastDtS: state.lastStep?.dtS ?? 0,
    lastLimitedFaces:
      state.lastStep?.limitedCorrectionStages?.reduce(
        (sum, stage) => sum + stage.limitedFaces,
        0,
      ) ?? null,
  };
}

type Row = ReturnType<typeof observe>;

function eligible(row: Row): boolean {
  return (
    row.temperatureRate !== null &&
    row.temperatureRate <= 1e-4 &&
    row.velocityRate !== null &&
    row.velocityRate <= 1e-3 &&
    row.nusseltImbalance <= 1e-4
  );
}

function verify(simulation: SealedConvectionSimulation, s: ConvectionSnapshot): void {
  requireCase(
    s.massFlowKgS === 0 &&
      Math.abs(s.massKg - RHO * H ** 3) <= 1e-10 &&
      Math.abs(s.relativeEnergyError) <= 1e-10,
    "Mass or cumulative heat balance.",
  );
  requireCase(
    Math.abs(s.mechanicalBalance.errorJ) <=
      1e-10 *
        Math.max(
          s.mechanicalBalance.initialKineticEnergyJ,
          s.kineticEnergyJ,
          s.mechanicalBalance.absoluteExchangeJ,
        ),
    "Mechanical balance.",
  );
  requireCase(
    s.surfacePowerW.xMin >= 0 &&
      s.surfacePowerW.xMax <= 0 &&
      s.surfacePowerW.floor === 0 &&
      s.surfacePowerW.ceiling === 0 &&
      s.surfacePowerW.yMin === 0 &&
      s.surfacePowerW.yMax === 0,
    "Boundary heat signs.",
  );
  for (const temperature of s.temperatureK) {
    requireCase(
      Number.isFinite(temperature) &&
        temperature >= T0 - DELTA_T / 2 - 1e-6 &&
        temperature <= T0 + DELTA_T / 2 + 1e-6,
      "Temperature range.",
    );
  }
  for (const axis of AXES) {
    for (let i = 0; i < simulation.grid.faceCounts[axis]; i++) {
      const v = s.velocity[axis][i]!;
      requireCase(Number.isFinite(v), "Invalid velocity.");
      if (simulation.grid.faceInfo(axis, i).boundary === "sealed") {
        requireCase(v === 0, "Nonzero wall normal velocity.");
      }
    }
  }
  const last = s.lastStep;
  if (last !== null) {
    requireCase(
      last.projection.finalMaxDivergencePerS <= 5e-11 &&
        last.maxFinalDualDivergencePerS <= 1e-10 &&
        last.momentum.maxCourant <= 1 &&
        last.thermalAdvection.maxCourant <= 1,
      "Divergence or Courant bound.",
    );
  }
}

function observeFinalVelocity(
  simulation: SealedConvectionSimulation,
  state: ConvectionSnapshot,
  approximateSteady: boolean,
) {
  const peaks = diagnoseVelocityPeakSampling(simulation.grid, state.velocity);
  return Object.freeze({
    elapsedS: state.elapsedS,
    comparisonStatus: approximateSteady ? "steady-screening-only" : "transient-ineligible",
    dissipation: diagnoseConvectionVelocityDissipation(simulation.grid, state),
    peaks,
    bestLineVelocityStar: Object.freeze({
      x: peaks.x.bestLineValueMps / VELOCITY_SCALE_MPS,
      y: peaks.y.bestLineValueMps / VELOCITY_SCALE_MPS,
      z: peaks.z.bestLineValueMps / VELOCITY_SCALE_MPS,
    }),
  });
}

/** Fixed-horizon reference comparison; transient output cannot qualify as a steady benchmark. */
export function runCubicCavityBenchmark(
  input: CubicCavityConfig,
  includeFinalVelocityDiagnostics = false,
) {
  if (typeof includeFinalVelocityDiagnostics !== "boolean") {
    throw new RangeError("Invalid cavity velocity diagnostic selector.");
  }
  const config = checkConfig(input);
  const n = config.cellsPerAxis;
  const dtS = TIME_SCALE_S / config.stepsPerDiffusionTime;
  const durationS = TIME_SCALE_S * config.durationDiffusionTimes;
  const steps = config.stepsPerDiffusionTime * config.durationDiffusionTimes;
  const sampleEvery = config.stepsPerDiffusionTime * SAMPLE_INTERVAL;
  const gravityMps2 = (config.rayleigh * NU * ALPHA) / (BETA * DELTA_T * H ** 3);
  const building: BuildingDocument = {
    schemaVersion: 1,
    id: "cubic-cavity-reference",
    heightM: H,
    rooms: [{ id: "room", xM: 0, yM: 0, widthM: H, depthM: H }],
    openings: [],
  };
  const options: SealedConvectionOptions = {
    thermalAdvectionScheme: config.thermalAdvectionScheme,
    conductivityWmK: K,
    viscosityM2S: NU,
    referenceTemperatureK: T0,
    thermalExpansionPerK: BETA,
    gravityMps2,
  };
  const boundaries: ThermalBoundarySet = {
    schemaVersion: 1,
    surfaces: {
      ...ADIABATIC_THERMAL_BOUNDARIES.surfaces,
      xMin: { kind: "temperature", temperatureK: T0 + DELTA_T / 2 },
      xMax: { kind: "temperature", temperatureK: T0 - DELTA_T / 2 },
    },
  };
  const scenario = {
    schemaVersion: 1,
    buildingId: building.id,
    buildingKey: scenarioBuildingKey(building),
    roomTemperatures: [{ roomId: "room", temperatureK: T0 }],
    exteriorTemperatureK: T0,
    openingStates: [],
    mesh: { cellSizeM: H / n },
    time: { durationS, maxStepS: dtS },
  };
  const initial = Float64Array.from(
    { length: n ** 3 },
    (_, i) => T0 + DELTA_T * (0.5 - ((i % n) + 0.5) / n),
  );
  const simulation = new SealedConvectionSimulation(
    building,
    scenario,
    options,
    initial,
    undefined,
    {},
    boundaries,
  );
  requireCase(simulation.grid.cellCount === n ** 3, "Unexpected grid shape.");
  const start = simulation.snapshot();
  verify(simulation, start);
  const rows = [observe(simulation.grid, start, null)];
  requireCase(
    Math.abs(rows[0]!.nusseltHot - 1) <= 1e-10 &&
      Math.abs(rows[0]!.nusseltCold - 1) <= 1e-10 &&
      Math.abs(rows[0]!.reconstructedNusseltHot - 1) <= 1e-10 &&
      Math.abs(rows[0]!.reconstructedNusseltCold - 1) <= 1e-10 &&
      rows[0]!.uMax === 0 &&
      rows[0]!.vMax === 0 &&
      rows[0]!.wMax === 0,
    "Initial linear conduction reference.",
  );
  let previous = start;
  for (let i = 1; i <= steps; i++) {
    simulation.advanceTo(i * dtS);
    if (i % sampleEvery !== 0) continue;
    const state = simulation.snapshot();
    verify(simulation, state);
    requireCase(state.elapsedS === i * dtS, "Physical clock.");
    rows.push(observe(simulation.grid, state, previous));
    previous = state;
  }
  const final = rows.at(-1)!;
  const approximateSteady = rows.length >= 3 && rows.slice(-2).every(eligible);
  const reference = REFERENCE[config.rayleigh];
  const relativeDiscrepancies = {
    nusseltCold: (final.nusseltCold - reference.nusselt) / reference.nusselt,
    uMax: (final.uMax - reference.uMax) / reference.uMax,
    vMax: (final.vMax - reference.vMax) / reference.vMax,
    wMax: (final.wMax - reference.wMax) / reference.wMax,
  };
  const finalVelocityDiagnostics = includeFinalVelocityDiagnostics
    ? observeFinalVelocity(simulation, previous, approximateSteady)
    : null;
  return {
    ...(finalVelocityDiagnostics === null ? {} : { finalVelocityDiagnostics }),
    schemaVersion: 1,
    model: "sealed-3d-cubic-cavity",
    config,
    physical: {
      lengthM: H,
      densityKgM3: RHO,
      heatCapacityJKgK: CV,
      deltaTemperatureK: DELTA_T,
      diffusivityM2S: ALPHA,
      prandtl: PR,
      ...options,
      timeScaleS: TIME_SCALE_S,
      velocityScaleMps: VELOCITY_SCALE_MPS,
      powerScaleW: POWER_SCALE_W,
      requestedDtS: dtS,
    },
    reference: {
      doi: "10.1016/S0017-9310(00)00037-5",
      table: config.rayleigh === 1000 ? 3 : 4,
      spectralNodesPerAxis: 81,
      ...reference,
    },
    approximateSteady,
    comparisonStatus: approximateSteady ? "steady-screening-only" : "transient-ineligible",
    relativeDiscrepancies,
    // Postprocessing only: never replace conservative Nu or its acceptance metrics.
    reconstructedNusseltColdRelativeDiscrepancy:
      (final.reconstructedNusseltCold - reference.nusselt) / reference.nusselt,
    requestedSteps: steps,
    extraAcceptedSteps: final.accepted - steps,
    final,
    rows,
  };
}
