import { scenarioBuildingKey, type BuildingDocument } from "../../domain/src/index.js";
import { SealedDiffusionSimulation, type DiffusionSnapshot } from "../../simulation/src/index.js";
import { getTemplate } from "../../templates/src/index.js";
import {
  parseDiffusionBenchmarkConfig,
  type DiffusionBenchmarkConfig,
} from "./diffusion-config.js";

const REFERENCE_RHO_CV = 861.6; // Independent specified reference: 1.2 * 718 J/(m3 K).
const ENERGY_TOLERANCE = 1e-12;
const TEMPERATURE_TOLERANCE_K = 1e-10;
const MAX_CELL_UPDATES = 2_000_000;
const CROSS_SECTION_M = 0.01;

type Reference = "uniform" | "continuous" | "semi-discrete";

interface CasePlan {
  readonly id: string;
  readonly reference: Reference;
  readonly cellsX: number;
  readonly cellSizeM: number;
  readonly steps: number;
  readonly expectedCells: number;
}

function plans(c: DiffusionBenchmarkConfig): CasePlan[] {
  const h = c.uniformCellSizeM;
  const uniformCells = Math.ceil(4 / h) * Math.ceil(3 / h) * Math.ceil(2.6 / h);
  const result: CasePlan[] = [
    {
      id: "uniform-3d",
      reference: "uniform",
      cellsX: Math.ceil(4 / h),
      cellSizeM: h,
      steps: c.uniformSteps,
      expectedCells: uniformCells,
    },
  ];
  for (const factor of [1, 2, 4]) {
    const n = factor * c.spatialCoarseCells;
    result.push({
      id: "spatial-" + n,
      reference: "continuous",
      cellsX: n,
      cellSizeM: 1 / n,
      steps: n * n,
      expectedCells: n,
    });
  }
  for (const factor of [1, 2, 4]) {
    const steps = factor * c.temporalCoarseSteps;
    result.push({
      id: "temporal-" + steps,
      reference: "semi-discrete",
      cellsX: c.temporalCells,
      cellSizeM: 1 / c.temporalCells,
      steps,
      expectedCells: c.temporalCells,
    });
  }
  if (result.reduce((sum, p) => sum + p.steps * p.expectedCells, 0) > MAX_CELL_UPDATES) {
    throw new RangeError("Benchmark exceeds total cell-update budget.");
  }
  return result;
}

function lineBuilding(): BuildingDocument {
  return {
    schemaVersion: 1,
    id: "benchmark-neumann-line",
    heightM: CROSS_SECTION_M,
    rooms: [{ id: "line", xM: 0, yM: 0, widthM: 1, depthM: CROSS_SECTION_M }],
    openings: [],
  };
}

function referenceField(c: DiffusionBenchmarkConfig, p: CasePlan, elapsedS: number): Float64Array {
  if (p.reference === "uniform") {
    return new Float64Array(p.expectedCells).fill(c.meanTemperatureK);
  }
  const n = p.cellsX;
  const alpha = c.conductivityWmK / REFERENCE_RHO_CV;
  const angle = Math.PI / (2 * n);
  const average = Math.sin(angle) / angle;
  const rate =
    p.reference === "continuous" ? alpha * Math.PI ** 2 : 4 * alpha * n ** 2 * Math.sin(angle) ** 2;
  const amplitude = c.amplitudeK * average * Math.exp(-rate * elapsedS);
  return Float64Array.from(
    { length: n },
    (_, i) => c.meanTemperatureK + amplitude * Math.cos((Math.PI * (i + 0.5)) / n),
  );
}

function rms(field: Float64Array, reference: Float64Array): number {
  if (field.length !== reference.length) throw new Error("Reference field size mismatch.");
  let sum = 0;
  for (let i = 0; i < field.length; i++) sum += (field[i]! - reference[i]!) ** 2;
  return Math.sqrt(sum / field.length);
}

function checkSnapshot(
  s: DiffusionSnapshot,
  c: DiffusionBenchmarkConfig,
  p: CasePlan,
  sample: number,
  initialEnergyJ: number,
) {
  const expectedSteps = (p.steps * sample) / 2;
  const dtS = c.durationS / p.steps;
  if (s.substeps !== expectedSteps || s.elapsedS !== (sample * c.durationS) / 2) {
    throw new Error("Benchmark schedule differs from the requested refinement: " + p.id);
  }
  if (
    s.maxUsedStepS > s.effectiveMaxStepS ||
    (sample > 0 && Math.abs(s.lastStepS / dtS - 1) > ENERGY_TOLERANCE) ||
    s.boundaryThermalPowerW !== 0 ||
    Math.abs(s.internalEnergyJ / initialEnergyJ - 1) > ENERGY_TOLERANCE ||
    Math.abs(s.relativeEnergyError) > ENERGY_TOLERANCE ||
    s.maxAbsStepRelativeEnergyError > ENERGY_TOLERANCE ||
    Math.abs(s.meanTemperatureK - c.meanTemperatureK) > TEMPERATURE_TOLERANCE_K ||
    s.minTemperatureK < c.meanTemperatureK - c.amplitudeK - TEMPERATURE_TOLERANCE_K ||
    s.maxTemperatureK > c.meanTemperatureK + c.amplitudeK + TEMPERATURE_TOLERANCE_K
  ) {
    throw new Error("Benchmark conservation, extrema or stability regression: " + p.id);
  }
  const rmsErrorK = rms(s.temperatureK, referenceField(c, p, s.elapsedS));
  if (!Number.isFinite(rmsErrorK) || (p.reference === "uniform" && rmsErrorK !== 0)) {
    throw new Error("Benchmark reference regression: " + p.id);
  }
  return {
    caseId: p.id,
    reference: p.reference,
    cells: p.expectedCells,
    elapsedS: s.elapsedS,
    substeps: s.substeps,
    lastStepS: s.lastStepS,
    maxUsedStepS: s.maxUsedStepS,
    maxStableStepS: s.maxStableStepS,
    minTemperatureK: s.minTemperatureK,
    maxTemperatureK: s.maxTemperatureK,
    meanTemperatureK: s.meanTemperatureK,
    internalEnergyJ: s.internalEnergyJ,
    energyErrorJ: s.energyErrorJ,
    relativeEnergyError: s.relativeEnergyError,
    maxAbsStepRelativeEnergyError: s.maxAbsStepRelativeEnergyError,
    boundaryThermalPowerW: s.boundaryThermalPowerW,
    rmsErrorK,
  };
}

function runCase(c: DiffusionBenchmarkConfig, p: CasePlan) {
  const sealed = getTemplate("sealed-room-v1");
  const uniform = p.reference === "uniform";
  const building = uniform ? sealed.building : lineBuilding();
  const expectedVolume = uniform ? 31.2 : CROSS_SECTION_M ** 2;
  const roomId = uniform ? "room-01" : "line";
  // A tiny cap slack avoids an extra ceil() substep from division roundoff.
  // Actual step count, dt and solver stability are checked independently below.
  const maxStepS = (c.durationS / p.steps) * (1 + 1e-12);
  const scenario = {
    ...sealed.scenario,
    buildingId: building.id,
    buildingKey: scenarioBuildingKey(building),
    roomTemperatures: [{ roomId, temperatureK: c.meanTemperatureK }],
    exteriorTemperatureK: c.exteriorTemperatureK,
    openingStates: uniform ? sealed.scenario.openingStates : [],
    mesh: { cellSizeM: p.cellSizeM },
    time: { durationS: c.durationS, maxStepS },
  };
  const simulation = new SealedDiffusionSimulation(
    building,
    scenario,
    c.conductivityWmK,
    uniform ? undefined : referenceField(c, p, 0),
  );
  const grid = simulation.grid;
  if (
    grid.cellCount !== p.expectedCells ||
    grid.shape[0] !== p.cellsX ||
    Math.abs((grid.cellCount * grid.cellVolumeM3) / expectedVolume - 1) > ENERGY_TOLERANCE
  ) {
    throw new Error("Benchmark geometry differs from independent reference.");
  }
  const initialEnergyJ = REFERENCE_RHO_CV * expectedVolume * c.meanTemperatureK;
  const rows = [];
  for (const sample of [0, 1, 2]) {
    simulation.advanceTo((sample * c.durationS) / 2);
    const s = simulation.snapshot();
    rows.push(checkSnapshot(s, c, p, sample, initialEnergyJ));
  }
  return {
    id: p.id,
    reference: p.reference,
    shape: grid.shape,
    spacingM: grid.spacingM,
    expectedSteps: p.steps,
    rows,
    finalTemperatureK: Array.from(simulation.snapshot().temperatureK),
  };
}

function ratios(errors: readonly number[], min: number, max: number): number[] {
  const result = errors.slice(1).map((error, i) => errors[i]! / error);
  if (result.some((ratio) => !Number.isFinite(ratio) || ratio < min || ratio > max)) {
    throw new Error(
      "Diffusion convergence regression: " + JSON.stringify({ errors, ratios: result }),
    );
  }
  return result;
}

/** Deterministic reference suite. Throws on failure; no I/O or wall-clock dependencies. */
export function runDiffusionBenchmark(input: unknown) {
  const config = parseDiffusionBenchmarkConfig(input);
  const cases = plans(config).map((p) => runCase(config, p));
  const rows = cases.flatMap((c) => c.rows);
  const spatialErrorsK = cases
    .filter((c) => c.reference === "continuous")
    .map((c) => c.rows[2]!.rmsErrorK);
  const temporalErrorsK = cases
    .filter((c) => c.reference === "semi-discrete")
    .map((c) => c.rows[2]!.rmsErrorK);
  const spatialRatios = ratios(spatialErrorsK, 3.5, 4.5);
  const temporalRatios = ratios(temporalErrorsK, 1.8, 2.2);
  return {
    schemaVersion: 1,
    model: "sealed-diffusion-finite-volume",
    config,
    metrics: {
      cases: cases.length,
      samples: rows.length,
      totalSubsteps: cases.reduce((sum, c) => sum + c.expectedSteps, 0),
      cellUpdates: cases.reduce((sum, c) => sum + c.expectedSteps * c.rows[0]!.cells, 0),
      maxAbsEnergyErrorJ: Math.max(...rows.map((r) => Math.abs(r.energyErrorJ))),
      maxAbsRelativeEnergyError: Math.max(...rows.map((r) => Math.abs(r.relativeEnergyError))),
      maxAbsStepRelativeEnergyError: Math.max(...rows.map((r) => r.maxAbsStepRelativeEnergyError)),
      uniformTemperatureDriftK: Math.max(...cases[0]!.rows.map((r) => r.rmsErrorK)),
      spatialErrorsK,
      spatialRatios,
      temporalErrorsK,
      temporalRatios,
    },
    cases,
  };
}
