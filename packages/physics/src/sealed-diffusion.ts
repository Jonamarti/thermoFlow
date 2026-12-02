import type { Axis, SealedMacGrid } from "../../mesh/src/index.js";
import { DRY_AIR_CV_J_KG_K, DRY_AIR_DENSITY_KG_M3 } from "./air-reference.js";

export interface DiffusionDiagnostics {
  readonly internalEnergyJ: number;
  readonly minTemperatureK: number;
  readonly maxTemperatureK: number;
  readonly meanTemperatureK: number;
  readonly boundaryThermalPowerW: 0;
}

export interface DiffusionStep {
  /** Caller-owned new field. The old field is never mutated. */
  readonly temperatureK: Float64Array;
  readonly diagnostics: DiffusionDiagnostics;
  readonly dtS: number;
  readonly maxStableStepS: number;
  readonly energyErrorJ: number;
  readonly relativeEnergyError: number;
}

export interface SealedDiffusion {
  readonly grid: SealedMacGrid;
  readonly conductivityWmK: number;
  readonly diffusivityM2S: number;
  readonly cellHeatCapacityJK: number;
  readonly maxStableStepS: number;
  diagnose(temperatureK: Float64Array): DiffusionDiagnostics;
  step(temperatureK: Float64Array, dtS: number): DiffusionStep;
}

const AXES = ["x", "y", "z"] as const satisfies readonly Axis[];
const VOLUMETRIC_HEAT_CAPACITY = DRY_AIR_DENSITY_KG_M3 * DRY_AIR_CV_J_KG_K;

function diagnoseField(
  field: Float64Array,
  cellCount: number,
  capacity: number,
): DiffusionDiagnostics {
  if (!(field instanceof Float64Array) || field.length !== cellCount) {
    throw new RangeError("Expected one Float64 temperature per cell.");
  }
  let min = Infinity;
  let max = -Infinity;
  let sum = 0;
  let correction = 0;
  for (const t of field) {
    if (!Number.isFinite(t) || t <= 0) throw new RangeError("Invalid cell temperature in K.");
    min = Math.min(min, t);
    max = Math.max(max, t);
    // Compensated sum of cell energies, in a fixed order.
    const adjusted = capacity * t - correction;
    const updated = sum + adjusted;
    correction = updated - sum - adjusted;
    sum = updated;
  }
  const mean = sum / (capacity * cellCount);
  if (!Number.isFinite(sum) || sum <= 0 || !Number.isFinite(mean) || mean <= 0) {
    throw new RangeError("Invalid thermal energy.");
  }
  return Object.freeze({
    internalEnergyJ: sum,
    minTemperatureK: min,
    maxTemperatureK: max,
    meanTemperatureK: mean,
    boundaryThermalPowerW: 0,
  });
}

/** Explicit, conservative, constant-property finite-volume diffusion on a sealed MAC grid. */
export function createSealedDiffusion(
  grid: SealedMacGrid,
  conductivityWmK: number,
): SealedDiffusion {
  if (!Number.isFinite(conductivityWmK) || conductivityWmK < 0) {
    throw new RangeError("Conductivity must be finite and nonnegative.");
  }
  const conductivity = conductivityWmK === 0 ? 0 : conductivityWmK;
  const capacity = VOLUMETRIC_HEAT_CAPACITY * grid.cellVolumeM3;
  const diffusivity = conductivity / VOLUMETRIC_HEAT_CAPACITY;
  if (!Number.isFinite(capacity) || capacity <= 0 || !Number.isFinite(diffusivity)) {
    throw new RangeError("Invalid thermal coefficient or heat capacity.");
  }
  if (conductivity > 0 && diffusivity === 0) {
    throw new RangeError("Diffusivity underflow.");
  }
  const rates: number[] = [];
  let maxRowSum = 0;
  for (const [normal, axis] of AXES.entries()) {
    const n = grid.shape[normal]!;
    const spacing = grid.spacingM[normal]!;
    const rate = n === 1 ? 0 : (conductivity * grid.faceAreasM2[axis]) / spacing / capacity;
    if (!Number.isFinite(rate) || (n > 1 && conductivity > 0 && rate <= 0)) {
      throw new RangeError("Invalid diffusion rate.");
    }
    rates.push(rate);
    maxRowSum += Math.min(2, n - 1) * rate;
  }
  if (!Number.isFinite(maxRowSum)) throw new RangeError("Diffusion rate overflow.");
  const maxStableStepS = maxRowSum === 0 ? Infinity : 1 / maxRowSum;
  if (maxStableStepS <= 0) throw new RangeError("Unrepresentable stable time step.");

  const diagnose = (field: Float64Array) => diagnoseField(field, grid.cellCount, capacity);
  const operator: SealedDiffusion = {
    grid,
    conductivityWmK: conductivity,
    diffusivityM2S: diffusivity,
    cellHeatCapacityJK: capacity,
    maxStableStepS,
    diagnose,
    step(field, dtS) {
      if (!Number.isFinite(dtS) || dtS < 0 || dtS > maxStableStepS) {
        throw new RangeError("Invalid or unstable diffusion time step.");
      }
      const before = diagnose(field);
      const next = new Float64Array(field);
      if (dtS > 0 && maxRowSum > 0) {
        const delta = new Float64Array(grid.cellCount);
        for (const [normal, axis] of AXES.entries()) {
          const weight = dtS * rates[normal]!;
          if (weight === 0) continue;
          for (let index = 0; index < grid.faceCounts[axis]; index++) {
            const face = grid.faceInfo(axis, index);
            const m = face.minusCell;
            const p = face.plusCell;
            if (m === null || p === null) continue;
            const change = weight * (field[p]! - field[m]!);
            delta[m] = delta[m]! + change;
            delta[p] = delta[p]! - change;
          }
        }
        for (let i = 0; i < next.length; i++) {
          next[i] = field[i]! + delta[i]!;
        }
      }
      const diagnostics = diagnose(next);
      const energyErrorJ = diagnostics.internalEnergyJ - before.internalEnergyJ;
      return Object.freeze({
        temperatureK: next,
        diagnostics,
        dtS: dtS === 0 ? 0 : dtS,
        maxStableStepS,
        energyErrorJ,
        relativeEnergyError: energyErrorJ / before.internalEnergyJ,
      });
    },
  };
  return Object.freeze(operator);
}
