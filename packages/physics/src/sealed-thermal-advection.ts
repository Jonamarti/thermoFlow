import type { SealedMacGrid } from "../../mesh/src/index.js";
import { DRY_AIR_CV_J_KG_K, DRY_AIR_DENSITY_KG_M3 } from "./air-reference.js";
import { createSealedMacOperators, type MacFaceField } from "./sealed-mac-operators.js";

const AXES = ["x", "y", "z"] as const;
const VOLUMETRIC_HEAT_CAPACITY = DRY_AIR_DENSITY_KG_M3 * DRY_AIR_CV_J_KG_K;
const DIVERGENCE_ABSOLUTE_PER_S = 1e-10;
const DIVERGENCE_RELATIVE = 1e-10;
const MAX_VOLUME_IMBALANCE_FRACTION = 1e-10;
const ENERGY_RELATIVE_TOLERANCE = 1e-12;

export interface AdvectionDiagnostics {
  readonly dtS: number;
  readonly maxCourant: number;
  readonly maxDivergencePerS: number;
  readonly maxVolumeImbalanceFraction: number;
  readonly initialEnergyJ: number;
  readonly internalEnergyJ: number;
  readonly energyErrorJ: number;
  readonly relativeEnergyError: number;
  readonly minTemperatureK: number;
  readonly maxTemperatureK: number;
  readonly boundaryThermalPowerW: 0;
}

export interface AdvectionStep {
  readonly temperatureK: Float64Array;
  readonly diagnostics: AdvectionDiagnostics;
}

export interface SealedThermalAdvection {
  readonly grid: SealedMacGrid;
  readonly maxOutgoingRatePerS: number;
  readonly maxDivergencePerS: number;
  readonly maxCflStepS: number;
  readonly maxAllowedStepS: number;
  /** Instantaneous donor-cell internal-energy flux in the positive axis direction. */
  energyFluxWm2(temperatureK: Float64Array): MacFaceField;
  step(temperatureK: Float64Array, dtS: number): AdvectionStep;
}

function finite(value: number): number {
  if (!Number.isFinite(value)) throw new RangeError("Nonfinite thermal advection arithmetic.");
  return value === 0 ? 0 : value;
}

function maximumAbs(values: Float64Array): number {
  let maximum = 0;
  for (const value of values) maximum = Math.max(maximum, Math.abs(finite(value)));
  return maximum;
}

function boundedStep(rate: number, bound: number): number {
  if (rate === 0) return Infinity;
  const step = bound / rate;
  // Ensure the multiplication used by the step guard respects the exact numerical bound.
  return step * rate > bound ? step * (1 - Number.EPSILON) : step;
}

function summarize(field: Float64Array, count: number, capacity: number) {
  if (!(field instanceof Float64Array) || field.length !== count) {
    throw new RangeError("Expected one Float64 temperature per cell.");
  }
  let minimum = Infinity;
  let maximum = -Infinity;
  let energy = 0;
  let correction = 0;
  for (const value of field) {
    if (!Number.isFinite(value) || value <= 0) throw new RangeError("Invalid temperature in K.");
    minimum = Math.min(minimum, value);
    maximum = Math.max(maximum, value);
    const term = finite(capacity * value) - correction;
    const updated = finite(energy + term);
    correction = updated - energy - term;
    energy = updated;
  }
  if (energy <= 0) throw new RangeError("Unrepresentable thermal energy.");
  return { minimum, maximum, energy };
}

/** Conservative first-order donor-cell transport for a prescribed sealed MAC velocity. */
export function createSealedThermalAdvection(
  grid: SealedMacGrid,
  velocity: MacFaceField,
): SealedThermalAdvection {
  const op = createSealedMacOperators(grid);
  const maxDivergencePerS = maximumAbs(op.divergence(velocity));
  const rates = op.zeroFaceField();
  const outgoing = new Float64Array(grid.cellCount);
  for (const [normal, axis] of AXES.entries()) {
    const distance = grid.spacingM[normal]!;
    for (let index = 0; index < rates[axis].length; index++) {
      const face = grid.faceInfo(axis, index);
      const m = face.minusCell;
      const p = face.plusCell;
      if (m === null || p === null) continue;
      const speed = velocity[axis][index]!;
      const rate = finite(speed / distance);
      if (speed !== 0 && rate === 0) throw new RangeError("Unrepresentable advection rate.");
      rates[axis][index] = rate;
      const donor = rate >= 0 ? m : p;
      outgoing[donor] = finite(outgoing[donor]! + Math.abs(rate));
    }
  }
  const maxOutgoingRatePerS = maximumAbs(outgoing);
  if (maxDivergencePerS > DIVERGENCE_ABSOLUTE_PER_S + DIVERGENCE_RELATIVE * maxOutgoingRatePerS) {
    throw new RangeError("Advection requires a near-solenoidal sealed velocity.");
  }
  const maxCflStepS = boundedStep(maxOutgoingRatePerS, 1);
  const maxAllowedStepS = Math.min(
    maxCflStepS,
    boundedStep(maxDivergencePerS, MAX_VOLUME_IMBALANCE_FRACTION),
  );
  const capacity = finite(VOLUMETRIC_HEAT_CAPACITY * grid.cellVolumeM3);
  if (capacity <= 0 || maxAllowedStepS <= 0) {
    throw new RangeError("Unrepresentable advection capacity or time bound.");
  }
  return Object.freeze({
    grid,
    maxOutgoingRatePerS,
    maxDivergencePerS,
    maxCflStepS,
    maxAllowedStepS,
    energyFluxWm2(field: Float64Array): MacFaceField {
      summarize(field, grid.cellCount, capacity);
      const flux = op.zeroFaceField();
      for (const axis of AXES) {
        for (let i = 0; i < rates[axis].length; i++) {
          const rate = rates[axis][i]!;
          if (rate === 0) continue;
          const face = grid.faceInfo(axis, i);
          const donor = rate > 0 ? face.minusCell : face.plusCell;
          if (donor === null) throw new Error("Nonzero sealed transfer.");
          const powerW = finite(capacity * field[donor]! * rate);
          flux[axis][i] = finite(powerW / face.areaM2);
        }
      }
      return flux;
    },
    step(field: Float64Array, dtS: number): AdvectionStep {
      if (!Number.isFinite(dtS) || dtS < 0 || dtS > maxAllowedStepS) {
        throw new RangeError("Invalid or unstable advection time step.");
      }
      const maxCourant = finite(dtS * maxOutgoingRatePerS);
      const imbalance = finite(dtS * maxDivergencePerS);
      if (maxCourant > 1 || imbalance > MAX_VOLUME_IMBALANCE_FRACTION) {
        throw new RangeError("Advection CFL or volume imbalance exceeded.");
      }
      const before = summarize(field, grid.cellCount, capacity);
      const next = new Float64Array(field);
      if (dtS > 0 && maxOutgoingRatePerS > 0) {
        for (let i = 0; i < next.length; i++) {
          const retained = 1 - dtS * outgoing[i]!;
          if (retained < 0) throw new RangeError("Negative advection retention weight.");
          next[i] = finite(retained * field[i]!);
        }
        for (const axis of AXES) {
          for (let index = 0; index < rates[axis].length; index++) {
            const rate = rates[axis][index]!;
            if (rate === 0) continue;
            const face = grid.faceInfo(axis, index);
            const m = face.minusCell;
            const p = face.plusCell;
            if (m === null || p === null) throw new Error("Nonzero sealed transfer.");
            const donor = rate > 0 ? m : p;
            const receiver = rate > 0 ? p : m;
            const transfer = finite(dtS * Math.abs(rate) * field[donor]!);
            next[receiver] = finite(next[receiver]! + transfer);
          }
        }
      }
      const after = summarize(next, grid.cellCount, capacity);
      const energyErrorJ = finite(after.energy - before.energy);
      const relativeEnergyError = finite(energyErrorJ / before.energy);
      const extremaMargin = finite((imbalance + 64 * Number.EPSILON) * before.maximum);
      if (
        Math.abs(relativeEnergyError) > ENERGY_RELATIVE_TOLERANCE ||
        before.minimum - after.minimum > extremaMargin ||
        after.maximum - before.maximum > extremaMargin
      ) {
        throw new RangeError("Advection failed energy or extrema verification.");
      }
      const diagnostics: AdvectionDiagnostics = Object.freeze({
        dtS: dtS === 0 ? 0 : dtS,
        maxCourant,
        maxDivergencePerS,
        maxVolumeImbalanceFraction: imbalance,
        initialEnergyJ: before.energy,
        internalEnergyJ: after.energy,
        energyErrorJ,
        relativeEnergyError,
        minTemperatureK: after.minimum,
        maxTemperatureK: after.maximum,
        boundaryThermalPowerW: 0,
      });
      return Object.freeze({ temperatureK: next, diagnostics });
    },
  });
}
