import type { SealedMacGrid } from "../../mesh/src/index.js";
import type { MacFaceField } from "./sealed-mac-operators.js";
import { createSealedThermalAdvection } from "./sealed-thermal-advection.js";

const AXES = ["x", "y", "z"] as const;
const ENERGY_RELATIVE_TOLERANCE = 1e-12;

export interface LimitedCorrectionDiagnostics {
  readonly requestedTransferK: number;
  readonly appliedTransferK: number;
  readonly limitedFaces: number;
}

export interface LimitedThermalStep {
  readonly temperatureK: Float64Array;
  readonly diagnostics: {
    readonly dtS: number;
    readonly maxCourant: number;
    readonly initialEnergyJ: number;
    readonly internalEnergyJ: number;
    readonly relativeEnergyError: number;
    readonly minTemperatureK: number;
    readonly maxTemperatureK: number;
    readonly boundaryThermalPowerW: 0;
    readonly stages: readonly LimitedCorrectionDiagnostics[];
  };
}

export interface SealedLimitedThermalAdvection {
  readonly grid: SealedMacGrid;
  readonly maxAllowedStepS: number;
  step(field: Float64Array, dtS: number): LimitedThermalStep;
}

function finite(value: number): number {
  if (!Number.isFinite(value)) throw new RangeError("Nonfinite limited advection arithmetic.");
  return value === 0 ? 0 : value;
}

function extrema(field: Float64Array): readonly [number, number] {
  let min = Infinity;
  let max = -Infinity;
  for (const value of field) {
    min = Math.min(min, value);
    max = Math.max(max, value);
  }
  return [min, max];
}

function verify(
  initialEnergyJ: number,
  finalEnergyJ: number,
  min: number,
  max: number,
  lower: number,
  upper: number,
): number {
  const relative = finite((finalEnergyJ - initialEnergyJ) / initialEnergyJ);
  const margin = 64 * Number.EPSILON * Math.max(Math.abs(lower), Math.abs(upper));
  if (
    Math.abs(relative) > ENERGY_RELATIVE_TOLERANCE ||
    lower - min > margin ||
    max - upper > margin
  ) {
    throw new RangeError("Limited advection failed energy or extrema verification.");
  }
  return relative;
}

/** Experimental frozen-carrier FCT/SSPRK2. Not selected by the coupled solver. */
export function createSealedLimitedThermalAdvection(
  grid: SealedMacGrid,
  velocity: MacFaceField,
): SealedLimitedThermalAdvection {
  // The reference operator validates the carrier, owns its rates and enforces CFL/imbalance.
  const low = createSealedThermalAdvection(grid, velocity);
  const capacity = low.maxOutgoingRatePerS === 0 ? 0 : grid.totalFaceCount;
  const minus = new Int32Array(capacity);
  const plus = new Int32Array(capacity);
  const rate = new Float64Array(capacity);
  let count = 0;
  for (const [normal, axis] of AXES.entries()) {
    for (let i = 0; i < velocity[axis].length; i++) {
      const speed = velocity[axis][i]!;
      if (speed === 0) continue;
      const face = grid.faceInfo(axis, i);
      if (face.minusCell === null || face.plusCell === null) {
        throw new RangeError("Nonzero sealed transfer.");
      }
      minus[count] = face.minusCell;
      plus[count] = face.plusCell;
      rate[count] = Math.abs(speed / grid.spacingM[normal]!);
      count++;
    }
  }

  function euler(field: Float64Array, dtS: number) {
    const reference = low.step(field, dtS);
    const next = reference.temperatureK;
    const [oldMin, oldMax] = extrema(field);
    const lower = Math.min(oldMin, reference.diagnostics.minTemperatureK);
    const upper = Math.max(oldMax, reference.diagnostics.maxTemperatureK);
    const positive = new Float64Array(grid.cellCount);
    const negative = new Float64Array(grid.cellCount);
    const correction = new Float64Array(count);
    let requestedTransferK = 0;
    for (let f = 0; f < count; f++) {
      const m = minus[f]!;
      const p = plus[f]!;
      const delta = finite(0.5 * dtS * rate[f]! * (field[p]! - field[m]!));
      correction[f] = delta;
      requestedTransferK = finite(requestedTransferK + Math.abs(delta));
      if (delta > 0) {
        negative[m] = finite(negative[m]! + delta);
        positive[p] = finite(positive[p]! + delta);
      } else {
        positive[m] = finite(positive[m]! - delta);
        negative[p] = finite(negative[p]! - delta);
      }
    }
    // Reuse the requested-correction arrays as limit ratios. Expand bounds only
    // to include the already-verified low-order value at each cell.
    for (let i = 0; i < next.length; i++) {
      const value = next[i]!;
      positive[i] =
        positive[i] === 0 ? 1 : Math.min(1, (Math.max(oldMax, value) - value) / positive[i]!);
      negative[i] =
        negative[i] === 0 ? 1 : Math.min(1, (value - Math.min(oldMin, value)) / negative[i]!);
    }
    let limitedFaces = 0;
    let appliedTransferK = 0;
    for (let f = 0; f < count; f++) {
      const delta = correction[f]!;
      if (delta === 0) continue;
      const m = minus[f]!;
      const p = plus[f]!;
      const factor =
        delta > 0 ? Math.min(negative[m]!, positive[p]!) : Math.min(positive[m]!, negative[p]!);
      if (factor < 1) limitedFaces++;
      const transfer = finite(factor * delta);
      appliedTransferK = finite(appliedTransferK + Math.abs(transfer));
      next[m] = finite(next[m]! - transfer);
      next[p] = finite(next[p]! + transfer);
    }
    // Validate without advancing, using the existing physical energy calculation.
    const checked = low.step(next, 0).diagnostics;
    verify(
      reference.diagnostics.initialEnergyJ,
      checked.internalEnergyJ,
      checked.minTemperatureK,
      checked.maxTemperatureK,
      lower,
      upper,
    );
    return {
      field: next,
      lower: Math.min(lower, checked.minTemperatureK),
      upper: Math.max(upper, checked.maxTemperatureK),
      correction: Object.freeze({ requestedTransferK, appliedTransferK, limitedFaces }),
    };
  }

  return Object.freeze({
    grid,
    maxAllowedStepS: low.maxAllowedStepS,
    step(field: Float64Array, dtS: number): LimitedThermalStep {
      if (!Number.isFinite(dtS) || dtS < 0 || dtS > low.maxAllowedStepS) {
        throw new RangeError("Invalid or unstable limited advection time step.");
      }
      const initial = low.step(field, 0).diagnostics;
      let next: Float64Array = new Float64Array(field);
      const stages: LimitedCorrectionDiagnostics[] = [];
      let lower = initial.minTemperatureK;
      let upper = initial.maxTemperatureK;
      if (dtS > 0 && count > 0) {
        const first = euler(field, dtS);
        const second = euler(first.field, dtS);
        for (let i = 0; i < next.length; i++) {
          next[i] = finite(0.5 * field[i]! + 0.5 * second.field[i]!);
        }
        stages.push(first.correction, second.correction);
        lower = 0.5 * lower + 0.5 * second.lower;
        upper = 0.5 * upper + 0.5 * second.upper;
      } else {
        // Even a zero-carrier step must obey the reference time-step contract.
        next = low.step(field, dtS).temperatureK;
      }
      const checked = low.step(next, 0).diagnostics;
      const relativeEnergyError = verify(
        initial.internalEnergyJ,
        checked.internalEnergyJ,
        checked.minTemperatureK,
        checked.maxTemperatureK,
        lower,
        upper,
      );
      return Object.freeze({
        temperatureK: next,
        diagnostics: Object.freeze({
          dtS: dtS === 0 ? 0 : dtS,
          maxCourant: finite(dtS * low.maxOutgoingRatePerS),
          initialEnergyJ: initial.internalEnergyJ,
          internalEnergyJ: checked.internalEnergyJ,
          relativeEnergyError,
          minTemperatureK: checked.minTemperatureK,
          maxTemperatureK: checked.maxTemperatureK,
          boundaryThermalPowerW: 0 as const,
          stages: Object.freeze(stages),
        }),
      });
    },
  });
}
