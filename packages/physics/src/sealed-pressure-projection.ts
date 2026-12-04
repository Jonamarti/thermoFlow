import type { SealedMacGrid } from "../../mesh/src/index.js";
import { createSealedMacOperators, type MacFaceField } from "./sealed-mac-operators.js";
import {
  MAX_PRESSURE_TRANSFORM_TERMS,
  solveSeparablePressure,
} from "./sealed-pressure-separable.js";
import {
  MAX_PRESSURE_FFT_WORK_UNITS,
  solveFastSeparablePressure,
  validateFastPressureGrid,
} from "./sealed-pressure-fast.js";

export const MAX_PRESSURE_ITERATIONS = 1000;
export const MAX_PRESSURE_FACE_VISITS = 20_000_000;
export const PRESSURE_ABSOLUTE_TOLERANCE_PER_S = 1e-10;
export const PRESSURE_RELATIVE_TOLERANCE = 1e-10;

const AXES = ["x", "y", "z"] as const;

export interface ProjectionOptions {
  readonly maxIterations?: number;
  readonly maxFaceVisits?: number;
  /** Optional stricter absolute cap; never relaxes the default acceptance. */
  readonly absoluteToleranceCapPerS?: number;
}

export interface ProjectionDiagnostics {
  readonly iterations: number;
  readonly matrixFaceVisits: number;
  readonly tolerancePerS: number;
  readonly initialMaxDivergencePerS: number;
  readonly finalMaxDivergencePerS: number;
  readonly maxTrueResidualPerS: number;
  readonly rhsMeanCorrectionPerS: number;
  readonly rhsCompatibilityTolerancePerS: number;
  readonly pressureMeanPa: number;
  readonly volumeImbalanceM3S: number;
  readonly initialKineticEnergyJ: number;
  readonly finalKineticEnergyJ: number;
}

export interface PressureProjection {
  readonly velocity: MacFaceField;
  readonly pressurePa: Float64Array;
  readonly correctionPotentialM2S: Float64Array;
  readonly diagnostics: ProjectionDiagnostics;
}

export interface SeparableProjectionOptions extends ProjectionOptions {
  readonly maxTransformTerms?: number;
}

export interface SeparablePressureProjection extends PressureProjection {
  /** Direct basis/transform/modal terms; not comparable to matrix face visits. */
  readonly transformTerms: number;
}

export interface FastSeparableProjectionOptions extends ProjectionOptions {
  readonly maxFftWorkUnits?: number;
}

export interface FastSeparablePressureProjection extends PressureProjection {
  readonly fftWorkUnits: number;
}

interface SeparableWork {
  readonly fast?: true;
  readonly maxTerms: number;
  terms: number;
}

function finite(value: number): number {
  if (!Number.isFinite(value)) throw new RangeError("Nonfinite pressure projection arithmetic.");
  return value === 0 ? 0 : value;
}

function normInf(values: Float64Array): number {
  let largest = 0;
  for (const value of values) largest = Math.max(largest, Math.abs(finite(value)));
  return largest;
}

function mean(values: Float64Array): number {
  const scale = normInf(values);
  if (scale === 0) return 0;
  let sum = 0;
  let correction = 0;
  for (const value of values) {
    const term = value / scale - correction;
    const updated = sum + term;
    correction = updated - sum - term;
    sum = updated;
  }
  return finite((sum / values.length) * scale);
}

function center(values: Float64Array): number {
  const average = mean(values);
  for (let i = 0; i < values.length; i++) values[i] = finite(values[i]! - average);
  return average;
}

function dot(a: Float64Array, b: Float64Array): number {
  let sum = 0;
  let correction = 0;
  for (let i = 0; i < a.length; i++) {
    const term = finite(a[i]! * b[i]!) - correction;
    const updated = finite(sum + term);
    correction = updated - sum - term;
    sum = updated;
  }
  return sum;
}

function difference(a: Float64Array, b: Float64Array): Float64Array<ArrayBuffer> {
  return a.map((v, i) => finite(v - b[i]!));
}

function checkedLimit(value: number | undefined, maximum: number): number {
  const limit = value === undefined ? maximum : value;
  if (!Number.isSafeInteger(limit) || limit < 1 || limit > maximum) {
    throw new RangeError("Invalid pressure work limit.");
  }
  return limit;
}

function kineticEnergy(field: MacFaceField, mass: number): number {
  let squareSum = 0;
  for (const axis of AXES) squareSum = finite(squareSum + dot(field[axis], field[axis]));
  return finite(0.5 * mass * squareSum);
}

/** Project a sealed predictor without mutating it or advancing simulation time. */
export function projectSealedVelocity(
  grid: SealedMacGrid,
  predictor: MacFaceField,
  dtS: number,
  densityKgM3: number,
  options: ProjectionOptions = {},
): PressureProjection {
  return project(grid, predictor, dtS, densityKgM3, options);
}

/** Explicit isolated direct reference; the coupled clock continues to use CG. */
export function projectSealedVelocitySeparable(
  grid: SealedMacGrid,
  predictor: MacFaceField,
  dtS: number,
  densityKgM3: number,
  options: SeparableProjectionOptions = {},
): SeparablePressureProjection {
  const work = {
    maxTerms: checkedLimit(options.maxTransformTerms, MAX_PRESSURE_TRANSFORM_TERMS),
    terms: 0,
  };
  const result = project(grid, predictor, dtS, densityKgM3, options, work);
  return Object.freeze({ ...result, transformTerms: work.terms });
}

/** Experimental fast isolated reference; no change to the coupled method selector. */
export function projectSealedVelocityFastSeparable(
  grid: SealedMacGrid,
  predictor: MacFaceField,
  dtS: number,
  densityKgM3: number,
  options: FastSeparableProjectionOptions = {},
): FastSeparablePressureProjection {
  validateFastPressureGrid(grid);
  const work = {
    fast: true as const,
    maxTerms: checkedLimit(options.maxFftWorkUnits, MAX_PRESSURE_FFT_WORK_UNITS),
    terms: 0,
  };
  const result = project(grid, predictor, dtS, densityKgM3, options, work);
  return Object.freeze({ ...result, fftWorkUnits: work.terms });
}

function project(
  grid: SealedMacGrid,
  predictor: MacFaceField,
  dtS: number,
  densityKgM3: number,
  options: ProjectionOptions,
  separable?: SeparableWork,
): PressureProjection {
  if (!Number.isFinite(dtS) || dtS <= 0 || !Number.isFinite(densityKgM3) || densityKgM3 <= 0) {
    throw new RangeError("Pressure projection requires positive finite time and density.");
  }
  const pressureScale = finite(densityKgM3 / dtS);
  const cellMass = finite(densityKgM3 * grid.cellVolumeM3);
  if (pressureScale <= 0 || cellMass <= 0) {
    throw new RangeError("Unrepresentable pressure scale or cell mass.");
  }
  const maxIterations = checkedLimit(options.maxIterations, MAX_PRESSURE_ITERATIONS);
  const maxFaceVisits = checkedLimit(options.maxFaceVisits, MAX_PRESSURE_FACE_VISITS);
  const op = createSealedMacOperators(grid);
  const initialDivergence = op.divergence(predictor);
  const initialNorm = normInf(initialDivergence);
  const cap = options.absoluteToleranceCapPerS;
  if (
    cap !== undefined &&
    (!Number.isFinite(cap) || cap <= 0 || cap > PRESSURE_ABSOLUTE_TOLERANCE_PER_S)
  ) {
    throw new RangeError("Invalid absolute pressure tolerance cap.");
  }
  const tolerance = Math.min(
    PRESSURE_ABSOLUTE_TOLERANCE_PER_S + PRESSURE_RELATIVE_TOLERANCE * initialNorm,
    cap ?? Infinity,
  );
  const rhs = initialDivergence.map((v) => -v);
  const compatible = new Float64Array(rhs);
  const rhsMean = center(compatible);
  // D accumulates up to six face rates per cell. Cancellation can make ||D u||
  // tiny even when those rates are large (e.g. a second projection).
  let maxFaceRatePerS = 0;
  for (const [normal, axis] of AXES.entries()) {
    const distance = grid.spacingM[normal]!;
    for (const speed of predictor[axis]) {
      maxFaceRatePerS = Math.max(maxFaceRatePerS, Math.abs(finite(speed / distance)));
    }
  }
  const rhsCompatibilityTolerancePerS =
    64 * Number.EPSILON * Math.max(initialNorm, maxFaceRatePerS);
  if (Math.abs(rhsMean) > rhsCompatibilityTolerancePerS) {
    throw new RangeError("Incompatible sealed pressure right-hand side.");
  }

  const q = new Float64Array(grid.cellCount);
  let iterations = 0;
  let matrixFaceVisits = 0;
  const apply = (values: Float64Array): Float64Array => {
    matrixFaceVisits += 2 * grid.totalFaceCount;
    if (matrixFaceVisits > maxFaceVisits) {
      throw new RangeError("Pressure matrix work budget exceeded.");
    }
    return op.negativeLaplacian(values);
  };
  let trueResidual = new Float64Array(rhs);

  if (initialNorm > tolerance && separable !== undefined) {
    const direct = separable.fast
      ? solveFastSeparablePressure(grid, compatible, separable.maxTerms)
      : solveSeparablePressure(grid, compatible, separable.maxTerms);
    separable.terms = direct.transformTerms;
    q.set(direct.q);
    center(q);
    trueResidual = difference(rhs, apply(q));
    if (normInf(trueResidual) > tolerance / 2) {
      throw new RangeError("Separable pressure projection failed true residual check.");
    }
  } else if (initialNorm > tolerance) {
    let residual = new Float64Array(compatible);
    let direction = new Float64Array(residual);
    let rr = dot(residual, residual);
    for (;;) {
      if (iterations >= maxIterations)
        throw new RangeError("Pressure projection did not converge.");
      const ad = apply(direction);
      const denominator = dot(direction, ad);
      if (denominator <= 0 || rr <= 0)
        throw new RangeError("Pressure conjugate gradient breakdown.");
      const alpha = finite(rr / denominator);
      if (alpha <= 0) throw new RangeError("Unrepresentable pressure iteration.");
      for (let i = 0; i < q.length; i++) {
        q[i] = finite(q[i]! + alpha * direction[i]!);
        residual[i] = finite(residual[i]! - alpha * ad[i]!);
      }
      center(q);
      center(residual);
      iterations++;
      if (normInf(residual) <= tolerance / 4) {
        trueResidual = difference(rhs, apply(q));
        if (normInf(trueResidual) <= tolerance / 2) break;
        // Restart with the true, gauge-compatible residual if the recurrence drifted.
        residual = new Float64Array(trueResidual);
        center(residual);
        direction = new Float64Array(residual);
        rr = dot(residual, residual);
      } else {
        const nextRR = dot(residual, residual);
        const beta = finite(nextRR / rr);
        for (let i = 0; i < direction.length; i++) {
          direction[i] = finite(residual[i]! + beta * direction[i]!);
        }
        center(direction);
        rr = nextRR;
      }
    }
  }

  const gradient = op.gradient(q);
  const velocity = Object.freeze({
    x: difference(predictor.x, gradient.x),
    y: difference(predictor.y, gradient.y),
    z: difference(predictor.z, gradient.z),
  });
  const correctedDivergence = op.divergence(velocity);
  const finalNorm = normInf(correctedDivergence);
  const residualNorm = normInf(trueResidual);
  if (finalNorm > tolerance || residualNorm > tolerance) {
    throw new RangeError("Pressure projection failed final divergence or residual check.");
  }
  const before = kineticEnergy(predictor, cellMass);
  const after = kineticEnergy(velocity, cellMass);
  if (after - before > PRESSURE_RELATIVE_TOLERANCE * before) {
    throw new RangeError("Pressure projection increased discrete kinetic energy.");
  }
  const pressurePa = q.map((v) => finite(v * pressureScale));
  const diagnostics: ProjectionDiagnostics = Object.freeze({
    iterations,
    matrixFaceVisits,
    tolerancePerS: tolerance,
    initialMaxDivergencePerS: initialNorm,
    finalMaxDivergencePerS: finalNorm,
    maxTrueResidualPerS: residualNorm,
    rhsMeanCorrectionPerS: rhsMean,
    rhsCompatibilityTolerancePerS,
    pressureMeanPa: mean(pressurePa),
    volumeImbalanceM3S: finite(mean(correctedDivergence) * grid.cellCount * grid.cellVolumeM3),
    initialKineticEnergyJ: before,
    finalKineticEnergyJ: after,
  });
  return Object.freeze({ velocity, pressurePa, correctionPotentialM2S: q, diagnostics });
}
