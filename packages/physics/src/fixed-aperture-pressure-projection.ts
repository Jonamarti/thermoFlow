import type { FixedApertureMacGrid, FixedMultiApertureMacGrid } from "../../mesh/src/index.js";
import {
  type ApertureVolumeFlow,
  createFixedApertureMacOperators,
  createFixedMultiApertureMacOperators,
  type MixedApertureMacOperators,
  type OpenMacGrid,
  type OpeningVolumeFlow,
} from "./fixed-aperture-mac-operators.js";
import type { MacFaceField } from "./sealed-mac-operators.js";
import {
  MAX_PRESSURE_FACE_VISITS,
  MAX_PRESSURE_ITERATIONS,
  PRESSURE_ABSOLUTE_TOLERANCE_PER_S,
  PRESSURE_RELATIVE_TOLERANCE,
  type ProjectionOptions,
} from "./sealed-pressure-projection.js";

const AXES = ["x", "y", "z"] as const;

export interface FixedApertureProjectionDiagnostics {
  readonly iterations: number;
  readonly matrixFaceVisits: number;
  readonly tolerancePerS: number;
  readonly initialMaxDivergencePerS: number;
  readonly finalMaxDivergencePerS: number;
  readonly maxTrueResidualPerS: number;
  /** Reported for comparison only: never subtracted from the open RHS. */
  readonly rhsMeanPerS: number;
  readonly pressureMeanPa: number;
  readonly initialVolumeFlow: ApertureVolumeFlow;
  readonly finalVolumeFlow: ApertureVolumeFlow;
  readonly integratedDivergenceM3S: number;
  readonly volumeBalanceErrorM3S: number;
  readonly volumeRoundoffToleranceM3S: number;
  readonly maxNetVolumeImbalanceM3S: number;
  readonly initialKineticEnergyJ: number;
  readonly finalKineticEnergyJ: number;
  readonly correctionKineticEnergyJ: number;
  readonly residualWorkJ: number;
  readonly energyIdentityErrorJ: number;
}

export interface FixedAperturePressureProjection {
  readonly velocity: MacFaceField;
  readonly pressurePa: Float64Array;
  readonly correctionPotentialM2S: Float64Array;
  readonly diagnostics: FixedApertureProjectionDiagnostics;
}

export interface FixedMultiApertureProjectionDiagnostics
  extends FixedApertureProjectionDiagnostics {
  readonly initialVolumeFlowByOpening: readonly OpeningVolumeFlow[];
  readonly finalVolumeFlowByOpening: readonly OpeningVolumeFlow[];
}

export interface FixedMultiAperturePressureProjection extends FixedAperturePressureProjection {
  readonly diagnostics: FixedMultiApertureProjectionDiagnostics;
}

function finite(value: number): number {
  if (!Number.isFinite(value)) throw new RangeError("Nonfinite open pressure arithmetic.");
  return value === 0 ? 0 : value;
}

function positive(value: number): number {
  if (!Number.isFinite(value) || value <= 0) {
    throw new RangeError("Open pressure projection requires positive finite scales.");
  }
  return value;
}

function normInf(values: Float64Array): number {
  let maximum = 0;
  for (const value of values) maximum = Math.max(maximum, Math.abs(finite(value)));
  return maximum;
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
  return a.map((value, i) => finite(value - b[i]!));
}

function checkedLimit(value: number | undefined, maximum: number): number {
  const limit = value === undefined ? maximum : value;
  if (!Number.isSafeInteger(limit) || limit < 1 || limit > maximum) {
    throw new RangeError("Invalid pressure work limit.");
  }
  return limit;
}

function kineticEnergy(
  op: MixedApertureMacOperators<OpenMacGrid>,
  field: MacFaceField,
  densityKgM3: number,
): number {
  let sum = 0;
  let correction = 0;
  for (const axis of AXES) {
    for (let i = 0; i < field[axis].length; i++) {
      const weight = op.faceDualVolumeM3(axis, i);
      if (weight === 0) continue;
      const speed = field[axis][i]!;
      const term = finite(0.5 * densityKgM3 * weight * speed * speed) - correction;
      const updated = finite(sum + term);
      correction = updated - sum - term;
      sum = updated;
    }
  }
  return sum;
}

function maxFaceRate(grid: OpenMacGrid, field: MacFaceField): number {
  let maximum = 0;
  for (const [normal, axis] of AXES.entries()) {
    for (const speed of field[axis]) {
      maximum = Math.max(maximum, Math.abs(finite(speed / grid.spacingM[normal]!)));
    }
  }
  return maximum;
}

/** Shared reference nonincremental projection, zero exterior perturbation pressure. */
function projectMixedApertureVelocity(
  grid: OpenMacGrid,
  op: MixedApertureMacOperators<OpenMacGrid>,
  predictor: MacFaceField,
  dtS: number,
  densityKgM3: number,
  options: ProjectionOptions = {},
): FixedAperturePressureProjection {
  positive(dtS);
  positive(densityKgM3);
  const pressureScale = positive(densityKgM3 / dtS);
  const cellMass = positive(densityKgM3 * grid.cellVolumeM3);
  positive(cellMass / 2);
  const volume = positive(grid.cellCount * grid.cellVolumeM3);
  const maxIterations = checkedLimit(options.maxIterations, MAX_PRESSURE_ITERATIONS);
  const maxFaceVisits = checkedLimit(options.maxFaceVisits, MAX_PRESSURE_FACE_VISITS);
  const cap = options.absoluteToleranceCapPerS;
  if (
    cap !== undefined &&
    (!Number.isFinite(cap) || cap <= 0 || cap > PRESSURE_ABSOLUTE_TOLERANCE_PER_S)
  ) {
    throw new RangeError("Invalid absolute pressure tolerance cap.");
  }
  const initialDivergence = op.divergence(predictor);
  const initialNorm = normInf(initialDivergence);
  const tolerance = Math.min(
    PRESSURE_ABSOLUTE_TOLERANCE_PER_S + PRESSURE_RELATIVE_TOLERANCE * initialNorm,
    cap ?? Infinity,
  );
  const rhs = initialDivergence.map((value) => finite(-value));
  const q = new Float64Array(grid.cellCount);
  let iterations = 0;
  let matrixFaceVisits = 0;
  const apply = (values: Float64Array): Float64Array => {
    // Fused -DG performs one complete face traversal per application.
    matrixFaceVisits += grid.totalFaceCount;
    if (matrixFaceVisits > maxFaceVisits) {
      throw new RangeError("Pressure matrix work budget exceeded.");
    }
    return op.negativeLaplacian(values);
  };
  let trueResidual = new Float64Array(rhs);

  // The mixed operator is SPD. Do not apply a sealed mean-zero gauge.
  if (initialNorm > tolerance) {
    let residual = new Float64Array(rhs);
    let direction = new Float64Array(residual);
    let rr = dot(residual, residual);
    for (;;) {
      if (iterations >= maxIterations) {
        throw new RangeError("Open pressure projection did not converge.");
      }
      const ad = apply(direction);
      const denominator = dot(direction, ad);
      if (denominator <= 0 || rr <= 0) {
        throw new RangeError("Open pressure conjugate gradient breakdown.");
      }
      const alpha = positive(rr / denominator);
      for (let i = 0; i < q.length; i++) {
        q[i] = finite(q[i]! + alpha * direction[i]!);
        residual[i] = finite(residual[i]! - alpha * ad[i]!);
      }
      iterations++;
      if (normInf(residual) <= tolerance / 4) {
        trueResidual = difference(rhs, apply(q));
        if (normInf(trueResidual) <= tolerance / 2) break;
        // Restart on the original RHS with no gauge adjustment.
        residual = new Float64Array(trueResidual);
        direction = new Float64Array(residual);
        rr = dot(residual, residual);
      } else {
        const nextRR = dot(residual, residual);
        const beta = positive(nextRR / rr);
        for (let i = 0; i < direction.length; i++) {
          direction[i] = finite(residual[i]! + beta * direction[i]!);
        }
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
    throw new RangeError("Open pressure projection failed divergence or residual check.");
  }

  const initialVolumeFlow = op.boundaryVolumeFlow(predictor);
  const finalVolumeFlow = op.boundaryVolumeFlow(velocity);
  const integratedDivergenceM3S = finite(mean(correctedDivergence) * volume);
  const volumeBalanceErrorM3S = finite(finalVolumeFlow.netOutwardM3S - integratedDivergenceM3S);
  // D adds at most six face rates per cell. Bound roundoff on the scale of
  // those rates and independently accumulated gross boundary fluxes.
  const volumeRoundoffToleranceM3S = finite(
    64 *
      Number.EPSILON *
      (finite(volume * Math.max(finalNorm, maxFaceRate(grid, velocity))) +
        finalVolumeFlow.inflowM3S +
        finalVolumeFlow.outflowM3S),
  );
  const maxNetVolumeImbalanceM3S = finite(volume * finalNorm + volumeRoundoffToleranceM3S);
  if (
    Math.abs(volumeBalanceErrorM3S) > volumeRoundoffToleranceM3S ||
    Math.abs(finalVolumeFlow.netOutwardM3S) > maxNetVolumeImbalanceM3S
  ) {
    throw new RangeError("Open pressure projection failed volume balance.");
  }

  const initialKineticEnergyJ = kineticEnergy(op, predictor, densityKgM3);
  const finalKineticEnergyJ = kineticEnergy(op, velocity, densityKgM3);
  const correctionKineticEnergyJ = kineticEnergy(op, gradient, densityKgM3);
  const residualWorkJ = finite(cellMass * dot(correctedDivergence, q));
  const energyIdentityErrorJ = finite(
    finalKineticEnergyJ - initialKineticEnergyJ - residualWorkJ + correctionKineticEnergyJ,
  );
  if (
    finalKineticEnergyJ - initialKineticEnergyJ >
    PRESSURE_RELATIVE_TOLERANCE * initialKineticEnergyJ
  ) {
    throw new RangeError("Open pressure projection increased discrete kinetic energy.");
  }
  if (
    Math.abs(energyIdentityErrorJ) >
    PRESSURE_RELATIVE_TOLERANCE *
      Math.max(
        initialKineticEnergyJ,
        finalKineticEnergyJ,
        correctionKineticEnergyJ,
        Math.abs(residualWorkJ),
      )
  ) {
    throw new RangeError("Open pressure projection failed weighted energy identity.");
  }

  const pressurePa = q.map((value) => finite(value * pressureScale));
  const diagnostics: FixedApertureProjectionDiagnostics = Object.freeze({
    iterations,
    matrixFaceVisits,
    tolerancePerS: tolerance,
    initialMaxDivergencePerS: initialNorm,
    finalMaxDivergencePerS: finalNorm,
    maxTrueResidualPerS: residualNorm,
    rhsMeanPerS: mean(rhs),
    pressureMeanPa: mean(pressurePa),
    initialVolumeFlow,
    finalVolumeFlow,
    integratedDivergenceM3S,
    volumeBalanceErrorM3S,
    volumeRoundoffToleranceM3S,
    maxNetVolumeImbalanceM3S,
    initialKineticEnergyJ,
    finalKineticEnergyJ,
    correctionKineticEnergyJ,
    residualWorkJ,
    energyIdentityErrorJ,
  });
  return Object.freeze({ velocity, pressurePa, correctionPotentialM2S: q, diagnostics });
}

/** Reference nonincremental projection for one fixed aperture. */
export function projectFixedApertureVelocity(
  grid: FixedApertureMacGrid,
  predictor: MacFaceField,
  dtS: number,
  densityKgM3: number,
  options: ProjectionOptions = {},
): FixedAperturePressureProjection {
  const op = createFixedApertureMacOperators(grid);
  return projectMixedApertureVelocity(grid, op, predictor, dtS, densityKgM3, options);
}

/** All exterior perturbation pressures are zero. No imposed wind or per-opening net constraint. */
export function projectFixedMultiApertureVelocity(
  grid: FixedMultiApertureMacGrid,
  predictor: MacFaceField,
  dtS: number,
  densityKgM3: number,
  options: ProjectionOptions = {},
): FixedMultiAperturePressureProjection {
  const op = createFixedMultiApertureMacOperators(grid);
  const projected = projectMixedApertureVelocity(grid, op, predictor, dtS, densityKgM3, options);
  return Object.freeze({
    ...projected,
    diagnostics: Object.freeze({
      ...projected.diagnostics,
      initialVolumeFlowByOpening: op.boundaryVolumeFlowByOpening(predictor),
      finalVolumeFlowByOpening: op.boundaryVolumeFlowByOpening(projected.velocity),
    }),
  });
}
