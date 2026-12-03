import type {
  ConvectionSnapshot,
  SealedConvectionSimulation,
} from "../../simulation/src/index.js";

const AXES = ["x", "y", "z"] as const;

export interface ThermalMixingDiagnostics {
  readonly maxNumericalDiffusivityM2S: number;
  readonly maxFacePeclet: number | null;
  /** Interior contribution to dissipation of integral(T²/2) in K² m³/s. */
  readonly numericalInteriorDissipationK2M3S: number;
  readonly molecularInteriorDissipationK2M3S: number;
  readonly numericalToMolecularDissipation: number | null;
}

function finite(value: number): number {
  if (!Number.isFinite(value)) throw new RangeError("Nonfinite thermal mixing diagnostic.");
  return value === 0 ? 0 : value;
}

function add(sum: number, correction: number, value: number): [number, number] {
  const adjusted = finite(value - correction);
  const updated = finite(sum + adjusted);
  return [updated, finite(updated - sum - adjusted)];
}

/**
 * Instantaneous semidiscrete donor-cell flux decomposition, not an actual
 * timestep dissipation, wall transfer, or a proposed change to diffusivity.
 */
export function diagnoseDonorCellThermalMixing(
  grid: SealedConvectionSimulation["grid"],
  temperatureK: Float64Array,
  velocity: ConvectionSnapshot["velocity"],
  diffusivityM2S: number,
): ThermalMixingDiagnostics {
  if (!Number.isFinite(diffusivityM2S) || diffusivityM2S < 0) {
    throw new RangeError("Invalid thermal diffusivity.");
  }
  if (!(temperatureK instanceof Float64Array) || temperatureK.length !== grid.cellCount) {
    throw new RangeError("Invalid thermal mixing field.");
  }
  for (const value of temperatureK) {
    if (!Number.isFinite(value) || value <= 0) {
      throw new RangeError("Invalid thermal mixing temperature.");
    }
  }
  let maxNumericalDiffusivityM2S = 0;
  let numerical = 0;
  let numericalCorrection = 0;
  let molecular = 0;
  let molecularCorrection = 0;
  for (const [normal, axis] of AXES.entries()) {
    const field = velocity[axis];
    if (!(field instanceof Float64Array) || field.length !== grid.faceCounts[axis]) {
      throw new RangeError("Invalid thermal mixing velocity.");
    }
    const distance = grid.spacingM[normal]!;
    for (let i = 0; i < field.length; i++) {
      const speed = finite(field[i]!);
      const face = grid.faceInfo(axis, i);
      const m = face.minusCell;
      const p = face.plusCell;
      if (m === null || p === null) {
        if (speed !== 0) throw new RangeError("Nonzero sealed velocity.");
        continue;
      }
      const artificialDiffusivity = finite(0.5 * Math.abs(speed) * distance);
      maxNumericalDiffusivityM2S = Math.max(maxNumericalDiffusivityM2S, artificialDiffusivity);
      const difference = finite(temperatureK[p]! - temperatureK[m]!);
      const squared = finite(difference ** 2);
      [numerical, numericalCorrection] = add(
        numerical,
        numericalCorrection,
        finite(0.5 * Math.abs(speed) * face.areaM2 * squared),
      );
      [molecular, molecularCorrection] = add(
        molecular,
        molecularCorrection,
        finite((diffusivityM2S * face.areaM2 * squared) / distance),
      );
    }
  }
  return Object.freeze({
    maxNumericalDiffusivityM2S,
    maxFacePeclet:
      diffusivityM2S === 0 ? null : finite((2 * maxNumericalDiffusivityM2S) / diffusivityM2S),
    numericalInteriorDissipationK2M3S: numerical,
    molecularInteriorDissipationK2M3S: molecular,
    numericalToMolecularDissipation: molecular === 0 ? null : finite(numerical / molecular),
  });
}
