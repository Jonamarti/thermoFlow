import type { SealedMacGrid } from "../../mesh/src/index.js";
import { createSealedMacOperators, type MacFaceField } from "./sealed-mac-operators.js";

const AXES = ["x", "y", "z"] as const;
const ENERGY_RELATIVE_TOLERANCE = 1e-10;

export interface ViscosityDiagnostics {
  readonly dtS: number;
  readonly maxStableStepS: number;
  readonly maxInitialAbsComponentMps: number;
  readonly maxFinalAbsComponentMps: number;
  readonly maxInitialDivergencePerS: number;
  readonly maxFinalDivergencePerS: number;
  readonly initialKineticEnergyJ: number;
  readonly finalKineticEnergyJ: number;
  readonly kineticEnergyChangeJ: number;
}

export interface ViscosityStep {
  readonly velocity: MacFaceField;
  readonly diagnostics: ViscosityDiagnostics;
}

export interface SealedViscosity {
  readonly grid: SealedMacGrid;
  readonly viscosityM2S: number;
  readonly densityKgM3: number;
  readonly maxStableStepS: number;
  step(velocity: MacFaceField, dtS: number): ViscosityStep;
}

function finite(value: number): number {
  if (!Number.isFinite(value)) throw new RangeError("Nonfinite viscosity arithmetic.");
  return value === 0 ? 0 : value;
}

function maxAbs(values: Float64Array): number {
  let maximum = 0;
  for (const value of values) maximum = Math.max(maximum, Math.abs(finite(value)));
  return maximum;
}

function summarize(field: MacFaceField, cellMass: number) {
  let maximum = 0;
  let squareSum = 0;
  let correction = 0;
  for (const axis of AXES) {
    for (const value of field[axis]) {
      maximum = Math.max(maximum, Math.abs(value));
      const term = finite(value * value) - correction;
      const updated = finite(squareSum + term);
      correction = updated - squareSum - term;
      squareSum = updated;
    }
  }
  return { maximum, energy: finite(0.5 * cellMass * squareSum) };
}

function stableLimit(rate: number): number {
  if (rate === 0) return Infinity;
  const dt = 1 / rate;
  const bound = dt * rate > 1 ? dt * (1 - Number.EPSILON) : dt;
  if (bound <= 0) throw new RangeError("Unrepresentable viscosity time step.");
  return bound;
}

/** Component-wise viscous predictor with stationary no-slip walls, not a projection. */
export function createSealedViscosity(
  grid: SealedMacGrid,
  viscosityM2S: number,
  densityKgM3: number,
): SealedViscosity {
  if (!Number.isFinite(viscosityM2S) || viscosityM2S < 0) {
    throw new RangeError("Viscosity must be finite and nonnegative.");
  }
  if (!Number.isFinite(densityKgM3) || densityKgM3 <= 0) {
    throw new RangeError("Density must be finite and positive.");
  }
  const viscosity = viscosityM2S === 0 ? 0 : viscosityM2S;
  const cellMass = finite(densityKgM3 * grid.cellVolumeM3);
  if (cellMass <= 0) throw new RangeError("Unrepresentable viscous cell mass.");
  const rates = grid.spacingM.map((spacing) => {
    const rate = finite(viscosity / spacing / spacing);
    if (viscosity > 0 && rate <= 0) throw new RangeError("Unrepresentable viscosity rate.");
    return rate;
  });
  let maxRowSum = 0;
  for (const [normal] of AXES.entries()) {
    if (grid.shape[normal] === 1) continue;
    let row = 0;
    for (let a = 0; a < 3; a++) {
      const multiplier = a === normal ? 2 : grid.shape[a] === 1 ? 4 : 3;
      row = finite(row + multiplier * rates[a]!);
    }
    maxRowSum = Math.max(maxRowSum, row);
  }
  const maxStableStepS = stableLimit(maxRowSum);
  const mac = createSealedMacOperators(grid);

  return Object.freeze({
    grid,
    viscosityM2S: viscosity,
    densityKgM3,
    maxStableStepS,
    step(field: MacFaceField, dtS: number): ViscosityStep {
      if (!Number.isFinite(dtS) || dtS < 0 || dtS > maxStableStepS) {
        throw new RangeError("Invalid or unstable viscosity time step.");
      }
      const initialDivergence = maxAbs(mac.divergence(field));
      const before = summarize(field, cellMass);
      const next = Object.freeze({
        x: new Float64Array(field.x),
        y: new Float64Array(field.y),
        z: new Float64Array(field.z),
      });
      if (dtS > 0 && maxRowSum > 0) {
        for (const [normal, axis] of AXES.entries()) {
          const shape = grid.faceShapes[axis];
          const stride = [1, shape[0], shape[0] * shape[1]];
          const input = field[axis];
          for (let index = 0; index < input.length; index++) {
            const face = grid.faceInfo(axis, index);
            if (face.boundary === "sealed") continue;
            const ijk = face.coordinates;
            let row = 0;
            let incoming = 0;
            for (let a = 0; a < 3; a++) {
              const low = ijk[a] === 0;
              const high = ijk[a] === shape[a]! - 1;
              const multiplier =
                2 + (a !== normal && low ? 1 : 0) + (a !== normal && high ? 1 : 0);
              const rate = rates[a]!;
              row = finite(row + multiplier * rate);
              const weight = finite(dtS * rate);
              if (!low) incoming = finite(incoming + weight * input[index - stride[a]!]!);
              if (!high) incoming = finite(incoming + weight * input[index + stride[a]!]!);
            }
            const retained = 1 - dtS * row;
            if (retained < 0) throw new RangeError("Negative viscous retention weight.");
            next[axis][index] = finite(retained * input[index]! + incoming);
          }
        }
      }
      const finalDivergence = maxAbs(mac.divergence(next));
      const after = summarize(next, cellMass);
      if (
        after.energy - before.energy > ENERGY_RELATIVE_TOLERANCE * before.energy ||
        after.maximum - before.maximum > 64 * Number.EPSILON * before.maximum
      ) {
        throw new RangeError("Viscosity increased kinetic energy or maximum component.");
      }
      const diagnostics: ViscosityDiagnostics = Object.freeze({
        dtS: dtS === 0 ? 0 : dtS,
        maxStableStepS,
        maxInitialAbsComponentMps: before.maximum,
        maxFinalAbsComponentMps: after.maximum,
        maxInitialDivergencePerS: initialDivergence,
        maxFinalDivergencePerS: finalDivergence,
        initialKineticEnergyJ: before.energy,
        finalKineticEnergyJ: after.energy,
        kineticEnergyChangeJ: finite(after.energy - before.energy),
      });
      return Object.freeze({ velocity: next, diagnostics });
    },
  });
}
