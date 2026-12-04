import type { Axis, SealedMacGrid, Vector3 } from "../../mesh/src/index.js";
import { createSealedMacOperators, type MacFaceField } from "./sealed-mac-operators.js";

const AXES = ["x", "y", "z"] as const;
const DIRECTIONS = [0, 1, 2] as const;
const DIVERGENCE_ABSOLUTE_PER_S = 1e-10;
const DIVERGENCE_RELATIVE = 1e-10;
const MAX_VOLUME_DEFECT = 1e-10;
const ENERGY_RELATIVE_TOLERANCE = 1e-10;
const MOMENTUM_RELATIVE_TOLERANCE = 1e-12;

type Direction = (typeof DIRECTIONS)[number];
type PairVisitor = (
  component: Axis,
  low: number,
  high: number,
  rate: number,
  lowActive: boolean,
  highActive: boolean,
) => void;

export interface MomentumAdvectionDiagnostics {
  readonly dtS: number;
  readonly maxCourant: number;
  readonly maxPrimalDivergencePerS: number;
  readonly maxDualDivergencePerS: number;
  readonly maxVolumeDefect: number;
  readonly finalMaxDivergencePerS: number;
  readonly initialKineticEnergyJ: number;
  readonly finalKineticEnergyJ: number;
  readonly initialMaxAbsComponentMps: number;
  readonly finalMaxAbsComponentMps: number;
  readonly initialMomentumKgMps: Vector3;
  readonly finalMomentumKgMps: Vector3;
  readonly constraintExchangeKgMps: Vector3;
  readonly momentumErrorKgMps: Vector3;
}

export interface MomentumAdvectionStep {
  readonly velocity: MacFaceField;
  readonly diagnostics: MomentumAdvectionDiagnostics;
}

export interface MomentumMixingDiagnostics {
  readonly interiorDissipationW: Vector3;
  readonly constraintAdjacentDissipationW: Vector3;
  readonly volumeDefectPowerW: Vector3;
  readonly kineticEnergyRateW: Vector3;
  readonly totalInteriorDissipationW: number;
  readonly totalConstraintAdjacentDissipationW: number;
  readonly totalVolumeDefectPowerW: number;
  readonly totalKineticEnergyRateW: number;
}

export interface SealedMomentumAdvection {
  readonly grid: SealedMacGrid;
  readonly densityKgM3: number;
  readonly maxPrimalDivergencePerS: number;
  readonly maxDualDivergencePerS: number;
  readonly maxOutgoingRatePerS: number;
  readonly maxCflStepS: number;
  readonly maxAllowedStepS: number;
  /** Instantaneous semidiscrete energy derivative, not finite-step loss. */
  diagnoseNumericalMixing(field: MacFaceField): MomentumMixingDiagnostics;
  step(field: MacFaceField, dtS: number): MomentumAdvectionStep;
}

function finite(value: number): number {
  if (!Number.isFinite(value)) throw new RangeError("Nonfinite momentum advection arithmetic.");
  return value === 0 ? 0 : value;
}

function maxAbs(values: Float64Array): number {
  let maximum = 0;
  for (const value of values) maximum = Math.max(maximum, Math.abs(finite(value)));
  return maximum;
}

function boundedStep(rate: number, bound: number): number {
  if (rate === 0) return Infinity;
  const dt = bound / rate;
  return dt * rate > bound ? dt * (1 - Number.EPSILON) : dt;
}

function copy(field: MacFaceField): MacFaceField {
  return Object.freeze({
    x: new Float64Array(field.x),
    y: new Float64Array(field.y),
    z: new Float64Array(field.z),
  });
}

function sumAdd(sum: number, correction: number, value: number): [number, number] {
  const term = finite(value - correction);
  const updated = finite(sum + term);
  return [updated, finite(updated - sum - term)];
}

function summarize(field: MacFaceField, mass: number) {
  const momentum: [number, number, number] = [0, 0, 0];
  const absoluteMomentum: [number, number, number] = [0, 0, 0];
  let energy = 0;
  let energyCorrection = 0;
  let maximum = 0;
  for (const i of DIRECTIONS) {
    let correction = 0;
    for (const value of field[AXES[i]]) {
      const term = finite(mass * value);
      [momentum[i], correction] = sumAdd(momentum[i], correction, term);
      absoluteMomentum[i] = finite(absoluteMomentum[i] + Math.abs(term));
      [energy, energyCorrection] = sumAdd(energy, energyCorrection, finite(0.5 * term * value));
      maximum = Math.max(maximum, Math.abs(value));
    }
  }
  return { momentum, absoluteMomentum, energy, maximum };
}

/** Visit each dual interface once, excluding tangential physical wall fluxes. */
function visitPairs(grid: SealedMacGrid, carrier: MacFaceField, visit: PairVisitor): void {
  for (const normal of DIRECTIONS) {
    const component = AXES[normal];
    const shape = grid.faceShapes[component];
    const strides = [1, shape[0], shape[0] * shape[1]] as const;
    for (let low = 0; low < grid.faceCounts[component]; low++) {
      const face = grid.faceInfo(component, low);
      const ijk = face.coordinates;
      const lowActive = face.boundary === "interior";
      for (const direction of DIRECTIONS) {
        if (ijk[direction] === shape[direction] - 1) continue;
        const high = low + strides[direction];
        const highActive = direction === normal ? ijk[normal] + 1 < shape[normal] - 1 : lowActive;
        if (!lowActive && !highActive) continue;
        const axis = AXES[direction];
        let speed: number;
        if (normal === direction) {
          speed = 0.5 * carrier[axis][low]! + 0.5 * carrier[axis][high]!;
        } else {
          const crossing: [number, number, number] = [...ijk];
          crossing[direction]++;
          const right = carrier[axis][grid.faceIndex(axis, ...crossing)]!;
          crossing[normal]--;
          const left = carrier[axis][grid.faceIndex(axis, ...crossing)]!;
          speed = 0.5 * left + 0.5 * right;
        }
        const rate = finite(speed / grid.spacingM[direction]);
        if (speed !== 0 && rate === 0) throw new RangeError("Unrepresentable dual transport rate.");
        visit(component, low, high, rate, lowActive, highActive);
      }
    }
  }
}

function tuple(values: Vector3): Vector3 {
  return Object.freeze([values[0], values[1], values[2]] as const);
}

function componentIndex(axis: Axis): Direction {
  return axis === "x" ? 0 : axis === "y" ? 1 : 2;
}

function powerTotal(values: Vector3): number {
  return finite(values[0] + values[1] + values[2]);
}

function diagnoseMixing(
  grid: SealedMacGrid,
  carrier: MacFaceField,
  field: MacFaceField,
  outgoing: MacFaceField,
  incoming: MacFaceField,
  mass: number,
): MomentumMixingDiagnostics {
  const interior: [number, number, number] = [0, 0, 0];
  const interiorCorrection: [number, number, number] = [0, 0, 0];
  const adjacent: [number, number, number] = [0, 0, 0];
  const adjacentCorrection: [number, number, number] = [0, 0, 0];
  const defect: [number, number, number] = [0, 0, 0];
  const defectCorrection: [number, number, number] = [0, 0, 0];
  visitPairs(grid, carrier, (axis, low, high, rate, lowActive, highActive) => {
    if (rate === 0) return;
    const i = componentIndex(axis);
    const difference = finite(field[axis][high]! - field[axis][low]!);
    const power = finite(0.5 * mass * Math.abs(rate) * difference ** 2);
    if (lowActive && highActive) {
      [interior[i], interiorCorrection[i]] = sumAdd(interior[i], interiorCorrection[i], power);
    } else {
      [adjacent[i], adjacentCorrection[i]] = sumAdd(adjacent[i], adjacentCorrection[i], power);
    }
  });
  const derivative: [number, number, number] = [0, 0, 0];
  for (const i of DIRECTIONS) {
    const axis = AXES[i];
    for (let j = 0; j < field[axis].length; j++) {
      const value = field[axis][j]!;
      if (value === 0) continue;
      const divergence = finite(outgoing[axis][j]! - incoming[axis][j]!);
      const power = finite(-0.5 * mass * divergence * value ** 2);
      [defect[i], defectCorrection[i]] = sumAdd(defect[i], defectCorrection[i], power);
    }
    derivative[i] = finite(defect[i] - interior[i] - adjacent[i]);
  }
  return Object.freeze({
    interiorDissipationW: tuple(interior),
    constraintAdjacentDissipationW: tuple(adjacent),
    volumeDefectPowerW: tuple(defect),
    kineticEnergyRateW: tuple(derivative),
    totalInteriorDissipationW: powerTotal(interior),
    totalConstraintAdjacentDissipationW: powerTotal(adjacent),
    totalVolumeDefectPowerW: powerTotal(defect),
    totalKineticEnergyRateW: powerTotal(derivative),
  });
}

/** Frozen-carrier donor-cell predictor on staggered momentum control volumes. */
export function createSealedMomentumAdvection(
  grid: SealedMacGrid,
  carrierInput: MacFaceField,
  densityKgM3: number,
): SealedMomentumAdvection {
  if (!Number.isFinite(densityKgM3) || densityKgM3 <= 0) {
    throw new RangeError("Momentum advection requires positive finite density.");
  }
  const mass = finite(densityKgM3 * grid.cellVolumeM3);
  if (mass <= 0) throw new RangeError("Unrepresentable dual cell mass.");
  const mac = createSealedMacOperators(grid);
  const maxPrimalDivergencePerS = maxAbs(mac.divergence(carrierInput));
  const carrier = copy(carrierInput);
  const outgoing = mac.zeroFaceField();
  const incoming = mac.zeroFaceField();
  visitPairs(grid, carrier, (axis, low, high, rate, lowActive, highActive) => {
    const forward = rate >= 0;
    const donor = forward ? low : high;
    const receiver = forward ? high : low;
    if (forward ? lowActive : highActive) {
      outgoing[axis][donor] = finite(outgoing[axis][donor]! + Math.abs(rate));
    }
    if (forward ? highActive : lowActive) {
      incoming[axis][receiver] = finite(incoming[axis][receiver]! + Math.abs(rate));
    }
  });
  let maxOutgoingRatePerS = 0;
  let maxDualDivergencePerS = 0;
  for (const axis of AXES) {
    maxOutgoingRatePerS = Math.max(maxOutgoingRatePerS, maxAbs(outgoing[axis]));
    for (let i = 0; i < outgoing[axis].length; i++) {
      const divergence = finite(outgoing[axis][i]! - incoming[axis][i]!);
      maxDualDivergencePerS = Math.max(maxDualDivergencePerS, Math.abs(divergence));
    }
  }
  const divergence = Math.max(maxPrimalDivergencePerS, maxDualDivergencePerS);
  if (divergence > DIVERGENCE_ABSOLUTE_PER_S + DIVERGENCE_RELATIVE * maxOutgoingRatePerS) {
    throw new RangeError("Momentum advection requires a near-solenoidal sealed carrier.");
  }
  const maxCflStepS = boundedStep(maxOutgoingRatePerS, 1);
  const maxAllowedStepS = Math.min(maxCflStepS, boundedStep(divergence, MAX_VOLUME_DEFECT));
  if (maxAllowedStepS <= 0) throw new RangeError("Unrepresentable momentum advection time bound.");
  return Object.freeze({
    grid,
    densityKgM3,
    maxPrimalDivergencePerS,
    maxDualDivergencePerS,
    maxOutgoingRatePerS,
    maxCflStepS,
    maxAllowedStepS,
    diagnoseNumericalMixing(field: MacFaceField): MomentumMixingDiagnostics {
      mac.divergence(field);
      return diagnoseMixing(grid, carrier, field, outgoing, incoming, mass);
    },
    step(field: MacFaceField, dtS: number): MomentumAdvectionStep {
      if (!Number.isFinite(dtS) || dtS < 0 || dtS > maxAllowedStepS) {
        throw new RangeError("Invalid or unstable momentum advection time step.");
      }
      mac.divergence(field);
      const maxCourant = finite(dtS * maxOutgoingRatePerS);
      const maxVolumeDefect = finite(dtS * divergence);
      if (maxCourant > 1 || maxVolumeDefect > MAX_VOLUME_DEFECT) {
        throw new RangeError("Momentum advection CFL or volume defect exceeded.");
      }
      const before = summarize(field, mass);
      const next = copy(field);
      const exchange: [number, number, number] = [0, 0, 0];
      const correction: [number, number, number] = [0, 0, 0];
      if (dtS > 0 && maxOutgoingRatePerS > 0) {
        for (const axis of AXES) {
          for (let i = 0; i < next[axis].length; i++) {
            const retained = 1 - dtS * outgoing[axis][i]!;
            if (retained < 0) throw new RangeError("Negative momentum retention weight.");
            next[axis][i] = finite(retained * field[axis][i]!);
          }
        }
        visitPairs(grid, carrier, (axis, low, high, rate, lowActive, highActive) => {
          if (rate === 0) return;
          const forward = rate > 0;
          const donorActive = forward ? lowActive : highActive;
          if (!donorActive) return;
          const donor = forward ? low : high;
          const receiver = forward ? high : low;
          const transfer = finite(dtS * Math.abs(rate) * field[axis][donor]!);
          if (forward ? highActive : lowActive) {
            next[axis][receiver] = finite(next[axis][receiver]! + transfer);
          } else {
            const i: Direction = axis === "x" ? 0 : axis === "y" ? 1 : 2;
            [exchange[i], correction[i]] = sumAdd(
              exchange[i],
              correction[i],
              finite(-mass * transfer),
            );
          }
        });
      }
      const finalMaxDivergencePerS = maxAbs(mac.divergence(next));
      const after = summarize(next, mass);
      const error: [number, number, number] = [0, 0, 0];
      for (const i of DIRECTIONS) {
        error[i] = finite(after.momentum[i] - before.momentum[i] - exchange[i]);
        if (Math.abs(error[i]) > MOMENTUM_RELATIVE_TOLERANCE * before.absoluteMomentum[i]) {
          throw new RangeError("Momentum advection failed constraint-exchange balance.");
        }
      }
      if (
        after.energy - before.energy >
          (maxVolumeDefect + ENERGY_RELATIVE_TOLERANCE) * before.energy ||
        after.maximum - before.maximum > (maxVolumeDefect + 64 * Number.EPSILON) * before.maximum
      ) {
        throw new RangeError("Momentum advection exceeded energy or component bound.");
      }
      return Object.freeze({
        velocity: next,
        diagnostics: Object.freeze({
          dtS: dtS === 0 ? 0 : dtS,
          maxCourant,
          maxPrimalDivergencePerS,
          maxDualDivergencePerS,
          maxVolumeDefect,
          finalMaxDivergencePerS,
          initialKineticEnergyJ: before.energy,
          finalKineticEnergyJ: after.energy,
          initialMaxAbsComponentMps: before.maximum,
          finalMaxAbsComponentMps: after.maximum,
          initialMomentumKgMps: tuple(before.momentum),
          finalMomentumKgMps: tuple(after.momentum),
          constraintExchangeKgMps: tuple(exchange),
          momentumErrorKgMps: tuple(error),
        }),
      });
    },
  });
}
