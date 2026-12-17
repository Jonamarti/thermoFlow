import type {
  Axis,
  FixedApertureMacGrid,
  FixedMultiApertureMacGrid,
  Vector3,
} from "../../mesh/src/index.js";
import {
  createFixedApertureDualCarrier,
  createFixedMultiApertureDualCarrier,
  type FixedApertureDualCarrier,
  type FixedMultiApertureDualCarrier,
} from "./fixed-aperture-dual-carrier.js";
import {
  createFixedApertureMacOperators,
  createFixedMultiApertureMacOperators,
  type MixedApertureMacOperators,
  type OpenMacGrid,
} from "./fixed-aperture-mac-operators.js";
import type { MacFaceField } from "./sealed-mac-operators.js";

const AXES = ["x", "y", "z"] as const;
const DIRECTIONS = [0, 1, 2] as const;
const DIVERGENCE_ABSOLUTE_PER_S = 1e-10;
const DIVERGENCE_RELATIVE = 1e-10;
const MAX_VOLUME_DEFECT = 1e-10;
const ENERGY_RELATIVE_TOLERANCE = 1e-10;
const MOMENTUM_RELATIVE_TOLERANCE = 1e-12;

export interface FixedApertureMomentumDiagnostics {
  readonly dtS: number;
  readonly maxCourant: number;
  readonly maxPrimalDivergencePerS: number;
  readonly maxDualDivergencePerS: number;
  readonly maxDualDivergenceIdentityErrorPerS: number;
  readonly maxVolumeDefect: number;
  readonly finalMaxDivergencePerS: number;
  readonly initialMaxAbsComponentMps: number;
  readonly finalMaxAbsComponentMps: number;
  readonly initialMomentumKgMps: Vector3;
  readonly finalMomentumKgMps: Vector3;
  readonly apertureExchangeKgMps: Vector3;
  readonly constraintExchangeKgMps: Vector3;
  readonly momentumErrorKgMps: Vector3;
  readonly initialKineticEnergyJ: number;
  readonly finalKineticEnergyJ: number;
  /** Positive into active dual volumes. This is donor transport, not pressure work. */
  readonly apertureKineticPowerW: number;
  readonly interiorMixingDissipationW: number;
  readonly constraintMixingDissipationW: number;
  readonly apertureInflowMixingDissipationW: number;
  readonly volumeDefectPowerW: number;
  readonly semidiscreteKineticEnergyRateW: number;
  readonly directKineticEnergyRateW: number;
  readonly kineticRateIdentityErrorW: number;
  readonly eulerCorrectionEnergyJ: number;
  readonly energyIdentityErrorJ: number;
}

export interface FixedApertureMomentumStep {
  readonly velocity: MacFaceField;
  readonly diagnostics: FixedApertureMomentumDiagnostics;
}

interface MixedApertureMomentumAdvection<Grid extends OpenMacGrid> {
  readonly grid: Grid;
  readonly densityKgM3: number;
  readonly maxPrimalDivergencePerS: number;
  readonly maxDualDivergencePerS: number;
  readonly maxDualDivergenceIdentityErrorPerS: number;
  readonly maxOutgoingRatePerS: number;
  readonly maxCflStepS: number;
  readonly maxAllowedStepS: number;
  step(field: MacFaceField, dtS: number): FixedApertureMomentumStep;
}

export type FixedApertureMomentumAdvection = MixedApertureMomentumAdvection<FixedApertureMacGrid>;

export interface OpeningMomentumExchange {
  readonly openingId: string;
  readonly apertureExchangeKgMps: Vector3;
  readonly apertureKineticPowerW: number;
  readonly apertureInflowMixingDissipationW: number;
}

export interface FixedMultiApertureMomentumDiagnostics extends FixedApertureMomentumDiagnostics {
  readonly exchangeByOpening: readonly OpeningMomentumExchange[];
}

export interface FixedMultiApertureMomentumStep extends FixedApertureMomentumStep {
  readonly diagnostics: FixedMultiApertureMomentumDiagnostics;
}

export interface FixedMultiApertureMomentumAdvection
  extends MixedApertureMomentumAdvection<FixedMultiApertureMacGrid> {
  step(field: MacFaceField, dtS: number): FixedMultiApertureMomentumStep;
}

type Triple<T> = [T, T, T];

type ApertureExchangeVisitor = (
  direction: 0 | 1 | 2,
  axis: Axis,
  primalFaceIndex: number,
  exchange: number,
  kineticPower: number,
  inflowMixing: number,
) => void;
interface Sum {
  value: number;
  correction: number;
}

function finite(value: number): number {
  if (!Number.isFinite(value)) throw new RangeError("Nonfinite open momentum arithmetic.");
  return value === 0 ? 0 : value;
}

function sum(): Sum {
  return { value: 0, correction: 0 };
}

function add(s: Sum, value: number): void {
  const term = finite(value - s.correction);
  const updated = finite(s.value + term);
  s.correction = finite(updated - s.value - term);
  s.value = updated;
}

function vectorSums(): Triple<Sum> {
  return [sum(), sum(), sum()];
}

function tuple(values: Triple<Sum>): Vector3 {
  return Object.freeze([values[0].value, values[1].value, values[2].value] as const);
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

function positive(value: number): number {
  if (!Number.isFinite(value) || value <= 0) {
    throw new RangeError("Unrepresentable open momentum density or dual mass.");
  }
  return value;
}

function summarize(grid: OpenMacGrid, field: MacFaceField, density: number) {
  const momentum = vectorSums();
  const absoluteMomentum = vectorSums();
  const energy = sum();
  let maximum = 0;
  for (const direction of DIRECTIONS) {
    const axis = AXES[direction];
    for (let i = 0; i < field[axis].length; i++) {
      const face = grid.faceInfo(axis, i);
      if (face.boundary === "solid") continue;
      const mass = positive(density * grid.cellVolumeM3 * (face.boundary === "aperture" ? 0.5 : 1));
      const value = field[axis][i]!;
      const term = finite(mass * value);
      add(momentum[direction], term);
      add(absoluteMomentum[direction], Math.abs(term));
      add(energy, finite(0.5 * term * value));
      maximum = Math.max(maximum, Math.abs(value));
    }
  }
  return { momentum, absoluteMomentum, energy: energy.value, maximum };
}

/** Shared donor transport; the visitor is internal to the plural reporting wrapper. */
function createMixedApertureMomentumAdvection<Grid extends OpenMacGrid>(
  grid: Grid,
  mac: MixedApertureMacOperators<Grid>,
  carrier: FixedApertureDualCarrier | FixedMultiApertureDualCarrier,
  carrierInput: MacFaceField,
  densityKgM3: number,
) {
  const maxPrimalDivergencePerS = carrier.maxPrimalDivergencePerS;
  let maxPrimalFaceRate = 0;
  for (const direction of DIRECTIONS) {
    maxPrimalFaceRate = Math.max(
      maxPrimalFaceRate,
      finite(maxAbs(carrierInput[AXES[direction]]) / grid.spacingM[direction]),
    );
  }
  let maxOutgoingRatePerS = 0;
  let maxDualDivergencePerS = 0;
  let maxDualDivergenceIdentityErrorPerS = 0;
  for (const axis of AXES) {
    for (let i = 0; i < grid.faceCounts[axis]; i++) {
      if (grid.faceInfo(axis, i).boundary === "solid") continue;
      const cell = carrier.dualCell(axis, i);
      maxOutgoingRatePerS = Math.max(maxOutgoingRatePerS, cell.outgoingRatePerS);
      maxDualDivergencePerS = Math.max(maxDualDivergencePerS, Math.abs(cell.divergencePerS));
      const error = Math.abs(cell.divergenceIdentityErrorPerS);
      maxDualDivergenceIdentityErrorPerS = Math.max(maxDualDivergenceIdentityErrorPerS, error);
      if (error > 64 * Number.EPSILON * Math.max(maxPrimalFaceRate, maxPrimalDivergencePerS)) {
        throw new RangeError("Clipped dual divergence identity failed.");
      }
    }
  }
  const divergence = Math.max(maxPrimalDivergencePerS, maxDualDivergencePerS);
  if (divergence > DIVERGENCE_ABSOLUTE_PER_S + DIVERGENCE_RELATIVE * maxOutgoingRatePerS) {
    throw new RangeError("Momentum advection requires a near-solenoidal aperture carrier.");
  }
  const maxCflStepS = boundedStep(maxOutgoingRatePerS, 1);
  const maxAllowedStepS = Math.min(maxCflStepS, boundedStep(divergence, MAX_VOLUME_DEFECT));
  if (maxAllowedStepS <= 0) throw new RangeError("Unrepresentable open momentum time bound.");

  return Object.freeze({
    grid,
    densityKgM3,
    maxPrimalDivergencePerS,
    maxDualDivergencePerS,
    maxDualDivergenceIdentityErrorPerS,
    maxOutgoingRatePerS,
    maxCflStepS,
    maxAllowedStepS,
    step(
      field: MacFaceField,
      dtS: number,
      visit?: ApertureExchangeVisitor,
    ): FixedApertureMomentumStep {
      if (!Number.isFinite(dtS) || dtS < 0 || dtS > maxAllowedStepS) {
        throw new RangeError("Invalid or unstable open momentum step.");
      }
      mac.divergence(field);
      const maxCourant = finite(dtS * maxOutgoingRatePerS);
      const maxVolumeDefect = finite(dtS * divergence);
      if (maxCourant > 1 || maxVolumeDefect > MAX_VOLUME_DEFECT) {
        throw new RangeError("Momentum CFL or volume defect exceeded.");
      }
      const before = summarize(grid, field, densityKgM3);
      const next = mac.zeroFaceField();
      const apertureExchange = vectorSums();
      const constraintExchange = vectorSums();
      const absoluteExchange = vectorSums();
      const apertureKineticPower = sum();
      const interiorMixing = sum();
      const constraintMixing = sum();
      const apertureMixing = sum();
      const defectPower = sum();
      const directRate = sum();
      const eulerCorrection = sum();
      for (const direction of DIRECTIONS) {
        const axis: Axis = AXES[direction];
        for (let i = 0; i < grid.faceCounts[axis]; i++) {
          if (grid.faceInfo(axis, i).boundary === "solid") continue;
          const cell = carrier.dualCell(axis, i);
          const value = field[axis][i]!;
          const mass = positive(densityKgM3 * cell.volumeM3);
          const retention = finite(1 - dtS * cell.outgoingRatePerS);
          if (retention < 0) throw new RangeError("Negative momentum retention weight.");
          let updated = finite(retention * value);
          const momentumRate = sum();
          for (const face of cell.interfaces) {
            const q = face.outwardVolumeFlowM3S;
            if (q === 0) continue;
            const neighbor =
              face.kind === "internal"
                ? field[axis][face.neighborIndex!]!
                : face.kind === "aperture" && face.axis === axis
                  ? value
                  : 0;
            const donor = q > 0 ? value : neighbor;
            const massRate = finite(densityKgM3 * q);
            const transferRate = finite(-massRate * donor);
            add(momentumRate, transferRate);
            if (q < 0 && dtS > 0) {
              updated = finite(updated + dtS * (-q / cell.volumeM3) * donor);
            }
            if (face.kind === "internal") {
              // Reciprocal active interfaces contribute mixing only once.
              if (i < face.neighborIndex!) {
                add(interiorMixing, finite(0.5 * Math.abs(massRate) * (value - neighbor) ** 2));
              }
            } else if (face.kind === "constraint") {
              const exchange = finite(dtS * transferRate);
              add(constraintExchange[direction], exchange);
              add(absoluteExchange[direction], Math.abs(exchange));
              add(constraintMixing, finite(0.5 * Math.abs(massRate) * value ** 2));
            } else if (face.kind === "aperture") {
              const exchange = finite(dtS * transferRate);
              add(apertureExchange[direction], exchange);
              add(absoluteExchange[direction], Math.abs(exchange));
              const kineticPower = finite(0.5 * transferRate * donor);
              add(apertureKineticPower, kineticPower);
              let inflowMixing = 0;
              if (q < 0) {
                inflowMixing = finite(0.5 * Math.abs(massRate) * (neighbor - value) ** 2);
                add(apertureMixing, inflowMixing);
              }
              visit?.(
                direction,
                face.axis,
                face.primalFaceIndex!,
                exchange,
                kineticPower,
                inflowMixing,
              );
            } else {
              throw new Error("Nonzero solid physical dual flux.");
            }
          }
          next[axis][i] = updated;
          add(defectPower, finite(-0.5 * mass * cell.divergencePerS * value ** 2));
          add(directRate, finite(value * momentumRate.value));
          add(eulerCorrection, finite(0.5 * mass * (updated - value) ** 2));
        }
      }

      const finalMaxDivergencePerS = maxAbs(mac.divergence(next));
      const after = summarize(grid, next, densityKgM3);
      const error = vectorSums();
      for (const direction of DIRECTIONS) {
        const imbalance = finite(
          after.momentum[direction].value -
            before.momentum[direction].value -
            apertureExchange[direction].value -
            constraintExchange[direction].value,
        );
        add(error[direction], imbalance);
        const scale = Math.max(
          before.absoluteMomentum[direction].value,
          after.absoluteMomentum[direction].value,
          absoluteExchange[direction].value,
        );
        if (Math.abs(imbalance) > MOMENTUM_RELATIVE_TOLERANCE * scale) {
          throw new RangeError("Open momentum exchange balance failed.");
        }
      }
      const rate = finite(
        apertureKineticPower.value -
          interiorMixing.value -
          constraintMixing.value -
          apertureMixing.value +
          defectPower.value,
      );
      const kineticRateIdentityErrorW = finite(directRate.value - rate);
      const powerScale = Math.max(
        Math.abs(directRate.value),
        Math.abs(apertureKineticPower.value),
        interiorMixing.value,
        constraintMixing.value,
        apertureMixing.value,
        Math.abs(defectPower.value),
        finite(before.energy * Math.max(maxOutgoingRatePerS, divergence)),
      );
      const energyIdentityErrorJ = finite(
        after.energy - before.energy - dtS * rate - eulerCorrection.value,
      );
      if (
        Math.abs(kineticRateIdentityErrorW) > ENERGY_RELATIVE_TOLERANCE * powerScale ||
        Math.abs(energyIdentityErrorJ) >
          ENERGY_RELATIVE_TOLERANCE *
            Math.max(before.energy, after.energy, Math.abs(dtS * rate), eulerCorrection.value) ||
        after.maximum - before.maximum > (maxVolumeDefect + 64 * Number.EPSILON) * before.maximum
      ) {
        throw new RangeError("Open momentum energy identity or component bound failed.");
      }
      const diagnostics: FixedApertureMomentumDiagnostics = Object.freeze({
        dtS: dtS === 0 ? 0 : dtS,
        maxCourant,
        maxPrimalDivergencePerS,
        maxDualDivergencePerS,
        maxDualDivergenceIdentityErrorPerS,
        maxVolumeDefect,
        finalMaxDivergencePerS,
        initialMaxAbsComponentMps: before.maximum,
        finalMaxAbsComponentMps: after.maximum,
        initialMomentumKgMps: tuple(before.momentum),
        finalMomentumKgMps: tuple(after.momentum),
        apertureExchangeKgMps: tuple(apertureExchange),
        constraintExchangeKgMps: tuple(constraintExchange),
        momentumErrorKgMps: tuple(error),
        initialKineticEnergyJ: before.energy,
        finalKineticEnergyJ: after.energy,
        apertureKineticPowerW: apertureKineticPower.value,
        interiorMixingDissipationW: interiorMixing.value,
        constraintMixingDissipationW: constraintMixing.value,
        apertureInflowMixingDissipationW: apertureMixing.value,
        volumeDefectPowerW: defectPower.value,
        semidiscreteKineticEnergyRateW: rate,
        directKineticEnergyRateW: directRate.value,
        kineticRateIdentityErrorW,
        eulerCorrectionEnergyJ: eulerCorrection.value,
        energyIdentityErrorJ,
      });
      return Object.freeze({ velocity: next, diagnostics });
    },
  });
}

/** Frozen-carrier donor transport with explicit aperture and constraint exchanges. */
export function createFixedApertureMomentumAdvection(
  grid: FixedApertureMacGrid,
  carrierInput: MacFaceField,
  densityKgM3: number,
): FixedApertureMomentumAdvection {
  positive(densityKgM3);
  positive((densityKgM3 * grid.cellVolumeM3) / 2);
  const mac = createFixedApertureMacOperators(grid);
  const carrier = createFixedApertureDualCarrier(grid, carrierInput);
  return createMixedApertureMomentumAdvection(grid, mac, carrier, carrierInput, densityKgM3);
}

/** Same donor closure, with independent signed mechanical accounting by aperture owner. */
export function createFixedMultiApertureMomentumAdvection(
  grid: FixedMultiApertureMacGrid,
  carrierInput: MacFaceField,
  densityKgM3: number,
): FixedMultiApertureMomentumAdvection {
  positive(densityKgM3);
  positive((densityKgM3 * grid.cellVolumeM3) / 2);
  const mac = createFixedMultiApertureMacOperators(grid);
  const carrier = createFixedMultiApertureDualCarrier(grid, carrierInput);
  const base = createMixedApertureMomentumAdvection(grid, mac, carrier, carrierInput, densityKgM3);
  return Object.freeze({
    ...base,
    step(field: MacFaceField, dtS: number): FixedMultiApertureMomentumStep {
      const byOpening = new Map(
        grid.apertures.map((a) => [
          a.openingId,
          { exchange: vectorSums(), power: sum(), mixing: sum() },
        ]),
      );
      const absoluteExchange = vectorSums();
      const absolutePower = sum();
      const result = base.step(
        field,
        dtS,
        (direction, axis, index, exchange, kineticPower, inflowMixing) => {
          const owner = grid.apertureForFace(axis, index);
          const total = owner === null ? undefined : byOpening.get(owner.openingId);
          if (total === undefined) throw new Error("Missing aperture momentum owner.");
          add(total.exchange[direction], exchange);
          add(total.power, kineticPower);
          add(total.mixing, inflowMixing);
          add(absoluteExchange[direction], Math.abs(exchange));
          add(absolutePower, Math.abs(kineticPower));
        },
      );
      const exchangeByOpening = Object.freeze(
        grid.apertures.map(({ openingId }) => {
          const total = byOpening.get(openingId)!;
          return Object.freeze({
            openingId,
            apertureExchangeKgMps: tuple(total.exchange),
            apertureKineticPowerW: total.power.value,
            apertureInflowMixingDissipationW: total.mixing.value,
          });
        }),
      );
      const aggregate = vectorSums();
      const power = sum();
      const mixing = sum();
      for (const report of exchangeByOpening) {
        for (const direction of DIRECTIONS) {
          add(aggregate[direction], report.apertureExchangeKgMps[direction]);
        }
        add(power, report.apertureKineticPowerW);
        add(mixing, report.apertureInflowMixingDissipationW);
      }
      const d = result.diagnostics;
      for (const direction of DIRECTIONS) {
        const error = finite(aggregate[direction].value - d.apertureExchangeKgMps[direction]);
        if (Math.abs(error) > MOMENTUM_RELATIVE_TOLERANCE * absoluteExchange[direction].value) {
          throw new RangeError("Open momentum per-aperture exchange balance failed.");
        }
      }
      if (
        Math.abs(finite(power.value - d.apertureKineticPowerW)) >
          ENERGY_RELATIVE_TOLERANCE * absolutePower.value ||
        Math.abs(finite(mixing.value - d.apertureInflowMixingDissipationW)) >
          ENERGY_RELATIVE_TOLERANCE * d.apertureInflowMixingDissipationW
      ) {
        throw new RangeError("Open momentum per-aperture energy balance failed.");
      }
      return Object.freeze({
        ...result,
        diagnostics: Object.freeze({ ...d, exchangeByOpening }),
      });
    },
  });
}
