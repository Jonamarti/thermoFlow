import {
  MAX_PRESSURE_FACE_VISITS,
  MAX_PRESSURE_ITERATIONS,
  MAX_PRESSURE_TRANSFORM_TERMS,
  MAX_PRESSURE_FFT_WORK_UNITS,
  type FastSeparableProjectionOptions,
  type SeparableProjectionOptions,
} from "../../physics/src/index.js";
import type {
  ConvectionProjectionDiagnostics,
  ConvectionPressureMethod,
  ConvectionStepDiagnostics,
} from "./sealed-convection-step.js";

export interface ConvectionWorkLimits {
  readonly maxAttempts?: number;
  readonly maxAttemptFaceUpdates?: number;
  readonly maxPressureIterations?: number;
  readonly maxPressureFaceVisits?: number;
  readonly maxPressureTransformTerms?: number;
  readonly maxPressureFftWorkUnits?: number;
}

export interface ConvectionWork {
  readonly attempts: number;
  readonly accepted: number;
  readonly attemptFaceUpdates: number;
  readonly pressureIterations: number;
  readonly pressureFaceVisits: number;
  readonly pressureTransformTerms?: number;
  readonly pressureFftWorkUnits?: number;
}

export interface ConvectionMechanicalBalance {
  readonly initialKineticEnergyJ: number;
  readonly momentumEnergyChangeJ: number;
  readonly viscosityEnergyChangeJ: number;
  readonly buoyancyWorkJ: number;
  readonly projectionEnergyChangeJ: number;
  readonly absoluteExchangeJ: number;
  readonly errorJ: number;
}

export const CONVECTION_WORK_LIMITS = Object.freeze({
  maxAttempts: 1000,
  maxAttemptFaceUpdates: 2_000_000,
  maxPressureIterations: 10_000,
  maxPressureFaceVisits: 100_000_000,
});
/** Direct transform terms per transactional advance, separate from face visits. */
export const MAX_CONVECTION_PRESSURE_TRANSFORM_TERMS = 32_000_000;
/** Fast transform work units per transactional advance, independently bounded. */
export const MAX_CONVECTION_PRESSURE_FFT_WORK_UNITS = 48_000_000;
const BALANCE_RELATIVE_TOLERANCE = 1e-10;

function limit(value: number | undefined, maximum: number): number {
  const result = value ?? maximum;
  if (!Number.isSafeInteger(result) || result < 1 || result > maximum) {
    throw new RangeError("Invalid convection work limit.");
  }
  return result;
}

export function checkedLimits(input: ConvectionWorkLimits): Required<ConvectionWorkLimits> {
  return Object.freeze({
    maxAttempts: limit(input.maxAttempts, CONVECTION_WORK_LIMITS.maxAttempts),
    maxAttemptFaceUpdates: limit(
      input.maxAttemptFaceUpdates,
      CONVECTION_WORK_LIMITS.maxAttemptFaceUpdates,
    ),
    maxPressureIterations: limit(
      input.maxPressureIterations,
      CONVECTION_WORK_LIMITS.maxPressureIterations,
    ),
    maxPressureFaceVisits: limit(
      input.maxPressureFaceVisits,
      CONVECTION_WORK_LIMITS.maxPressureFaceVisits,
    ),
    maxPressureTransformTerms: limit(
      input.maxPressureTransformTerms,
      MAX_CONVECTION_PRESSURE_TRANSFORM_TERMS,
    ),
    maxPressureFftWorkUnits: limit(
      input.maxPressureFftWorkUnits,
      MAX_CONVECTION_PRESSURE_FFT_WORK_UNITS,
    ),
  });
}

export function emptyWork(method: ConvectionPressureMethod = "cg"): ConvectionWork {
  return Object.freeze({
    attempts: 0,
    accepted: 0,
    attemptFaceUpdates: 0,
    pressureIterations: 0,
    pressureFaceVisits: 0,
    ...(method === "separable-dct" ? { pressureTransformTerms: 0 } : {}),
    ...(method === "separable-fft" ? { pressureFftWorkUnits: 0 } : {}),
  });
}

function addCount(a: number, b: number): number {
  const result = a + b;
  if (!Number.isSafeInteger(result)) throw new RangeError("Convection work counter overflow.");
  return result;
}

export function addWork(a: ConvectionWork, b: ConvectionWork): ConvectionWork {
  return Object.freeze({
    attempts: addCount(a.attempts, b.attempts),
    accepted: addCount(a.accepted, b.accepted),
    attemptFaceUpdates: addCount(a.attemptFaceUpdates, b.attemptFaceUpdates),
    pressureIterations: addCount(a.pressureIterations, b.pressureIterations),
    pressureFaceVisits: addCount(a.pressureFaceVisits, b.pressureFaceVisits),
    ...(a.pressureTransformTerms === undefined && b.pressureTransformTerms === undefined
      ? {}
      : {
          pressureTransformTerms: addCount(
            a.pressureTransformTerms ?? 0,
            b.pressureTransformTerms ?? 0,
          ),
        }),
    ...(a.pressureFftWorkUnits === undefined && b.pressureFftWorkUnits === undefined
      ? {}
      : {
          pressureFftWorkUnits: addCount(a.pressureFftWorkUnits ?? 0, b.pressureFftWorkUnits ?? 0),
        }),
  });
}

export class AdvanceBudget {
  #work: ConvectionWork;
  readonly #limits: Required<ConvectionWorkLimits>;
  readonly #faces: number;

  constructor(
    limits: Required<ConvectionWorkLimits>,
    faces: number,
    method: ConvectionPressureMethod = "cg",
  ) {
    this.#limits = limits;
    this.#faces = faces;
    this.#work = emptyWork(method);
  }

  get work(): ConvectionWork {
    return this.#work;
  }

  startAttempt(): SeparableProjectionOptions & FastSeparableProjectionOptions {
    const before = this.#work;
    const maxIterations = Math.min(
      MAX_PRESSURE_ITERATIONS,
      this.#limits.maxPressureIterations - before.pressureIterations,
    );
    const maxFaceVisits = Math.min(
      MAX_PRESSURE_FACE_VISITS,
      this.#limits.maxPressureFaceVisits - before.pressureFaceVisits,
    );
    const maxTransformTerms =
      before.pressureTransformTerms === undefined
        ? undefined
        : Math.min(
            MAX_PRESSURE_TRANSFORM_TERMS,
            this.#limits.maxPressureTransformTerms - before.pressureTransformTerms,
          );
    const maxFftWorkUnits =
      before.pressureFftWorkUnits === undefined
        ? undefined
        : Math.min(
            MAX_PRESSURE_FFT_WORK_UNITS,
            this.#limits.maxPressureFftWorkUnits - before.pressureFftWorkUnits,
          );
    if (
      (maxFftWorkUnits !== undefined && maxFftWorkUnits < 1) ||
      (maxTransformTerms !== undefined && maxTransformTerms < 1) ||
      before.attempts >= this.#limits.maxAttempts ||
      before.attemptFaceUpdates + this.#faces > this.#limits.maxAttemptFaceUpdates ||
      maxIterations < 1 ||
      maxFaceVisits < 1
    ) {
      throw new RangeError("Convection advance work budget exceeded.");
    }
    this.#work = Object.freeze({
      ...before,
      attempts: before.attempts + 1,
      attemptFaceUpdates: before.attemptFaceUpdates + this.#faces,
    });
    return {
      maxIterations,
      maxFaceVisits,
      ...(maxTransformTerms === undefined ? {} : { maxTransformTerms }),
      ...(maxFftWorkUnits === undefined ? {} : { maxFftWorkUnits }),
    };
  }

  finishAttempt(
    projection: Pick<
      ConvectionProjectionDiagnostics,
      "iterations" | "matrixFaceVisits" | "transformTerms" | "fftWorkUnits"
    >,
    accepted: boolean,
  ): void {
    const before = this.#work.pressureTransformTerms;
    const terms = projection.transformTerms;
    if ((before === undefined) !== (terms === undefined)) {
      throw new Error("Inconsistent pressure transform accounting.");
    }
    const total = before === undefined ? undefined : addCount(before, terms!);
    if (total !== undefined && total > this.#limits.maxPressureTransformTerms) {
      throw new RangeError("Convection pressure transform work budget exceeded.");
    }
    const beforeFft = this.#work.pressureFftWorkUnits;
    const units = projection.fftWorkUnits;
    if ((beforeFft === undefined) !== (units === undefined)) {
      throw new Error("Inconsistent pressure FFT accounting.");
    }
    const fftTotal = beforeFft === undefined ? undefined : addCount(beforeFft, units!);
    if (fftTotal !== undefined && fftTotal > this.#limits.maxPressureFftWorkUnits) {
      throw new RangeError("Convection pressure FFT work budget exceeded.");
    }
    this.#work = Object.freeze({
      ...this.#work,
      accepted: this.#work.accepted + (accepted ? 1 : 0),
      pressureIterations: this.#work.pressureIterations + projection.iterations,
      pressureFaceVisits: this.#work.pressureFaceVisits + projection.matrixFaceVisits,
      ...(total === undefined ? {} : { pressureTransformTerms: total }),
      ...(fftTotal === undefined ? {} : { pressureFftWorkUnits: fftTotal }),
    });
  }
}

export function initialBalance(kineticEnergyJ: number): ConvectionMechanicalBalance {
  return Object.freeze({
    initialKineticEnergyJ: kineticEnergyJ,
    momentumEnergyChangeJ: 0,
    viscosityEnergyChangeJ: 0,
    buoyancyWorkJ: 0,
    projectionEnergyChangeJ: 0,
    absoluteExchangeJ: 0,
    errorJ: 0,
  });
}

export function accumulateBalance(
  old: ConvectionMechanicalBalance,
  step: ConvectionStepDiagnostics,
): ConvectionMechanicalBalance {
  const m = step.momentum.finalKineticEnergyJ - step.momentum.initialKineticEnergyJ;
  const v = step.viscosity.kineticEnergyChangeJ;
  const b = step.buoyancy.forceWorkJ;
  const p = step.projection.finalKineticEnergyJ - step.projection.initialKineticEnergyJ;
  const momentumEnergyChangeJ = old.momentumEnergyChangeJ + m;
  const viscosityEnergyChangeJ = old.viscosityEnergyChangeJ + v;
  const buoyancyWorkJ = old.buoyancyWorkJ + b;
  const projectionEnergyChangeJ = old.projectionEnergyChangeJ + p;
  const absoluteExchangeJ =
    old.absoluteExchangeJ + Math.abs(m) + Math.abs(v) + Math.abs(b) + Math.abs(p);
  const finalEnergy = step.projection.finalKineticEnergyJ;
  const errorJ =
    finalEnergy -
    old.initialKineticEnergyJ -
    momentumEnergyChangeJ -
    viscosityEnergyChangeJ -
    buoyancyWorkJ -
    projectionEnergyChangeJ;
  const balance = {
    initialKineticEnergyJ: old.initialKineticEnergyJ,
    momentumEnergyChangeJ,
    viscosityEnergyChangeJ,
    buoyancyWorkJ,
    projectionEnergyChangeJ,
    absoluteExchangeJ,
    errorJ,
  };
  if (
    !Object.values(balance).every(Number.isFinite) ||
    Math.abs(errorJ) >
      BALANCE_RELATIVE_TOLERANCE *
        Math.max(old.initialKineticEnergyJ, finalEnergy, absoluteExchangeJ)
  ) {
    throw new RangeError("Convection mechanical energy accounting failed.");
  }
  return Object.freeze(balance);
}
