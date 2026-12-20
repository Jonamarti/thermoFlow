import { kelvin, roomVolumeM3, type RoomDimensions } from "../../domain/src/index.js";
import { advanceSealed, sealedState, type SealedState } from "../../physics/src/index.js";

export interface Snapshot extends SealedState {
  readonly elapsedS: number;
  readonly exteriorK: number;
  readonly volumeM3: number;
  readonly energyErrorJ: number;
}

export class SealedSimulation {
  readonly #volume: number;
  #state: SealedState;
  #exteriorK: number;
  #elapsedS = 0;
  #initialEnergyJ: number;

  constructor(dimensions: RoomDimensions, initialK: number, exteriorK: number) {
    this.#volume = roomVolumeM3(dimensions);
    this.#exteriorK = kelvin(exteriorK);
    this.#state = sealedState(initialK, this.#volume);
    this.#initialEnergyJ = this.#state.internalEnergyJ;
  }

  setExterior(temperatureK: number): void {
    this.#exteriorK = kelvin(temperatureK);
  }

  advance(seconds: number): void {
    const next = advanceSealed(this.#state, this.#exteriorK, seconds);
    const elapsed = this.#elapsedS + seconds;
    if (!Number.isFinite(elapsed)) throw new RangeError("Clock overflow.");
    this.#state = next;
    this.#elapsedS = elapsed;
  }

  reset(initialK: number): void {
    this.#state = sealedState(initialK, this.#volume);
    this.#initialEnergyJ = this.#state.internalEnergyJ;
    this.#elapsedS = 0;
  }

  snapshot(): Snapshot {
    return Object.freeze({
      ...this.#state,
      elapsedS: this.#elapsedS,
      exteriorK: this.#exteriorK,
      volumeM3: this.#volume,
      energyErrorJ: this.#state.internalEnergyJ - this.#initialEnergyJ,
    });
  }
}

export {
  SealedDiffusionSimulation,
  MAX_ADVANCE_SUBSTEPS,
  MAX_ADVANCE_CELL_UPDATES,
  type DiffusionSnapshot,
} from "./sealed-diffusion-simulation.js";

export {
  createSealedDiffusionCosineCase,
  createSealedConvectionCosineCase,
} from "./diffusion-cosine-case.js";

export {
  SealedConvectionSimulation,
  type ConvectionSnapshot,
  type ConvectionThermalDiagnostics,
} from "./sealed-convection-simulation.js";
export {
  CONVECTION_WORK_LIMITS,
  MAX_CONVECTION_PRESSURE_TRANSFORM_TERMS,
  MAX_CONVECTION_PRESSURE_FFT_WORK_UNITS,
  type ConvectionWorkLimits,
  type ConvectionWork,
  type ConvectionMechanicalBalance,
} from "./convection-budget.js";
export {
  type SealedConvectionOptions,
  type ConvectionStepDiagnostics,
  type ConvectionProjectionDiagnostics,
  type ConvectionPressureMethod,
  type ThermalAdvectionScheme,
} from "./sealed-convection-step.js";

export {
  diagnoseConvectionVelocityDissipation,
  type VelocityDissipationDiagnostics,
} from "./velocity-dissipation-diagnostics.js";

export { runManufacturedWallViscosity } from "./manufactured-wall-viscosity.js";

export {
  createFixedApertureConvectionStepper,
  createFixedMultiApertureConvectionStepper,
  type FixedMultiApertureConvectionAttempt,
  type FixedMultiApertureConvectionState,
  type FixedMultiApertureConvectionStepDiagnostics,
  type FixedMultiApertureConvectionStepper,
  type OpeningStepBalance,
  type FixedApertureConvectionOptions,
  type FixedApertureStepLimits,
  type FixedApertureStepBalance,
  type FixedApertureConvectionStepDiagnostics,
  type FixedApertureConvectionState,
  type FixedApertureConvectionAttempt,
  type FixedApertureConvectionStepper,
} from "./fixed-aperture-convection-step.js";

export {
  FixedApertureConvectionSimulation,
  FixedMultiApertureConvectionSimulation,
  type FixedMultiApertureConvectionSnapshot,
  type FixedApertureClockOptions,
  type FixedApertureClockLimits,
  type FixedApertureClockBalance,
  type FixedApertureConvectionSnapshot,
} from "./fixed-aperture-convection-simulation.js";
export { type OpeningClockBalance } from "./fixed-aperture-clock-opening-ledger.js";

export {
  diagnoseFixedApertureHeightProfile,
  diagnoseFixedMultiApertureHeightProfiles,
  type ApertureHeightBand,
  type OpeningHeightProfile,
} from "./fixed-aperture-height-profile.js";
export { createFixedInteriorThermalReplayReference } from "./fixed-interior-thermal-replay-reference.js";
