import { inspectBuilding, inspectScenario, kelvin } from "../../domain/src/index.js";
import { createSealedMacGrid, type SealedMacGrid } from "../../mesh/src/index.js";
import {
  createSealedMacOperators,
  DRY_AIR_DENSITY_KG_M3,
  type DiffusionDiagnostics,
  type MacFaceField,
} from "../../physics/src/index.js";
import {
  accumulateBalance,
  addWork,
  AdvanceBudget,
  checkedLimits,
  emptyWork,
  initialBalance,
  type ConvectionMechanicalBalance,
  type ConvectionWork,
  type ConvectionWorkLimits,
} from "./convection-budget.js";
import {
  copyVelocity,
  createConvectionStepper,
  type ConvectionState,
  type ConvectionStepDiagnostics,
  type SealedConvectionOptions,
} from "./sealed-convection-step.js";

export interface ConvectionSnapshot extends DiffusionDiagnostics {
  readonly temperatureK: Float64Array;
  readonly velocity: MacFaceField;
  /** Last accepted perturbation pressure, not atmospheric pressure; null before any step. */
  readonly pressurePa: Float64Array | null;
  readonly elapsedS: number;
  readonly durationS: number;
  readonly requestedMaxStepS: number;
  readonly exteriorK: number;
  readonly massKg: number;
  readonly massFlowKgS: 0;
  readonly configuration: SealedConvectionOptions;
  readonly initialEnergyJ: number;
  readonly energyErrorJ: number;
  readonly relativeEnergyError: number;
  readonly kineticEnergyJ: number;
  readonly maxAbsComponentMps: number;
  readonly maxDensityAnomaly: number;
  readonly mechanicalBalance: ConvectionMechanicalBalance;
  readonly lastStep: ConvectionStepDiagnostics | null;
  readonly work: ConvectionWork;
  readonly lastAdvance: ConvectionWork;
}

/** Divide the remaining interval to avoid a tiny artificial final step. */
function chooseStep(remaining: number, cap: number): number {
  let count = Math.max(1, Math.ceil(remaining / cap));
  if (!Number.isSafeInteger(count)) throw new RangeError("Unrepresentable convection partition.");
  let dt = remaining / count;
  if (dt > cap) {
    count++;
    if (!Number.isSafeInteger(count)) throw new RangeError("Unrepresentable convection partition.");
    dt = remaining / count;
  }
  if (!Number.isFinite(dt) || dt <= 0 || dt > cap) {
    throw new RangeError("Unrepresentable convection time step.");
  }
  return dt;
}

/** Bounded, transactional CPU Float64 clock for a closed adiabatic room. */
export class SealedConvectionSimulation {
  readonly #grid: SealedMacGrid;
  readonly #stepper: ReturnType<typeof createConvectionStepper>;
  readonly #limits: Required<ConvectionWorkLimits>;
  readonly #durationS: number;
  readonly #requestedMaxStepS: number;
  readonly #initial: ConvectionState;
  #state: ConvectionState;
  #exteriorK: number;
  #elapsedS = 0;
  #mechanical: ConvectionMechanicalBalance;
  #work = emptyWork();
  #lastAdvance = emptyWork();

  constructor(
    buildingInput: unknown,
    scenarioInput: unknown,
    options: SealedConvectionOptions,
    initialTemperatureK?: Float64Array,
    initialVelocity?: MacFaceField,
    limits: ConvectionWorkLimits = {},
  ) {
    const building = inspectBuilding(buildingInput).document;
    const scenario = inspectScenario(scenarioInput, building);
    this.#grid = createSealedMacGrid(building, scenario);
    this.#limits = checkedLimits(limits);
    this.#stepper = createConvectionStepper(this.grid, options);
    this.#durationS = scenario.time.durationS;
    this.#requestedMaxStepS = scenario.time.maxStepS;
    this.#exteriorK = scenario.exteriorTemperatureK;
    const temperature =
      initialTemperatureK === undefined
        ? new Float64Array(this.grid.cellCount).fill(scenario.roomTemperatures[0]!.temperatureK)
        : initialTemperatureK;
    const velocity =
      initialVelocity === undefined
        ? createSealedMacOperators(this.grid).zeroFaceField()
        : initialVelocity;
    this.#initial = this.#stepper.initialize(temperature, velocity);
    this.#state = this.#initial;
    this.#mechanical = initialBalance(this.#initial.kineticEnergyJ);
  }

  get grid(): SealedMacGrid {
    return this.#grid;
  }

  setExterior(temperatureK: number): void {
    this.#exteriorK = kelvin(temperatureK);
  }

  advanceTo(targetS: number): void {
    if (!Number.isFinite(targetS) || targetS < this.#elapsedS || targetS > this.#durationS) {
      throw new RangeError("Target time is outside the remaining scenario duration.");
    }
    if (targetS === this.#elapsedS) return;
    const budget = new AdvanceBudget(this.#limits, this.grid.totalFaceCount);
    let elapsed = this.#elapsedS;
    let state = this.#state;
    let mechanical = this.#mechanical;
    const staticCap = Math.min(this.#requestedMaxStepS, this.#stepper.staticCapS);
    while (elapsed < targetS) {
      const momentum = this.#stepper.prepare(state.velocity);
      const remaining = targetS - elapsed;
      let dt = chooseStep(remaining, Math.min(staticCap, momentum.maxAllowedStepS));
      for (;;) {
        const nextTime = dt === remaining ? targetS : elapsed + dt;
        if (nextTime <= elapsed || nextTime > targetS) {
          throw new RangeError("Unrepresentable convection clock advance.");
        }
        const attempt = this.#stepper.attempt(state, momentum, dt, budget.startAttempt());
        budget.finishAttempt(attempt.projection, attempt.accepted);
        if (!attempt.accepted) {
          // A newly accelerated carrier can require a smaller physical step.
          // Only a diagnosed post-projection stability bound permits a retry.
          dt = chooseStep(remaining, Math.min(dt / 2, attempt.capS));
          continue;
        }
        const next = attempt.state;
        const initialEnergy = this.#initial.thermal.internalEnergyJ;
        const error = (next.thermal.internalEnergyJ - initialEnergy) / initialEnergy;
        if (!Number.isFinite(error) || Math.abs(error) > 1e-10) {
          throw new RangeError("Convection cumulative thermal energy balance failed.");
        }
        mechanical = accumulateBalance(mechanical, next.lastStep!);
        state = next;
        elapsed = nextTime;
        break;
      }
    }
    const work = addWork(this.#work, budget.work);
    // Commit once, after every substep and budget/balance check succeeds.
    this.#state = state;
    this.#mechanical = mechanical;
    this.#elapsedS = targetS;
    this.#lastAdvance = budget.work;
    this.#work = work;
  }

  reset(): void {
    this.#state = this.#initial;
    this.#elapsedS = 0;
    this.#mechanical = initialBalance(this.#initial.kineticEnergyJ);
    this.#work = emptyWork();
    this.#lastAdvance = emptyWork();
  }

  snapshot(): ConvectionSnapshot {
    const state = this.#state;
    const initialEnergyJ = this.#initial.thermal.internalEnergyJ;
    const energyErrorJ = state.thermal.internalEnergyJ - initialEnergyJ;
    return Object.freeze({
      ...state.thermal,
      temperatureK: new Float64Array(state.temperatureK),
      velocity: copyVelocity(state.velocity),
      pressurePa: state.pressurePa === null ? null : new Float64Array(state.pressurePa),
      elapsedS: this.#elapsedS,
      durationS: this.#durationS,
      requestedMaxStepS: this.#requestedMaxStepS,
      exteriorK: this.#exteriorK,
      massKg: this.grid.cellVolumeM3 * this.grid.cellCount * DRY_AIR_DENSITY_KG_M3,
      massFlowKgS: 0,
      configuration: this.#stepper.configuration,
      initialEnergyJ,
      energyErrorJ,
      relativeEnergyError: energyErrorJ / initialEnergyJ,
      kineticEnergyJ: state.kineticEnergyJ,
      maxAbsComponentMps: state.maxAbsComponentMps,
      maxDensityAnomaly: state.maxDensityAnomaly,
      mechanicalBalance: this.#mechanical,
      lastStep: state.lastStep,
      work: this.#work,
      lastAdvance: this.#lastAdvance,
    });
  }
}
