import { inspectBuilding, inspectScenario, kelvin } from "../../domain/src/index.js";
import { createSealedMacGrid, type SealedMacGrid } from "../../mesh/src/index.js";
import {
  createSealedDiffusion,
  type DiffusionDiagnostics,
  type SealedDiffusion,
} from "../../physics/src/index.js";

export const MAX_ADVANCE_SUBSTEPS = 10_000;
export const MAX_ADVANCE_CELL_UPDATES = 2_000_000;

export interface DiffusionSnapshot extends DiffusionDiagnostics {
  /** Caller-owned copy, never an alias into simulation state. */
  readonly temperatureK: Float64Array;
  readonly elapsedS: number;
  readonly durationS: number;
  readonly exteriorK: number;
  readonly conductivityWmK: number;
  readonly diffusivityM2S: number;
  readonly requestedMaxStepS: number;
  /** Null means the operator has no finite diffusion step constraint. */
  readonly maxStableStepS: number | null;
  readonly effectiveMaxStepS: number;
  readonly substeps: number;
  readonly lastAdvanceSubsteps: number;
  readonly lastStepS: number;
  readonly maxUsedStepS: number;
  readonly initialEnergyJ: number;
  readonly energyErrorJ: number;
  readonly relativeEnergyError: number;
  readonly maxAbsStepRelativeEnergyError: number;
}

function checkBudget(count: number, cells: number, previous: number): void {
  if (
    !Number.isSafeInteger(count) ||
    count < 1 ||
    count > MAX_ADVANCE_SUBSTEPS ||
    count * cells > MAX_ADVANCE_CELL_UPDATES ||
    !Number.isSafeInteger(previous + count)
  ) {
    throw new RangeError("Advance exceeds substep or cell-update budget.");
  }
}

function partition(
  intervalS: number,
  capS: number,
  cells: number,
  previous: number,
): { count: number; dtS: number } {
  let count = Math.max(1, Math.ceil(intervalS / capS));
  checkBudget(count, cells, previous);
  let dtS = intervalS / count;
  if (dtS > capS) {
    count++;
    checkBudget(count, cells, previous);
    dtS = intervalS / count;
  }
  if (!Number.isFinite(dtS) || dtS <= 0 || dtS > capS) {
    throw new RangeError("Unrepresentable stable substep.");
  }
  return { count, dtS };
}

/** A physical clock and privately owned temperature field for sealed diffusion. */
export class SealedDiffusionSimulation {
  readonly #operator: SealedDiffusion;
  readonly #durationS: number;
  readonly #requestedMaxStepS: number;
  readonly #capS: number;
  readonly #initial: Float64Array;
  readonly #initialDiagnostics: DiffusionDiagnostics;
  #field: Float64Array;
  #diagnostics: DiffusionDiagnostics;
  #exteriorK: number;
  #elapsedS = 0;
  #substeps = 0;
  #lastAdvanceSubsteps = 0;
  #lastStepS = 0;
  #maxUsedStepS = 0;
  #maxAbsStepRelativeEnergyError = 0;

  constructor(
    buildingInput: unknown,
    scenarioInput: unknown,
    conductivityWmK: number,
    initialTemperatureK?: Float64Array,
  ) {
    const building = inspectBuilding(buildingInput).document;
    const scenario = inspectScenario(scenarioInput, building);
    const grid = createSealedMacGrid(building, scenario);
    this.#operator = createSealedDiffusion(grid, conductivityWmK);
    this.#durationS = scenario.time.durationS;
    this.#requestedMaxStepS = scenario.time.maxStepS;
    this.#capS = Math.min(this.#requestedMaxStepS, this.#operator.maxStableStepS);
    this.#exteriorK = scenario.exteriorTemperatureK;
    const initial =
      initialTemperatureK === undefined
        ? new Float64Array(grid.cellCount).fill(scenario.roomTemperatures[0]!.temperatureK)
        : initialTemperatureK;
    this.#initialDiagnostics = this.#operator.diagnose(initial);
    this.#initial = new Float64Array(initial);
    this.#field = new Float64Array(this.#initial);
    this.#diagnostics = this.#initialDiagnostics;
  }

  get grid(): SealedMacGrid {
    return this.#operator.grid;
  }

  setExterior(temperatureK: number): void {
    this.#exteriorK = kelvin(temperatureK);
  }

  /** Advance to an absolute physical time. An invalid or failed advance never commits. */
  advanceTo(targetS: number): void {
    if (!Number.isFinite(targetS) || targetS < this.#elapsedS || targetS > this.#durationS) {
      throw new RangeError("Target time is outside the remaining scenario duration.");
    }
    if (targetS === this.#elapsedS) return;
    const { count, dtS } = partition(
      targetS - this.#elapsedS,
      this.#capS,
      this.grid.cellCount,
      this.#substeps,
    );
    let field = this.#field;
    let diagnostics = this.#diagnostics;
    let maxError = this.#maxAbsStepRelativeEnergyError;
    for (let i = 0; i < count; i++) {
      const result = this.#operator.step(field, dtS);
      field = result.temperatureK;
      diagnostics = result.diagnostics;
      maxError = Math.max(maxError, Math.abs(result.relativeEnergyError));
    }
    const relativeError =
      (diagnostics.internalEnergyJ - this.#initialDiagnostics.internalEnergyJ) /
      this.#initialDiagnostics.internalEnergyJ;
    if (!Number.isFinite(relativeError) || !Number.isFinite(maxError)) {
      throw new RangeError("Nonfinite diffusion energy diagnostic.");
    }
    this.#field = field;
    this.#diagnostics = diagnostics;
    this.#elapsedS = targetS;
    this.#substeps += count;
    this.#lastAdvanceSubsteps = count;
    this.#lastStepS = dtS;
    this.#maxUsedStepS = Math.max(this.#maxUsedStepS, dtS);
    this.#maxAbsStepRelativeEnergyError = maxError;
  }

  /** Restore the original field and time, preserving the prescribed exterior. */
  reset(): void {
    this.#field = new Float64Array(this.#initial);
    this.#diagnostics = this.#initialDiagnostics;
    this.#elapsedS = 0;
    this.#substeps = 0;
    this.#lastAdvanceSubsteps = 0;
    this.#lastStepS = 0;
    this.#maxUsedStepS = 0;
    this.#maxAbsStepRelativeEnergyError = 0;
  }

  snapshot(): DiffusionSnapshot {
    const initialEnergyJ = this.#initialDiagnostics.internalEnergyJ;
    const energyErrorJ = this.#diagnostics.internalEnergyJ - initialEnergyJ;
    const stable = this.#operator.maxStableStepS;
    return Object.freeze({
      ...this.#diagnostics,
      temperatureK: new Float64Array(this.#field),
      elapsedS: this.#elapsedS,
      durationS: this.#durationS,
      exteriorK: this.#exteriorK,
      conductivityWmK: this.#operator.conductivityWmK,
      diffusivityM2S: this.#operator.diffusivityM2S,
      requestedMaxStepS: this.#requestedMaxStepS,
      maxStableStepS: Number.isFinite(stable) ? stable : null,
      effectiveMaxStepS: this.#capS,
      substeps: this.#substeps,
      lastAdvanceSubsteps: this.#lastAdvanceSubsteps,
      lastStepS: this.#lastStepS,
      maxUsedStepS: this.#maxUsedStepS,
      initialEnergyJ,
      energyErrorJ,
      relativeEnergyError: energyErrorJ / initialEnergyJ,
      maxAbsStepRelativeEnergyError: this.#maxAbsStepRelativeEnergyError,
    });
  }
}
