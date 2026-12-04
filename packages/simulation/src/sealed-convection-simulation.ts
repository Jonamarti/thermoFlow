import {
  inspectBuilding,
  inspectScenario,
  inspectThermalBoundaries,
  kelvin,
  THERMAL_SURFACES,
  type ThermalBoundarySet,
} from "../../domain/src/index.js";
import { createSealedMacGrid, type SealedMacGrid } from "../../mesh/src/index.js";
import {
  createSealedMacOperators,
  diagnoseThermalTransport,
  type ThermalTransportDiagnostics,
  DRY_AIR_DENSITY_KG_M3,
  type BoundaryDiffusionDiagnostics,
  type SurfaceValues,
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

export interface ConvectionThermalDiagnostics extends ThermalTransportDiagnostics {
  /** The instantaneous donor-cell flux is only a reference for FCT runs. */
  readonly advectiveFluxScheme: "donor-cell" | "donor-cell-reference";
  readonly elapsedS: number;
  readonly conductivityWmK: number;
  readonly boundaries: ThermalBoundarySet;
}

export interface ConvectionSnapshot extends BoundaryDiffusionDiagnostics {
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
  readonly boundaries: ThermalBoundarySet;
  readonly surfaceEnergyJ: SurfaceValues;
  readonly netBoundaryEnergyJ: number;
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

function zeros() {
  return { xMin: 0, xMax: 0, yMin: 0, yMax: 0, floor: 0, ceiling: 0 };
}

function emptyHeat() {
  return { values: Object.freeze(zeros()), corrections: Object.freeze(zeros()) };
}

function addHeat(old: ReturnType<typeof emptyHeat>, step: SurfaceValues) {
  const values = zeros();
  const corrections = zeros();
  for (const surface of THERMAL_SURFACES) {
    const adjusted = step[surface] - old.corrections[surface];
    values[surface] = old.values[surface] + adjusted;
    corrections[surface] = values[surface] - old.values[surface] - adjusted;
    if (!Number.isFinite(values[surface]) || !Number.isFinite(corrections[surface])) {
      throw new RangeError("Thermal ledger overflow.");
    }
  }
  return { values: Object.freeze(values), corrections: Object.freeze(corrections) };
}

function sumHeat(values: SurfaceValues): number {
  let sum = 0;
  let correction = 0;
  for (const surface of THERMAL_SURFACES) {
    const adjusted = values[surface] - correction;
    const next = sum + adjusted;
    correction = next - sum - adjusted;
    sum = next;
  }
  if (!Number.isFinite(sum)) throw new RangeError("Thermal ledger overflow.");
  return sum;
}

function thermalError(initial: number, current: number, heat: ReturnType<typeof emptyHeat>) {
  const absolute = THERMAL_SURFACES.reduce((sum, s) => sum + Math.abs(heat.values[s]), 0);
  const scale = absolute === 0 ? initial : Math.max(initial, current, absolute);
  if (!Number.isFinite(scale)) throw new RangeError("Thermal ledger scale overflow.");
  return (current - initial - sumHeat(heat.values)) / scale;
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

/** Bounded, transactional CPU Float64 clock for a closed impermeable room. */
export class SealedConvectionSimulation {
  readonly #grid: SealedMacGrid;
  #stepper: ReturnType<typeof createConvectionStepper>;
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
  #heat = emptyHeat();

  constructor(
    buildingInput: unknown,
    scenarioInput: unknown,
    options: SealedConvectionOptions,
    initialTemperatureK?: Float64Array,
    initialVelocity?: MacFaceField,
    limits: ConvectionWorkLimits = {},
    boundaries?: ThermalBoundarySet,
  ) {
    const building = inspectBuilding(buildingInput).document;
    const scenario = inspectScenario(scenarioInput, building);
    this.#grid = createSealedMacGrid(building, scenario);
    this.#limits = checkedLimits(limits);
    this.#stepper = createConvectionStepper(this.grid, options, boundaries);
    const separable = this.#stepper.configuration.pressureMethod === "separable-dct";
    this.#work = emptyWork(separable);
    this.#lastAdvance = emptyWork(separable);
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

  setThermalBoundaries(boundaries: ThermalBoundarySet): void {
    const stepper = createConvectionStepper(
      this.grid,
      this.#stepper.configuration,
      inspectThermalBoundaries(boundaries),
    );
    const thermal = stepper.diagnoseThermal(this.#state.temperatureK);
    this.#stepper = stepper;
    this.#state = { ...this.#state, thermal };
  }

  advanceTo(targetS: number): void {
    if (!Number.isFinite(targetS) || targetS < this.#elapsedS || targetS > this.#durationS) {
      throw new RangeError("Target time is outside the remaining scenario duration.");
    }
    if (targetS === this.#elapsedS) return;
    const budget = new AdvanceBudget(
      this.#limits,
      this.grid.totalFaceCount,
      this.#stepper.configuration.pressureMethod === "separable-dct",
    );
    let elapsed = this.#elapsedS;
    let state = this.#state;
    let mechanical = this.#mechanical;
    let heat = this.#heat;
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
        heat = addHeat(heat, next.lastStep!.surfaceEnergyJ);
        const error = thermalError(initialEnergy, next.thermal.internalEnergyJ, heat);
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
    this.#heat = heat;
    this.#elapsedS = targetS;
    this.#lastAdvance = budget.work;
    this.#work = work;
  }

  reset(): void {
    const thermal = this.#stepper.diagnoseThermal(this.#initial.temperatureK);
    this.#state = { ...this.#initial, thermal };
    this.#heat = emptyHeat();
    this.#elapsedS = 0;
    this.#mechanical = initialBalance(this.#initial.kineticEnergyJ);
    const separable = this.#stepper.configuration.pressureMethod === "separable-dct";
    this.#work = emptyWork(separable);
    this.#lastAdvance = emptyWork(separable);
  }

  thermalDiagnostics(): ConvectionThermalDiagnostics {
    const conductivityWmK = this.#stepper.configuration.conductivityWmK;
    const boundaries = this.#stepper.boundaries;
    return Object.freeze({
      ...diagnoseThermalTransport(
        this.grid,
        conductivityWmK,
        boundaries,
        this.#state.temperatureK,
        this.#state.velocity,
      ),
      advectiveFluxScheme:
        this.#stepper.configuration.thermalAdvectionScheme === "fct-ssprk2"
          ? "donor-cell-reference"
          : "donor-cell",
      elapsedS: this.#elapsedS,
      conductivityWmK,
      boundaries,
    });
  }

  snapshot(): ConvectionSnapshot {
    const state = this.#state;
    const initialEnergyJ = this.#initial.thermal.internalEnergyJ;
    const netBoundaryEnergyJ = sumHeat(this.#heat.values);
    const energyErrorJ = state.thermal.internalEnergyJ - initialEnergyJ - netBoundaryEnergyJ;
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
      relativeEnergyError: thermalError(initialEnergyJ, state.thermal.internalEnergyJ, this.#heat),
      boundaries: this.#stepper.boundaries,
      surfaceEnergyJ: this.#heat.values,
      netBoundaryEnergyJ,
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
