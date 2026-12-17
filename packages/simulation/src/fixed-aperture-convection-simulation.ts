import {
  inspectBuilding,
  inspectScenario,
  THERMAL_SURFACES,
  type ThermalBoundarySet,
} from "../../domain/src/index.js";
import {
  createFixedApertureMacGrid,
  createFixedMultiApertureMacGrid,
  type FixedApertureMacGrid,
  type FixedMultiApertureMacGrid,
} from "../../mesh/src/index.js";
import {
  createFixedApertureBuoyancy,
  createFixedMultiApertureBuoyancy,
  createFixedApertureMacOperators,
  createFixedMultiApertureMacOperators,
  createFixedApertureWallDiffusion,
  createFixedMultiApertureWallDiffusion,
  DRY_AIR_DENSITY_KG_M3,
  type BoundaryDiffusionDiagnostics,
  type FixedApertureBuoyancy,
  type FixedApertureMacOperators,
  type FixedApertureWallDiffusion,
  type MacFaceField,
  type SurfaceValues,
} from "../../physics/src/index.js";
import {
  addWork,
  AdvanceBudget,
  checkedLimits,
  emptyWork,
  type ConvectionWork,
  type ConvectionWorkLimits,
} from "./convection-budget.js";
import {
  createFixedApertureConvectionStepper,
  createFixedMultiApertureConvectionStepper,
  type FixedApertureConvectionOptions,
  type FixedApertureConvectionStepDiagnostics,
  type FixedApertureConvectionStepper,
  type FixedMultiApertureConvectionStepDiagnostics,
} from "./fixed-aperture-convection-step.js";
import {
  addOpeningLedger,
  emptyOpeningLedger,
  openingBalances,
  type OpeningClockBalance,
  type OpeningLedger,
} from "./fixed-aperture-clock-opening-ledger.js";
import { copyVelocity } from "./sealed-convection-step.js";

const RHO = DRY_AIR_DENSITY_KG_M3;
const AXES = ["x", "y", "z"] as const;
const RELATIVE_TOLERANCE = 1e-10;

export type FixedApertureClockOptions = Omit<
  FixedApertureConvectionOptions,
  "exteriorTemperatureK"
>;
export type FixedApertureClockLimits = Pick<
  ConvectionWorkLimits,
  "maxAttempts" | "maxAttemptFaceUpdates" | "maxPressureIterations" | "maxPressureFaceVisits"
>;

const KEYS = [
  "momentumEnergyChangeJ",
  "viscosityEnergyChangeJ",
  "buoyancyWorkJ",
  "projectionEnergyChangeJ",
  "absoluteMechanicalExchangeJ",
  "apertureThermalEnergyJ",
  "wallThermalEnergyJ",
  "absoluteThermalExchangeJ",
  "grossInflowM3",
  "grossOutflowM3",
  "netOutwardM3",
  "netOutwardKg",
  "integratedDivergenceM3",
  "volumeRoundoffToleranceM3",
  "maxNetVolumeImbalanceM3",
  ...THERMAL_SURFACES,
] as const;
type Key = (typeof KEYS)[number];
type Totals = Record<Key, number>;

interface Ledger {
  readonly values: Readonly<Totals>;
  readonly corrections: Readonly<Totals>;
}

export interface FixedApertureClockBalance {
  readonly initialKineticEnergyJ: number;
  readonly finalKineticEnergyJ: number;
  readonly momentumEnergyChangeJ: number;
  readonly viscosityEnergyChangeJ: number;
  readonly buoyancyWorkJ: number;
  readonly projectionEnergyChangeJ: number;
  readonly absoluteMechanicalExchangeJ: number;
  readonly mechanicalErrorJ: number;
  readonly initialInternalEnergyJ: number;
  readonly finalInternalEnergyJ: number;
  readonly apertureThermalEnergyJ: number;
  readonly wallThermalEnergyJ: number;
  readonly surfaceEnergyJ: SurfaceValues;
  readonly absoluteThermalExchangeJ: number;
  readonly thermalErrorJ: number;
  readonly thermalRelativeError: number;
  readonly grossInflowM3: number;
  readonly grossOutflowM3: number;
  readonly netOutwardM3: number;
  readonly grossInflowKg: number;
  readonly grossOutflowKg: number;
  readonly netOutwardKg: number;
  readonly integratedDivergenceM3: number;
  readonly volumeBalanceErrorM3: number;
  readonly grossVolumeIdentityErrorM3: number;
  readonly massIdentityErrorKg: number;
  readonly volumeRoundoffToleranceM3: number;
  readonly maxNetVolumeImbalanceM3: number;
}

type OpenGrid = FixedApertureMacGrid | FixedMultiApertureMacGrid;

interface ClockState<
  D extends FixedApertureConvectionStepDiagnostics = FixedApertureConvectionStepDiagnostics,
> {
  readonly temperatureK: Float64Array;
  readonly velocity: MacFaceField;
  readonly pressurePa: Float64Array | null;
  readonly thermal: BoundaryDiffusionDiagnostics;
  readonly kineticEnergyJ: number;
  readonly lastStep: D | null;
}

export interface FixedApertureConvectionSnapshot<
  D extends FixedApertureConvectionStepDiagnostics = FixedApertureConvectionStepDiagnostics,
> extends BoundaryDiffusionDiagnostics {
  readonly temperatureK: Float64Array;
  readonly velocity: MacFaceField;
  readonly pressurePa: Float64Array | null;
  readonly elapsedS: number;
  readonly durationS: number;
  readonly requestedMaxStepS: number;
  readonly referenceMassKg: number;
  readonly configuration: FixedApertureConvectionOptions;
  readonly boundaries: ThermalBoundarySet;
  readonly kineticEnergyJ: number;
  readonly balance: FixedApertureClockBalance;
  readonly lastStep: D | null;
  readonly work: ConvectionWork;
  readonly lastAdvance: ConvectionWork;
}

export interface FixedMultiApertureConvectionSnapshot
  extends FixedApertureConvectionSnapshot<FixedMultiApertureConvectionStepDiagnostics> {
  readonly balanceByOpening: readonly OpeningClockBalance[];
}

interface ClockFactories<
  Grid extends OpenGrid,
  D extends FixedApertureConvectionStepDiagnostics,
  Extra,
> {
  grid(building: unknown, scenario: unknown): Grid;
  stepper(
    grid: Grid,
    options: FixedApertureConvectionOptions,
    boundaries?: ThermalBoundarySet,
  ): FixedApertureConvectionStepper<Grid, D>;
  mac(grid: Grid): Pick<FixedApertureMacOperators, "zeroFaceField" | "faceDualVolumeM3">;
  wall(
    grid: Grid,
    conductivity: number,
    boundaries: ThermalBoundarySet,
  ): Pick<FixedApertureWallDiffusion, "diagnose">;
  buoyancy(
    grid: Grid,
    options: FixedApertureBuoyancy["options"],
  ): Pick<FixedApertureBuoyancy, "acceleration">;
  emptyExtra(grid: Grid): Extra;
  addExtra(old: Extra, diagnostics: D, global: FixedApertureClockBalance): Extra;
}

function finite(value: number): number {
  if (!Number.isFinite(value)) throw new RangeError("Nonfinite aperture clock arithmetic.");
  return value === 0 ? 0 : value;
}

function zeros(): Totals {
  return Object.fromEntries(KEYS.map((key) => [key, 0])) as Totals;
}

function emptyLedger(): Ledger {
  return { values: Object.freeze(zeros()), corrections: Object.freeze(zeros()) };
}

function addLedger(old: Ledger, d: FixedApertureConvectionStepDiagnostics): Ledger {
  const b = d.balance;
  const increments: Totals = {
    momentumEnergyChangeJ: b.momentumEnergyChangeJ,
    viscosityEnergyChangeJ: b.viscosityEnergyChangeJ,
    buoyancyWorkJ: b.buoyancyWorkJ,
    projectionEnergyChangeJ: b.projectionEnergyChangeJ,
    absoluteMechanicalExchangeJ:
      Math.abs(b.momentumEnergyChangeJ) +
      Math.abs(b.viscosityEnergyChangeJ) +
      Math.abs(b.buoyancyWorkJ) +
      Math.abs(b.projectionEnergyChangeJ),
    apertureThermalEnergyJ: b.apertureThermalEnergyJ,
    wallThermalEnergyJ: b.wallThermalEnergyJ,
    absoluteThermalExchangeJ:
      Math.abs(b.apertureThermalEnergyJ) +
      THERMAL_SURFACES.reduce((s, key) => s + Math.abs(d.wallSurfaceEnergyJ[key]), 0),
    grossInflowM3: b.grossInflowM3,
    grossOutflowM3: b.grossOutflowM3,
    netOutwardM3: b.netOutwardM3,
    netOutwardKg: b.netOutwardKg,
    integratedDivergenceM3: d.dtS * d.projection.integratedDivergenceM3S,
    volumeRoundoffToleranceM3: d.dtS * d.projection.volumeRoundoffToleranceM3S,
    maxNetVolumeImbalanceM3: d.dtS * d.projection.maxNetVolumeImbalanceM3S,
    ...d.wallSurfaceEnergyJ,
  };
  const values = zeros();
  const corrections = zeros();
  for (const key of KEYS) {
    const term = finite(increments[key] - old.corrections[key]);
    values[key] = finite(old.values[key] + term);
    corrections[key] = finite(values[key] - old.values[key] - term);
  }
  return { values: Object.freeze(values), corrections: Object.freeze(corrections) };
}

function balance(
  initial: ClockState,
  state: ClockState,
  ledger: Ledger,
): FixedApertureClockBalance {
  const v = ledger.values;
  const mechanicalErrorJ = finite(
    state.kineticEnergyJ -
      initial.kineticEnergyJ -
      v.momentumEnergyChangeJ -
      v.viscosityEnergyChangeJ -
      v.buoyancyWorkJ -
      v.projectionEnergyChangeJ,
  );
  const mechanicalScale = Math.max(
    initial.kineticEnergyJ,
    state.kineticEnergyJ,
    v.absoluteMechanicalExchangeJ,
  );
  const thermalErrorJ = finite(
    state.thermal.internalEnergyJ -
      initial.thermal.internalEnergyJ -
      v.apertureThermalEnergyJ -
      v.wallThermalEnergyJ,
  );
  const thermalRelativeError = finite(
    thermalErrorJ /
      Math.max(
        initial.thermal.internalEnergyJ,
        state.thermal.internalEnergyJ,
        v.absoluteThermalExchangeJ,
      ),
  );
  const surfaceEnergyJ = Object.freeze({
    xMin: v.xMin,
    xMax: v.xMax,
    yMin: v.yMin,
    yMax: v.yMax,
    floor: v.floor,
    ceiling: v.ceiling,
  });
  const wallError = finite(
    v.wallThermalEnergyJ - THERMAL_SURFACES.reduce((s, key) => s + surfaceEnergyJ[key], 0),
  );
  const volumeBalanceErrorM3 = finite(v.netOutwardM3 - v.integratedDivergenceM3);
  const grossVolumeIdentityErrorM3 = finite(v.grossOutflowM3 - v.grossInflowM3 - v.netOutwardM3);
  const massIdentityErrorKg = finite(v.netOutwardKg - RHO * v.netOutwardM3);
  const volumeTolerance = finite(
    v.volumeRoundoffToleranceM3 +
      64 *
        Number.EPSILON *
        (v.grossInflowM3 + v.grossOutflowM3 + Math.abs(v.integratedDivergenceM3)),
  );
  if (
    Math.abs(mechanicalErrorJ) > RELATIVE_TOLERANCE * mechanicalScale ||
    Math.abs(thermalRelativeError) > RELATIVE_TOLERANCE ||
    Math.abs(wallError) > RELATIVE_TOLERANCE * v.absoluteThermalExchangeJ ||
    Math.abs(volumeBalanceErrorM3) > volumeTolerance ||
    Math.abs(grossVolumeIdentityErrorM3) > volumeTolerance ||
    Math.abs(v.netOutwardM3) > v.maxNetVolumeImbalanceM3 + volumeTolerance ||
    Math.abs(massIdentityErrorKg) > RHO * volumeTolerance
  ) {
    throw new RangeError("Cumulative aperture balance failed.");
  }
  return Object.freeze({
    initialKineticEnergyJ: initial.kineticEnergyJ,
    finalKineticEnergyJ: state.kineticEnergyJ,
    momentumEnergyChangeJ: v.momentumEnergyChangeJ,
    viscosityEnergyChangeJ: v.viscosityEnergyChangeJ,
    buoyancyWorkJ: v.buoyancyWorkJ,
    projectionEnergyChangeJ: v.projectionEnergyChangeJ,
    absoluteMechanicalExchangeJ: v.absoluteMechanicalExchangeJ,
    mechanicalErrorJ,
    initialInternalEnergyJ: initial.thermal.internalEnergyJ,
    finalInternalEnergyJ: state.thermal.internalEnergyJ,
    apertureThermalEnergyJ: v.apertureThermalEnergyJ,
    wallThermalEnergyJ: v.wallThermalEnergyJ,
    surfaceEnergyJ,
    absoluteThermalExchangeJ: v.absoluteThermalExchangeJ,
    thermalErrorJ,
    thermalRelativeError,
    grossInflowM3: v.grossInflowM3,
    grossOutflowM3: v.grossOutflowM3,
    netOutwardM3: v.netOutwardM3,
    grossInflowKg: finite(RHO * v.grossInflowM3),
    grossOutflowKg: finite(RHO * v.grossOutflowM3),
    netOutwardKg: v.netOutwardKg,
    integratedDivergenceM3: v.integratedDivergenceM3,
    volumeBalanceErrorM3,
    grossVolumeIdentityErrorM3,
    massIdentityErrorKg,
    volumeRoundoffToleranceM3: volumeTolerance,
    maxNetVolumeImbalanceM3: v.maxNetVolumeImbalanceM3,
  });
}

function chooseStep(remaining: number, cap: number): number {
  let count = Math.max(1, Math.ceil(remaining / cap));
  if (!Number.isSafeInteger(count)) throw new RangeError("Unrepresentable aperture partition.");
  let dt = remaining / count;
  if (dt > cap) {
    count++;
    if (!Number.isSafeInteger(count)) throw new RangeError("Unrepresentable aperture partition.");
    dt = remaining / count;
  }
  if (!Number.isFinite(dt) || dt <= 0 || dt > cap) {
    throw new RangeError("Unrepresentable aperture time step.");
  }
  return dt;
}

/** Bounded fixed-geometry reference clock; no renderer or dynamic window commands. */
class MixedApertureConvectionSimulation<
  Grid extends OpenGrid,
  D extends FixedApertureConvectionStepDiagnostics,
  Extra,
> {
  readonly #grid: Grid;
  readonly #stepper: FixedApertureConvectionStepper<Grid, D>;
  readonly #factories: ClockFactories<Grid, D, Extra>;
  readonly #initialExtra: Extra;
  #extra: Extra;
  readonly #limits: Required<ConvectionWorkLimits>;
  readonly #durationS: number;
  readonly #requestedMaxStepS: number;
  readonly #initial: ClockState<D>;
  #state: ClockState<D>;
  #elapsedS = 0;
  #ledger = emptyLedger();
  #work = emptyWork();
  #lastAdvance = emptyWork();

  constructor(
    factories: ClockFactories<Grid, D, Extra>,
    buildingInput: unknown,
    scenarioInput: unknown,
    options: FixedApertureClockOptions,
    initialTemperatureK?: Float64Array,
    initialVelocity?: MacFaceField,
    limits: FixedApertureClockLimits = {},
    boundaries?: ThermalBoundarySet,
  ) {
    const building = inspectBuilding(buildingInput).document;
    const scenario = inspectScenario(scenarioInput, building);
    this.#factories = factories;
    this.#grid = factories.grid(building, scenario);
    this.#initialExtra = factories.emptyExtra(this.#grid);
    this.#extra = this.#initialExtra;
    this.#limits = checkedLimits(limits);
    this.#durationS = scenario.time.durationS;
    this.#requestedMaxStepS = scenario.time.maxStepS;
    // The scenario is the only exterior temperature source for the open clock.
    this.#stepper = factories.stepper(
      this.grid,
      {
        conductivityWmK: options.conductivityWmK,
        viscosityM2S: options.viscosityM2S,
        thermalExpansionPerK: options.thermalExpansionPerK,
        gravityMps2: options.gravityMps2,
        exteriorTemperatureK: scenario.exteriorTemperatureK,
      },
      boundaries,
    );
    const mac = factories.mac(this.grid);
    const temperature =
      initialTemperatureK ??
      new Float64Array(this.grid.cellCount).fill(scenario.roomTemperatures[0]!.temperatureK);
    const velocity = initialVelocity ?? mac.zeroFaceField();
    this.#stepper.initialCapS(velocity);
    const config = this.#stepper.configuration;
    const thermal = factories
      .wall(this.grid, config.conductivityWmK, this.#stepper.boundaries)
      .diagnose(temperature);
    factories
      .buoyancy(this.grid, {
        referenceTemperatureK: config.exteriorTemperatureK,
        densityKgM3: RHO,
        thermalExpansionPerK: config.thermalExpansionPerK,
        gravityMps2: config.gravityMps2,
      })
      .acceleration(temperature);
    let kineticEnergyJ = 0;
    for (const axis of AXES) {
      for (let i = 0; i < velocity[axis].length; i++) {
        kineticEnergyJ = finite(
          kineticEnergyJ + 0.5 * RHO * mac.faceDualVolumeM3(axis, i) * velocity[axis][i]! ** 2,
        );
      }
    }
    this.#initial = {
      temperatureK: new Float64Array(temperature),
      velocity: copyVelocity(velocity),
      pressurePa: null,
      thermal,
      kineticEnergyJ,
      lastStep: null,
    };
    this.#state = this.#initial;
  }

  get grid(): Grid {
    return this.#grid;
  }

  protected get extraLedger(): Extra {
    return this.#extra;
  }

  advanceTo(targetS: number): void {
    if (!Number.isFinite(targetS) || targetS < this.#elapsedS || targetS > this.#durationS) {
      throw new RangeError("Target time outside fixed aperture scenario duration.");
    }
    if (targetS === this.#elapsedS) return;
    const budget = new AdvanceBudget(this.#limits, this.grid.totalFaceCount);
    let state = this.#state;
    let ledger = this.#ledger;
    let extra = this.#extra;
    let elapsed = this.#elapsedS;
    while (elapsed < targetS) {
      const remaining = targetS - elapsed;
      const cap = Math.min(this.#requestedMaxStepS, this.#stepper.initialCapS(state.velocity));
      let dt = chooseStep(remaining, cap);
      for (;;) {
        const nextTime = dt === remaining ? targetS : elapsed + dt;
        if (nextTime <= elapsed || nextTime > targetS) {
          throw new RangeError("Unrepresentable aperture clock advance.");
        }
        const attempt = this.#stepper.attempt(
          state.temperatureK,
          state.velocity,
          dt,
          budget.startAttempt(),
        );
        const projection = attempt.accepted
          ? attempt.state.diagnostics.projection
          : attempt.projection;
        budget.finishAttempt(projection, attempt.accepted);
        if (!attempt.accepted) {
          dt = chooseStep(remaining, Math.min(dt / 2, attempt.capS));
          continue;
        }
        const next = attempt.state;
        state = {
          temperatureK: next.temperatureK,
          velocity: next.velocity,
          pressurePa: next.pressurePa,
          thermal: next.thermal,
          kineticEnergyJ: next.diagnostics.balance.finalKineticEnergyJ,
          lastStep: next.diagnostics,
        };
        ledger = addLedger(ledger, next.diagnostics);
        const global = balance(this.#initial, state, ledger);
        extra = this.#factories.addExtra(extra, next.diagnostics, global);
        elapsed = nextTime;
        break;
      }
    }
    const work = addWork(this.#work, budget.work);
    // No persistent mutation until the entire requested interval has passed.
    this.#state = state;
    this.#ledger = ledger;
    this.#extra = extra;
    this.#elapsedS = targetS;
    this.#work = work;
    this.#lastAdvance = budget.work;
  }

  reset(): void {
    this.#state = this.#initial;
    this.#ledger = emptyLedger();
    this.#extra = this.#initialExtra;
    this.#elapsedS = 0;
    this.#work = emptyWork();
    this.#lastAdvance = emptyWork();
  }

  snapshot(): FixedApertureConvectionSnapshot<D> {
    const state = this.#state;
    return Object.freeze({
      ...state.thermal,
      temperatureK: new Float64Array(state.temperatureK),
      velocity: copyVelocity(state.velocity),
      pressurePa: state.pressurePa === null ? null : new Float64Array(state.pressurePa),
      elapsedS: this.#elapsedS,
      durationS: this.#durationS,
      requestedMaxStepS: this.#requestedMaxStepS,
      referenceMassKg: finite(RHO * this.grid.cellVolumeM3 * this.grid.cellCount),
      configuration: this.#stepper.configuration,
      boundaries: this.#stepper.boundaries,
      kineticEnergyJ: state.kineticEnergyJ,
      balance: balance(this.#initial, state, this.#ledger),
      lastStep: state.lastStep,
      work: this.#work,
      lastAdvance: this.#lastAdvance,
    });
  }
}

export class FixedApertureConvectionSimulation extends MixedApertureConvectionSimulation<
  FixedApertureMacGrid,
  FixedApertureConvectionStepDiagnostics,
  null
> {
  constructor(
    buildingInput: unknown,
    scenarioInput: unknown,
    options: FixedApertureClockOptions,
    initialTemperatureK?: Float64Array,
    initialVelocity?: MacFaceField,
    limits: FixedApertureClockLimits = {},
    boundaries?: ThermalBoundarySet,
  ) {
    super(
      {
        grid: createFixedApertureMacGrid,
        stepper: createFixedApertureConvectionStepper,
        mac: createFixedApertureMacOperators,
        wall: createFixedApertureWallDiffusion,
        buoyancy: createFixedApertureBuoyancy,
        emptyExtra: () => null,
        addExtra: () => null,
      },
      buildingInput,
      scenarioInput,
      options,
      initialTemperatureK,
      initialVelocity,
      limits,
      boundaries,
    );
  }
}

/** Fixed multi-opening clock, with a cumulative ledger for each canonical opening ID. */
export class FixedMultiApertureConvectionSimulation extends MixedApertureConvectionSimulation<
  FixedMultiApertureMacGrid,
  FixedMultiApertureConvectionStepDiagnostics,
  OpeningLedger
> {
  constructor(
    buildingInput: unknown,
    scenarioInput: unknown,
    options: FixedApertureClockOptions,
    initialTemperatureK?: Float64Array,
    initialVelocity?: MacFaceField,
    limits: FixedApertureClockLimits = {},
    boundaries?: ThermalBoundarySet,
  ) {
    super(
      {
        grid: createFixedMultiApertureMacGrid,
        stepper: createFixedMultiApertureConvectionStepper,
        mac: createFixedMultiApertureMacOperators,
        wall: createFixedMultiApertureWallDiffusion,
        buoyancy: createFixedMultiApertureBuoyancy,
        emptyExtra: emptyOpeningLedger,
        addExtra: addOpeningLedger,
      },
      buildingInput,
      scenarioInput,
      options,
      initialTemperatureK,
      initialVelocity,
      limits,
      boundaries,
    );
  }

  override snapshot(): FixedMultiApertureConvectionSnapshot {
    return Object.freeze({
      ...super.snapshot(),
      balanceByOpening: openingBalances(this.extraLedger),
    });
  }
}
