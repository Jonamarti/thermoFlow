import { ADIABATIC_THERMAL_BOUNDARIES, type ThermalBoundarySet } from "../../domain/src/index.js";
import type { FixedApertureMacGrid, FixedMultiApertureMacGrid } from "../../mesh/src/index.js";
import {
  createFixedApertureBuoyancy,
  createFixedMultiApertureBuoyancy,
  createFixedApertureMacOperators,
  createFixedMultiApertureMacOperators,
  createFixedApertureMomentumAdvection,
  createFixedMultiApertureMomentumAdvection,
  createFixedApertureThermalAdvection,
  createFixedMultiApertureThermalAdvection,
  createFixedApertureViscosity,
  createFixedMultiApertureViscosity,
  createFixedApertureWallDiffusion,
  createFixedMultiApertureWallDiffusion,
  DRY_AIR_CV_J_KG_K,
  DRY_AIR_DENSITY_KG_M3,
  PRESSURE_ABSOLUTE_TOLERANCE_PER_S,
  projectFixedApertureVelocity,
  projectFixedMultiApertureVelocity,
  type BoundaryDiffusionDiagnostics,
  type BuoyancyDiagnostics,
  type FixedApertureBuoyancy,
  type FixedApertureMacOperators,
  type FixedApertureMomentumAdvection,
  type FixedApertureThermalAdvection,
  type FixedApertureViscosity,
  type FixedApertureWallDiffusion,
  type FixedMultiApertureAdvectionDiagnostics,
  type FixedMultiApertureMomentumDiagnostics,
  type FixedMultiApertureProjectionDiagnostics,
  type FixedApertureAdvectionDiagnostics,
  type FixedApertureMomentumDiagnostics,
  type FixedApertureProjectionDiagnostics,
  type FixedApertureViscosityDiagnostics,
  type MacFaceField,
  type ProjectionOptions,
  type SurfaceValues,
} from "../../physics/src/index.js";

const RHO = DRY_AIR_DENSITY_KG_M3;
const CV = DRY_AIR_CV_J_KG_K;
const AXES = ["x", "y", "z"] as const;
const MECHANICAL_TOLERANCE = 1e-10;
const THERMAL_TOLERANCE = 1e-12;

export interface FixedApertureConvectionOptions {
  readonly exteriorTemperatureK: number;
  readonly conductivityWmK: number;
  readonly viscosityM2S: number;
  readonly thermalExpansionPerK: number;
  readonly gravityMps2: number;
}

export type FixedApertureStepLimits = Pick<ProjectionOptions, "maxIterations" | "maxFaceVisits">;

export interface FixedApertureStepBalance {
  readonly initialKineticEnergyJ: number;
  readonly finalKineticEnergyJ: number;
  readonly momentumEnergyChangeJ: number;
  readonly viscosityEnergyChangeJ: number;
  readonly buoyancyWorkJ: number;
  readonly projectionEnergyChangeJ: number;
  readonly mechanicalErrorJ: number;
  readonly initialInternalEnergyJ: number;
  readonly finalInternalEnergyJ: number;
  readonly apertureThermalEnergyJ: number;
  readonly wallThermalEnergyJ: number;
  readonly thermalErrorJ: number;
  readonly thermalRelativeError: number;
  readonly grossInflowM3: number;
  readonly grossOutflowM3: number;
  readonly netOutwardM3: number;
  readonly netOutwardKg: number;
  readonly volumeBalanceErrorM3: number;
}

type OpenGrid = FixedApertureMacGrid | FixedMultiApertureMacGrid;

export interface FixedApertureConvectionStepDiagnostics<
  M extends FixedApertureMomentumDiagnostics = FixedApertureMomentumDiagnostics,
  P extends FixedApertureProjectionDiagnostics = FixedApertureProjectionDiagnostics,
  A extends FixedApertureAdvectionDiagnostics = FixedApertureAdvectionDiagnostics,
> {
  readonly dtS: number;
  readonly initialCapS: number;
  readonly projectedCapS: number;
  readonly momentum: M;
  readonly viscosity: FixedApertureViscosityDiagnostics;
  readonly buoyancy: BuoyancyDiagnostics;
  readonly projection: P;
  readonly thermalAdvection: A;
  readonly wallSurfaceEnergyJ: SurfaceValues;
  readonly wallRelativeEnergyError: number;
  readonly finalMaxDensityAnomaly: number;
  readonly finalMaxDualDivergencePerS: number;
  readonly balance: FixedApertureStepBalance;
}

export interface FixedApertureConvectionState<
  D extends FixedApertureConvectionStepDiagnostics = FixedApertureConvectionStepDiagnostics,
> {
  readonly temperatureK: Float64Array;
  readonly velocity: MacFaceField;
  readonly pressurePa: Float64Array;
  readonly thermal: BoundaryDiffusionDiagnostics;
  readonly diagnostics: D;
}

export type FixedApertureConvectionAttempt<
  D extends FixedApertureConvectionStepDiagnostics = FixedApertureConvectionStepDiagnostics,
  P extends FixedApertureProjectionDiagnostics = FixedApertureProjectionDiagnostics,
> =
  | {
      readonly accepted: false;
      readonly capS: number;
      readonly projection: P;
    }
  | { readonly accepted: true; readonly state: FixedApertureConvectionState<D> };

export interface FixedApertureConvectionStepper<
  Grid extends OpenGrid = FixedApertureMacGrid,
  D extends FixedApertureConvectionStepDiagnostics = FixedApertureConvectionStepDiagnostics,
  P extends FixedApertureProjectionDiagnostics = FixedApertureProjectionDiagnostics,
> {
  readonly grid: Grid;
  readonly configuration: FixedApertureConvectionOptions;
  readonly boundaries: ThermalBoundarySet;
  readonly staticCapS: number;
  initialCapS(velocity: MacFaceField): number;
  attempt(
    temperatureK: Float64Array,
    velocity: MacFaceField,
    dtS: number,
    limits?: FixedApertureStepLimits,
  ): FixedApertureConvectionAttempt<D, P>;
}

export interface OpeningStepBalance {
  readonly openingId: string;
  readonly grossInflowM3: number;
  readonly grossOutflowM3: number;
  readonly netOutwardM3: number;
  readonly netOutwardKg: number;
  readonly apertureThermalEnergyJ: number;
}

export interface FixedMultiApertureConvectionStepDiagnostics
  extends FixedApertureConvectionStepDiagnostics<
    FixedMultiApertureMomentumDiagnostics,
    FixedMultiApertureProjectionDiagnostics,
    FixedMultiApertureAdvectionDiagnostics
  > {
  readonly balanceByOpening: readonly OpeningStepBalance[];
}

export type FixedMultiApertureConvectionState =
  FixedApertureConvectionState<FixedMultiApertureConvectionStepDiagnostics>;
export type FixedMultiApertureConvectionAttempt = FixedApertureConvectionAttempt<
  FixedMultiApertureConvectionStepDiagnostics,
  FixedMultiApertureProjectionDiagnostics
>;
export type FixedMultiApertureConvectionStepper = FixedApertureConvectionStepper<
  FixedMultiApertureMacGrid,
  FixedMultiApertureConvectionStepDiagnostics,
  FixedMultiApertureProjectionDiagnostics
>;

interface StepFactories<
  Grid extends OpenGrid,
  M extends FixedApertureMomentumDiagnostics,
  P extends FixedApertureProjectionDiagnostics,
  A extends FixedApertureAdvectionDiagnostics,
> {
  wall(
    grid: Grid,
    conductivity: number,
    boundaries: ThermalBoundarySet,
  ): Omit<FixedApertureWallDiffusion, "grid">;
  viscosity(
    grid: Grid,
    viscosity: number,
    density: number,
  ): Omit<FixedApertureViscosity, "grid">;
  buoyancy(
    grid: Grid,
    options: FixedApertureBuoyancy["options"],
  ): Omit<FixedApertureBuoyancy, "grid">;
  mac(grid: Grid): Pick<FixedApertureMacOperators, "divergence" | "boundaryVolumeFlow">;
  momentum(
    grid: Grid,
    velocity: MacFaceField,
    density: number,
  ): Pick<FixedApertureMomentumAdvection, "maxAllowedStepS" | "maxDualDivergencePerS"> & {
    step(field: MacFaceField, dt: number): { velocity: MacFaceField; diagnostics: M };
  };
  thermal(
    grid: Grid,
    velocity: MacFaceField,
    exterior: number,
  ): Pick<FixedApertureThermalAdvection, "maxAllowedStepS"> & {
    step(field: Float64Array, dt: number): { temperatureK: Float64Array; diagnostics: A };
  };
  project(
    grid: Grid,
    velocity: MacFaceField,
    dt: number,
    density: number,
    options: ProjectionOptions,
  ): { velocity: MacFaceField; pressurePa: Float64Array; diagnostics: P };
}

function finite(value: number): number {
  if (!Number.isFinite(value)) throw new RangeError("Nonfinite coupled aperture arithmetic.");
  return value === 0 ? 0 : value;
}

function compensated(values: Iterable<number>): number {
  let sum = 0;
  let correction = 0;
  for (const value of values) {
    const term = finite(value - correction);
    const updated = finite(sum + term);
    correction = finite(updated - sum - term);
    sum = updated;
  }
  return sum;
}

function kinetic(grid: OpenGrid, field: MacFaceField): number {
  function* terms() {
    for (const axis of AXES) {
      for (let i = 0; i < field[axis].length; i++) {
        const { boundary } = grid.faceInfo(axis, i);
        if (boundary === "solid") continue;
        const mass = RHO * grid.cellVolumeM3 * (boundary === "aperture" ? 0.5 : 1);
        yield finite(0.5 * mass * field[axis][i]! ** 2);
      }
    }
  }
  return compensated(terms());
}

function internal(grid: OpenGrid, temperatureK: Float64Array): number {
  const capacity = RHO * CV * grid.cellVolumeM3;
  function* terms() {
    for (const value of temperatureK) yield finite(capacity * value);
  }
  return compensated(terms());
}

/** Pure transactional candidate. Clock, cumulative budget and retries remain separate. */
function createMixedApertureConvectionStepper<
  Grid extends OpenGrid,
  M extends FixedApertureMomentumDiagnostics,
  P extends FixedApertureProjectionDiagnostics,
  A extends FixedApertureAdvectionDiagnostics,
>(
  grid: Grid,
  options: FixedApertureConvectionOptions,
  boundaries: ThermalBoundarySet,
  factories: StepFactories<Grid, M, P, A>,
): FixedApertureConvectionStepper<Grid, FixedApertureConvectionStepDiagnostics<M, P, A>, P> {
  const wall = factories.wall(grid, options.conductivityWmK, boundaries);
  const viscosity = factories.viscosity(grid, options.viscosityM2S, RHO);
  const buoyancy = factories.buoyancy(grid, {
    referenceTemperatureK: options.exteriorTemperatureK,
    densityKgM3: RHO,
    thermalExpansionPerK: options.thermalExpansionPerK,
    gravityMps2: options.gravityMps2,
  });
  const configuration = Object.freeze({
    exteriorTemperatureK: buoyancy.options.referenceTemperatureK,
    conductivityWmK: wall.conductivityWmK,
    viscosityM2S: viscosity.viscosityM2S,
    thermalExpansionPerK: buoyancy.options.thermalExpansionPerK,
    gravityMps2: buoyancy.options.gravityMps2,
  });
  const mac = factories.mac(grid);
  const staticCapS = Math.min(wall.maxStableStepS, viscosity.maxStableStepS);

  function prepare(velocity: MacFaceField) {
    const momentum = factories.momentum(grid, velocity, RHO);
    factories.thermal(grid, velocity, configuration.exteriorTemperatureK);
    return momentum;
  }

  return Object.freeze({
    grid,
    configuration,
    boundaries: wall.boundaries,
    staticCapS,
    initialCapS(velocity: MacFaceField): number {
      return Math.min(staticCapS, prepare(velocity).maxAllowedStepS);
    },
    attempt(
      temperatureK: Float64Array,
      velocity: MacFaceField,
      dtS: number,
      limits: FixedApertureStepLimits = {},
    ): FixedApertureConvectionAttempt<FixedApertureConvectionStepDiagnostics<M, P, A>, P> {
      if (!Number.isFinite(dtS) || dtS <= 0) throw new RangeError("Invalid coupled aperture step.");
      wall.diagnose(temperatureK);
      buoyancy.acceleration(temperatureK);
      const carrier = prepare(velocity);
      const initialCapS = Math.min(staticCapS, carrier.maxAllowedStepS);
      if (dtS > initialCapS) throw new RangeError("Step exceeds initial aperture stability cap.");
      const m = carrier.step(velocity, dtS);
      const v = viscosity.step(m.velocity, dtS);
      const b = buoyancy.step(v.velocity, temperatureK, dtS);
      const p = factories.project(grid, b.velocity, dtS, RHO, {
        ...limits,
        absoluteToleranceCapPerS: PRESSURE_ABSOLUTE_TOLERANCE_PER_S / 2,
      });
      const projectedThermal = factories.thermal(
        grid,
        p.velocity,
        configuration.exteriorTemperatureK,
      );
      const projectedMomentum = prepare(p.velocity);
      const projectedCapS = Math.min(
        projectedThermal.maxAllowedStepS,
        projectedMomentum.maxAllowedStepS,
      );
      if (dtS > projectedCapS) {
        return Object.freeze({ accepted: false, capS: projectedCapS, projection: p.diagnostics });
      }
      const a = projectedThermal.step(temperatureK, dtS);
      const t = wall.step(a.temperatureK, dtS);
      const finalSource = buoyancy.acceleration(t.temperatureK);

      // Whole-step independent endpoint energies; stage terms use work/flux identities.
      const k0 = kinetic(grid, velocity);
      const k1 = kinetic(grid, p.velocity);
      const dm = finite(
        dtS * m.diagnostics.semidiscreteKineticEnergyRateW + m.diagnostics.eulerCorrectionEnergyJ,
      );
      const dv = finite(
        -dtS * v.diagnostics.totalDissipationW + v.diagnostics.eulerCorrectionEnergyJ,
      );
      const db = b.diagnostics.forceWorkJ;
      const dp = finite(p.diagnostics.residualWorkJ - p.diagnostics.correctionKineticEnergyJ);
      const mechanicalErrorJ = finite(k1 - k0 - compensated([dm, dv, db, dp]));
      const mechanicalScale = Math.max(
        k0,
        k1,
        Math.abs(dm),
        Math.abs(dv),
        Math.abs(db),
        Math.abs(dp),
      );
      if (Math.abs(mechanicalErrorJ) > MECHANICAL_TOLERANCE * mechanicalScale) {
        throw new RangeError("Coupled aperture mechanical balance failed.");
      }
      const u0 = internal(grid, temperatureK);
      const u1 = internal(grid, t.temperatureK);
      const apertureHeat = a.diagnostics.boundaryThermalEnergyJ;
      const wallHeat = t.netBoundaryEnergyJ;
      const thermalErrorJ = finite(u1 - u0 - compensated([apertureHeat, wallHeat]));
      const thermalRelativeError = finite(
        thermalErrorJ / Math.max(u0, u1, Math.abs(apertureHeat), Math.abs(wallHeat)),
      );
      if (Math.abs(thermalRelativeError) > THERMAL_TOLERANCE) {
        throw new RangeError("Coupled aperture thermal balance failed.");
      }

      const flow = mac.boundaryVolumeFlow(p.velocity);
      const grossInflowM3 = finite(dtS * flow.inflowM3S);
      const grossOutflowM3 = finite(dtS * flow.outflowM3S);
      const netOutwardM3 = finite(dtS * flow.netOutwardM3S);
      const netOutwardKg = finite(RHO * netOutwardM3);
      const integratedDivergence = finite(
        dtS * grid.cellVolumeM3 * compensated(mac.divergence(p.velocity)),
      );
      const volumeBalanceErrorM3 = finite(netOutwardM3 - integratedDivergence);
      const volumeTolerance = finite(dtS * p.diagnostics.volumeRoundoffToleranceM3S);
      if (
        Math.abs(volumeBalanceErrorM3) > volumeTolerance ||
        Math.abs(netOutwardM3) > dtS * p.diagnostics.maxNetVolumeImbalanceM3S
      ) {
        throw new RangeError("Coupled aperture volume balance failed.");
      }
      const balance: FixedApertureStepBalance = Object.freeze({
        initialKineticEnergyJ: k0,
        finalKineticEnergyJ: k1,
        momentumEnergyChangeJ: dm,
        viscosityEnergyChangeJ: dv,
        buoyancyWorkJ: db,
        projectionEnergyChangeJ: dp,
        mechanicalErrorJ,
        initialInternalEnergyJ: u0,
        finalInternalEnergyJ: u1,
        apertureThermalEnergyJ: apertureHeat,
        wallThermalEnergyJ: wallHeat,
        thermalErrorJ,
        thermalRelativeError,
        grossInflowM3,
        grossOutflowM3,
        netOutwardM3,
        netOutwardKg,
        volumeBalanceErrorM3,
      });
      const diagnostics: FixedApertureConvectionStepDiagnostics<M, P, A> = Object.freeze({
        dtS,
        initialCapS,
        projectedCapS,
        momentum: m.diagnostics,
        viscosity: v.diagnostics,
        buoyancy: b.diagnostics,
        projection: p.diagnostics,
        thermalAdvection: a.diagnostics,
        wallSurfaceEnergyJ: t.surfaceEnergyJ,
        wallRelativeEnergyError: t.relativeEnergyError,
        finalMaxDensityAnomaly: finalSource.maxAbsDensityAnomaly,
        finalMaxDualDivergencePerS: projectedMomentum.maxDualDivergencePerS,
        balance,
      });
      return Object.freeze({
        accepted: true,
        state: Object.freeze({
          temperatureK: t.temperatureK,
          velocity: p.velocity,
          pressurePa: p.pressurePa,
          thermal: t.diagnostics,
          diagnostics,
        }),
      });
    },
  });
}

export function createFixedApertureConvectionStepper(
  grid: FixedApertureMacGrid,
  options: FixedApertureConvectionOptions,
  boundaries: ThermalBoundarySet = ADIABATIC_THERMAL_BOUNDARIES,
): FixedApertureConvectionStepper {
  return createMixedApertureConvectionStepper(grid, options, boundaries, {
    wall: createFixedApertureWallDiffusion,
    viscosity: createFixedApertureViscosity,
    buoyancy: createFixedApertureBuoyancy,
    mac: createFixedApertureMacOperators,
    momentum: createFixedApertureMomentumAdvection,
    thermal: createFixedApertureThermalAdvection,
    project: projectFixedApertureVelocity,
  });
}

/** Integrate distinct signed opening exchanges, not an individual zero-net constraint. */
function openingBalances(
  d: FixedApertureConvectionStepDiagnostics<
    FixedMultiApertureMomentumDiagnostics,
    FixedMultiApertureProjectionDiagnostics,
    FixedMultiApertureAdvectionDiagnostics
  >,
): readonly OpeningStepBalance[] {
  const { dtS, projection, thermalAdvection, balance } = d;
  const flows = projection.finalVolumeFlowByOpening;
  const energies = thermalAdvection.thermalEnergyByOpening;
  if (flows.length !== energies.length) throw new Error("Opening ledger size mismatch.");
  const reports = flows.map((flow, i) => {
    const heat = energies[i]!;
    if (flow.openingId !== heat.openingId) throw new Error("Opening ledger ID mismatch.");
    const netOutwardM3 = finite(dtS * flow.netOutwardM3S);
    return Object.freeze({
      openingId: flow.openingId,
      grossInflowM3: finite(dtS * flow.inflowM3S),
      grossOutflowM3: finite(dtS * flow.outflowM3S),
      netOutwardM3,
      netOutwardKg: finite(RHO * netOutwardM3),
      apertureThermalEnergyJ: heat.boundaryThermalEnergyJ,
    });
  });
  const volumeTolerance = finite(dtS * projection.volumeRoundoffToleranceM3S);
  for (const key of ["grossInflowM3", "grossOutflowM3", "netOutwardM3"] as const) {
    if (
      Math.abs(finite(compensated(reports.map((report) => report[key])) - balance[key])) >
      volumeTolerance
    ) {
      throw new RangeError("Coupled per-opening volume balance failed.");
    }
  }
  if (
    Math.abs(finite(compensated(reports.map((r) => r.netOutwardKg)) - balance.netOutwardKg)) >
    RHO * volumeTolerance
  ) {
    throw new RangeError("Coupled per-opening mass balance failed.");
  }
  const heatScale = finite(
    dtS *
      Math.max(
        thermalAdvection.grossInflowThermalPowerW,
        thermalAdvection.grossOutflowThermalPowerW,
      ),
  );
  if (
    Math.abs(
      finite(
        compensated(reports.map((r) => r.apertureThermalEnergyJ)) - balance.apertureThermalEnergyJ,
      ),
    ) >
    THERMAL_TOLERANCE * heatScale
  ) {
    throw new RangeError("Coupled per-opening thermal balance failed.");
  }
  return Object.freeze(reports);
}

export function createFixedMultiApertureConvectionStepper(
  grid: FixedMultiApertureMacGrid,
  options: FixedApertureConvectionOptions,
  boundaries: ThermalBoundarySet = ADIABATIC_THERMAL_BOUNDARIES,
): FixedMultiApertureConvectionStepper {
  const base = createMixedApertureConvectionStepper<
    FixedMultiApertureMacGrid,
    FixedMultiApertureMomentumDiagnostics,
    FixedMultiApertureProjectionDiagnostics,
    FixedMultiApertureAdvectionDiagnostics
  >(grid, options, boundaries, {
    wall: createFixedMultiApertureWallDiffusion,
    viscosity: createFixedMultiApertureViscosity,
    buoyancy: createFixedMultiApertureBuoyancy,
    mac: createFixedMultiApertureMacOperators,
    momentum: createFixedMultiApertureMomentumAdvection,
    thermal: createFixedMultiApertureThermalAdvection,
    project: projectFixedMultiApertureVelocity,
  });
  return Object.freeze({
    ...base,
    attempt(
      temperatureK: Float64Array,
      velocity: MacFaceField,
      dtS: number,
      limits?: FixedApertureStepLimits,
    ): FixedMultiApertureConvectionAttempt {
      const result = base.attempt(temperatureK, velocity, dtS, limits);
      if (!result.accepted) return result;
      const d = result.state.diagnostics;
      return Object.freeze({
        accepted: true,
        state: Object.freeze({
          ...result.state,
          diagnostics: Object.freeze({ ...d, balanceByOpening: openingBalances(d) }),
        }),
      });
    },
  });
}
