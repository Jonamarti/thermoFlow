import { ADIABATIC_THERMAL_BOUNDARIES, type ThermalBoundarySet } from "../../domain/src/index.js";
import type { SealedMacGrid } from "../../mesh/src/index.js";
import {
  createSealedBuoyancy,
  createSealedLimitedThermalAdvection,
  createSealedMomentumAdvection,
  createSealedThermalAdvection,
  createSealedViscosity,
  createThermalBoundaryDiffusion,
  DRY_AIR_DENSITY_KG_M3,
  PRESSURE_ABSOLUTE_TOLERANCE_PER_S,
  projectSealedVelocity,
  projectSealedVelocitySeparable,
  projectSealedVelocityFastSeparable,
  validateFastPressureGrid,
  type AdvectionDiagnostics,
  type BuoyancyDiagnostics,
  type BoundaryDiffusionDiagnostics,
  type LimitedCorrectionDiagnostics,
  type MacFaceField,
  type MomentumAdvectionDiagnostics,
  type ProjectionDiagnostics,
  type SeparableProjectionOptions,
  type FastSeparableProjectionOptions,
  type SealedMomentumAdvection,
  type SurfaceValues,
  type ViscosityDiagnostics,
} from "../../physics/src/index.js";

export type ThermalAdvectionScheme = "donor-cell" | "fct-ssprk2";
export type ConvectionPressureMethod = "cg" | "separable-dct" | "separable-fft";

export interface SealedConvectionOptions {
  readonly thermalAdvectionScheme?: ThermalAdvectionScheme;
  readonly pressureMethod?: ConvectionPressureMethod;
  readonly conductivityWmK: number;
  readonly viscosityM2S: number;
  readonly referenceTemperatureK: number;
  readonly thermalExpansionPerK: number;
  readonly gravityMps2: number;
}

export interface ConvectionProjectionDiagnostics extends ProjectionDiagnostics {
  /** Present only for direct separable solves, including zero-work shortcuts. */
  readonly transformTerms?: number;
  /** Present only for fast separable solves, including zero-work shortcuts. */
  readonly fftWorkUnits?: number;
}

export interface ConvectionStepDiagnostics {
  readonly dtS: number;
  readonly momentum: MomentumAdvectionDiagnostics;
  readonly viscosity: ViscosityDiagnostics;
  readonly buoyancy: BuoyancyDiagnostics;
  readonly projection: ConvectionProjectionDiagnostics;
  readonly thermalAdvection: AdvectionDiagnostics;
  readonly thermalAdvectionScheme: ThermalAdvectionScheme;
  readonly limitedCorrectionStages?: readonly LimitedCorrectionDiagnostics[];
  readonly diffusionRelativeEnergyError: number;
  readonly surfaceEnergyJ: SurfaceValues;
  readonly netBoundaryEnergyJ: number;
  readonly maxFinalDualDivergencePerS: number;
  readonly maxFinalAbsComponentMps: number;
  readonly finalMaxDensityAnomaly: number;
}

export interface ConvectionState {
  readonly temperatureK: Float64Array;
  readonly velocity: MacFaceField;
  readonly pressurePa: Float64Array | null;
  readonly thermal: BoundaryDiffusionDiagnostics;
  readonly kineticEnergyJ: number;
  readonly maxAbsComponentMps: number;
  readonly maxDensityAnomaly: number;
  readonly lastStep: ConvectionStepDiagnostics | null;
}

type Attempt =
  | {
      readonly accepted: false;
      readonly capS: number;
      readonly projection: ConvectionProjectionDiagnostics;
    }
  | {
      readonly accepted: true;
      readonly state: ConvectionState;
      readonly projection: ConvectionProjectionDiagnostics;
    };

const RHO = DRY_AIR_DENSITY_KG_M3;
const AXES = ["x", "y", "z"] as const;

export function copyVelocity(field: MacFaceField): MacFaceField {
  return Object.freeze({
    x: new Float64Array(field.x),
    y: new Float64Array(field.y),
    z: new Float64Array(field.z),
  });
}

function maxComponent(field: MacFaceField): number {
  let maximum = 0;
  for (const axis of AXES) {
    for (const value of field[axis]) maximum = Math.max(maximum, Math.abs(value));
  }
  return maximum;
}

/** Compose pure operators. A rejected candidate never escapes as state. */
export function createConvectionStepper(
  grid: SealedMacGrid,
  options: SealedConvectionOptions,
  boundaries: ThermalBoundarySet = ADIABATIC_THERMAL_BOUNDARIES,
) {
  const scheme =
    options.thermalAdvectionScheme === undefined ? "donor-cell" : options.thermalAdvectionScheme;
  if (scheme !== "donor-cell" && scheme !== "fct-ssprk2") {
    throw new RangeError("Unsupported thermal advection scheme.");
  }
  const pressureMethod = options.pressureMethod === undefined ? "cg" : options.pressureMethod;
  if (
    pressureMethod !== "cg" &&
    pressureMethod !== "separable-dct" &&
    pressureMethod !== "separable-fft"
  ) {
    throw new RangeError("Unsupported convection pressure method.");
  }
  if (pressureMethod === "separable-fft") validateFastPressureGrid(grid);
  const diffusion = createThermalBoundaryDiffusion(grid, options.conductivityWmK, boundaries);
  const viscosity = createSealedViscosity(grid, options.viscosityM2S, RHO);
  const buoyancy = createSealedBuoyancy(grid, {
    referenceTemperatureK: options.referenceTemperatureK,
    thermalExpansionPerK: options.thermalExpansionPerK,
    gravityMps2: options.gravityMps2,
    densityKgM3: RHO,
  });
  const configuration: SealedConvectionOptions = Object.freeze({
    thermalAdvectionScheme: scheme,
    ...(pressureMethod === "cg" ? {} : { pressureMethod }),
    conductivityWmK: diffusion.conductivityWmK,
    viscosityM2S: viscosity.viscosityM2S,
    referenceTemperatureK: buoyancy.options.referenceTemperatureK,
    thermalExpansionPerK: buoyancy.options.thermalExpansionPerK,
    gravityMps2: buoyancy.options.gravityMps2,
  });

  function prepare(field: MacFaceField): SealedMomentumAdvection {
    return createSealedMomentumAdvection(grid, field, RHO);
  }

  return Object.freeze({
    configuration,
    boundaries: diffusion.boundaries,
    diagnoseThermal: diffusion.diagnose,
    staticCapS: Math.min(diffusion.maxStableStepS, viscosity.maxStableStepS),
    prepare,
    initialize(temperatureK: Float64Array, velocity: MacFaceField): ConvectionState {
      const thermal = diffusion.diagnose(temperatureK);
      const source = buoyancy.acceleration(temperatureK);
      prepare(velocity);
      createSealedThermalAdvection(grid, velocity);
      const rest = viscosity.step(velocity, 0).diagnostics;
      return {
        temperatureK: new Float64Array(temperatureK),
        velocity: copyVelocity(velocity),
        pressurePa: null,
        thermal,
        kineticEnergyJ: rest.initialKineticEnergyJ,
        maxAbsComponentMps: rest.maxInitialAbsComponentMps,
        maxDensityAnomaly: source.maxAbsDensityAnomaly,
        lastStep: null,
      };
    },
    attempt(
      state: ConvectionState,
      momentum: SealedMomentumAdvection,
      dtS: number,
      limits: SeparableProjectionOptions & FastSeparableProjectionOptions,
    ): Attempt {
      const m = momentum.step(state.velocity, dtS);
      const v = viscosity.step(m.velocity, dtS);
      const b = buoyancy.step(v.velocity, state.temperatureK, dtS);
      const projectionOptions = {
        ...limits,
        absoluteToleranceCapPerS: PRESSURE_ABSOLUTE_TOLERANCE_PER_S / 2,
      };
      const direct =
        pressureMethod === "separable-dct"
          ? projectSealedVelocitySeparable(grid, b.velocity, dtS, RHO, projectionOptions)
          : null;
      const fast =
        pressureMethod === "separable-fft"
          ? projectSealedVelocityFastSeparable(grid, b.velocity, dtS, RHO, projectionOptions)
          : null;
      const p =
        fast ?? direct ?? projectSealedVelocity(grid, b.velocity, dtS, RHO, projectionOptions);
      const projection: ConvectionProjectionDiagnostics =
        fast !== null
          ? Object.freeze({ ...p.diagnostics, fftWorkUnits: fast.fftWorkUnits })
          : direct === null
            ? p.diagnostics
            : Object.freeze({ ...p.diagnostics, transformTerms: direct.transformTerms });
      // Validate both actual consumers, not merely the pressure solver's convergence.
      const thermal = createSealedThermalAdvection(grid, p.velocity);
      const nextMomentum = prepare(p.velocity);
      const capS = Math.min(thermal.maxAllowedStepS, nextMomentum.maxAllowedStepS);
      if (dtS > capS) return { accepted: false, capS, projection };
      const limited =
        scheme === "fct-ssprk2"
          ? createSealedLimitedThermalAdvection(grid, p.velocity).step(state.temperatureK, dtS)
          : null;
      const a =
        limited === null
          ? thermal.step(state.temperatureK, dtS)
          : {
              temperatureK: limited.temperatureK,
              diagnostics: Object.freeze({
                dtS: limited.diagnostics.dtS,
                maxCourant: limited.diagnostics.maxCourant,
                maxDivergencePerS: thermal.maxDivergencePerS,
                maxVolumeImbalanceFraction: dtS * thermal.maxDivergencePerS,
                initialEnergyJ: limited.diagnostics.initialEnergyJ,
                internalEnergyJ: limited.diagnostics.internalEnergyJ,
                energyErrorJ:
                  limited.diagnostics.internalEnergyJ - limited.diagnostics.initialEnergyJ,
                relativeEnergyError: limited.diagnostics.relativeEnergyError,
                minTemperatureK: limited.diagnostics.minTemperatureK,
                maxTemperatureK: limited.diagnostics.maxTemperatureK,
                boundaryThermalPowerW: 0 as const,
              }),
            };
      const t = diffusion.step(a.temperatureK, dtS);
      const source = buoyancy.acceleration(t.temperatureK);
      const maximum = maxComponent(p.velocity);
      return {
        accepted: true,
        projection,
        state: {
          temperatureK: t.temperatureK,
          velocity: p.velocity,
          pressurePa: p.pressurePa,
          thermal: t.diagnostics,
          kineticEnergyJ: p.diagnostics.finalKineticEnergyJ,
          maxAbsComponentMps: maximum,
          maxDensityAnomaly: source.maxAbsDensityAnomaly,
          lastStep: Object.freeze({
            dtS,
            momentum: m.diagnostics,
            viscosity: v.diagnostics,
            buoyancy: b.diagnostics,
            projection,
            thermalAdvection: a.diagnostics,
            thermalAdvectionScheme: scheme,
            ...(limited === null ? {} : { limitedCorrectionStages: limited.diagnostics.stages }),
            diffusionRelativeEnergyError: t.relativeEnergyError,
            surfaceEnergyJ: t.surfaceEnergyJ,
            netBoundaryEnergyJ: t.netBoundaryEnergyJ,
            maxFinalDualDivergencePerS: nextMomentum.maxDualDivergencePerS,
            maxFinalAbsComponentMps: maximum,
            finalMaxDensityAnomaly: source.maxAbsDensityAnomaly,
          }),
        },
      };
    },
  });
}
