import { kelvin } from "../../domain/src/index.js";
import { DRY_AIR_CV_J_KG_K, DRY_AIR_DENSITY_KG_M3 } from "./air-reference.js";

/** Analytical zero-dimensional energy balance, NOT spatial CFD.
 * Rigid sealed adiabatic room; dry air, no sources, no work or mass exchange.
 * U = m cv T; dU/dt = 0, so temperature remains invariant.
 */

export interface SealedState {
  readonly temperatureK: number;
  readonly internalEnergyJ: number;
  readonly thermalPowerW: 0;
  readonly massFlowKgS: 0;
}

export function sealedState(temperatureK: number, volumeM3: number): SealedState {
  kelvin(temperatureK);
  if (!Number.isFinite(volumeM3) || volumeM3 <= 0) throw new RangeError("Invalid volume.");
  const internalEnergyJ = DRY_AIR_DENSITY_KG_M3 * volumeM3 * DRY_AIR_CV_J_KG_K * temperatureK;
  if (!Number.isFinite(internalEnergyJ)) throw new RangeError("Energy overflow.");
  return Object.freeze({ temperatureK, internalEnergyJ, thermalPowerW: 0, massFlowKgS: 0 });
}

export function advanceSealed(state: SealedState, exteriorK: number, seconds: number): SealedState {
  kelvin(exteriorK);
  if (!Number.isFinite(seconds) || seconds < 0) throw new RangeError("Invalid time step.");
  // Exterior does not enter the balance because every boundary flux is exactly zero.
  return state;
}

export { DRY_AIR_CV_J_KG_K, DRY_AIR_DENSITY_KG_M3 } from "./air-reference.js";
export {
  createSealedThermalAdvection,
  type AdvectionDiagnostics,
  type AdvectionStep,
  type SealedThermalAdvection,
} from "./sealed-thermal-advection.js";

export {
  createSealedDiffusion,
  type DiffusionDiagnostics,
  type DiffusionStep,
  type SealedDiffusion,
} from "./sealed-diffusion.js";

export {
  createSealedMacOperators,
  type MacFaceField,
  type SealedMacOperators,
} from "./sealed-mac-operators.js";

export {
  projectSealedVelocity,
  projectSealedVelocitySeparable,
  projectSealedVelocityFastSeparable,
  type FastSeparableProjectionOptions,
  type FastSeparablePressureProjection,
  type SeparableProjectionOptions,
  type SeparablePressureProjection,
  MAX_PRESSURE_ITERATIONS,
  MAX_PRESSURE_FACE_VISITS,
  PRESSURE_ABSOLUTE_TOLERANCE_PER_S,
  PRESSURE_RELATIVE_TOLERANCE,
  type ProjectionOptions,
  type ProjectionDiagnostics,
  type PressureProjection,
} from "./sealed-pressure-projection.js";

export { MAX_PRESSURE_TRANSFORM_TERMS } from "./sealed-pressure-separable.js";
export { MAX_PRESSURE_FFT_WORK_UNITS, validateFastPressureGrid } from "./sealed-pressure-fast.js";

export {
  createSealedBuoyancy,
  MAX_BOUSSINESQ_DENSITY_ANOMALY,
  type BuoyancyOptions,
  type BuoyancySource,
  type BuoyancyDiagnostics,
  type BuoyancyStep,
  type SealedBuoyancy,
} from "./sealed-buoyancy.js";

export {
  createSealedViscosity,
  type SealedViscosity,
  type ViscosityDiagnostics,
  type ViscosityStep,
} from "./sealed-viscosity.js";

export {
  createSealedMomentumAdvection,
  type SealedMomentumAdvection,
  type MomentumAdvectionDiagnostics,
  type MomentumAdvectionStep,
  type MomentumMixingDiagnostics,
} from "./sealed-momentum-advection.js";

export {
  createThermalBoundaryDiffusion,
  type BoundaryDiffusionDiagnostics,
  type BoundaryDiffusionStep,
  type SurfaceValues,
  type ThermalBoundaryDiffusion,
} from "./thermal-boundary-diffusion.js";

export {
  diagnoseThermalTransport,
  type ThermalTransportDiagnostics,
} from "./thermal-transport-diagnostics.js";

export {
  createSealedLimitedThermalAdvection,
  type LimitedCorrectionDiagnostics,
  type LimitedThermalStep,
  type SealedLimitedThermalAdvection,
} from "./sealed-limited-thermal-advection.js";

export {
  createFixedApertureMacOperators,
  createFixedMultiApertureMacOperators,
  type ApertureVolumeFlow,
  type FixedApertureMacOperators,
  type FixedMultiApertureMacOperators,
  type OpeningVolumeFlow,
} from "./fixed-aperture-mac-operators.js";

export {
  projectFixedApertureVelocity,
  projectFixedMultiApertureVelocity,
  type FixedAperturePressureProjection,
  type FixedApertureProjectionDiagnostics,
  type FixedMultiAperturePressureProjection,
  type FixedMultiApertureProjectionDiagnostics,
} from "./fixed-aperture-pressure-projection.js";

export {
  createFixedApertureThermalAdvection,
  createFixedMultiApertureThermalAdvection,
  type ApertureThermalPowers,
  type FixedApertureAdvectionDiagnostics,
  type FixedApertureAdvectionStep,
  type FixedApertureThermalAdvection,
  type FixedMultiApertureAdvectionDiagnostics,
  type FixedMultiApertureAdvectionStep,
  type FixedMultiApertureThermalAdvection,
  type OpeningThermalEnergy,
  type OpeningThermalPowers,
} from "./fixed-aperture-thermal-advection.js";

export {
  createFixedApertureDualCarrier,
  createFixedMultiApertureDualCarrier,
  type ClippedDualCell,
  type ClippedDualInterface,
  type DualInterfaceKind,
  type FixedApertureDualCarrier,
  type FixedMultiApertureDualCarrier,
} from "./fixed-aperture-dual-carrier.js";

export {
  createFixedApertureMomentumAdvection,
  createFixedMultiApertureMomentumAdvection,
  type FixedApertureMomentumAdvection,
  type FixedApertureMomentumDiagnostics,
  type FixedApertureMomentumStep,
  type FixedMultiApertureMomentumAdvection,
  type FixedMultiApertureMomentumDiagnostics,
  type FixedMultiApertureMomentumStep,
  type OpeningMomentumExchange,
} from "./fixed-aperture-momentum-advection.js";

export {
  createFixedApertureViscosity,
  createFixedMultiApertureViscosity,
  type FixedApertureViscosity,
  type FixedApertureViscosityDiagnostics,
  type FixedApertureViscosityStep,
  type FixedMultiApertureViscosity,
} from "./fixed-aperture-viscosity.js";

export {
  createFixedApertureBuoyancy,
  createFixedMultiApertureBuoyancy,
  type FixedApertureBuoyancy,
  type FixedMultiApertureBuoyancy,
} from "./fixed-aperture-buoyancy.js";

export {
  createFixedApertureWallDiffusion,
  createFixedMultiApertureWallDiffusion,
  type FixedApertureWallDiffusion,
  type FixedMultiApertureWallDiffusion,
} from "./fixed-aperture-wall-diffusion.js";

export {
  accumulateInteriorDoorVolumeFlux,
  type InteriorDoorNormalVelocity,
} from "./interior-door-volume-flux.js";

export {
  createInteriorRoomPressureGraph,
  solveClosedInteriorRoomPressure,
} from "./interior-room-pressure-graph.js";

export {
  type InteriorRoomCellPressure,
  sampleInteriorDoorPressureGradient,
} from "./interior-door-pressure-gradient.js";

export {
  projectClosedInteriorFaceRatesReference,
  solveClosedInteriorCellPressure,
} from "./interior-cell-pressure-reference.js";

export {
  type InteriorRoomMacVelocity,
  projectClosedInteriorMacVelocitiesReference,
} from "./interior-mac-projection-reference.js";

export { advectClosedInteriorTemperatureReference } from "./interior-thermal-advection-reference.js";
