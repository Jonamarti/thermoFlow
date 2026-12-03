import type { ThermalBoundarySet } from "../../domain/src/index.js";
import type { SealedMacGrid } from "../../mesh/src/index.js";
import { createSealedMacOperators, type MacFaceField } from "./sealed-mac-operators.js";
import { createSealedThermalAdvection } from "./sealed-thermal-advection.js";
import { createThermalBoundaryDiffusion } from "./thermal-boundary-diffusion.js";

const AXES = ["x", "y", "z"] as const;

export interface ThermalTransportDiagnostics {
  /** All fields are instantaneous, with normal components in the positive axis direction. */
  readonly gradientKPerM: MacFaceField;
  readonly conductiveFluxWm2: MacFaceField;
  readonly advectiveFluxWm2: MacFaceField;
  /** False at zero conductivity; wall gradient slots are then invalid zero placeholders. */
  readonly wallGradientAvailable: boolean;
}

/** Pure, caller-owned diagnostics; never participate in a physical advance. */
export function diagnoseThermalTransport(
  grid: SealedMacGrid,
  conductivityWmK: number,
  boundaries: ThermalBoundarySet,
  temperatureK: Float64Array,
  velocity: MacFaceField,
): ThermalTransportDiagnostics {
  const diffusion = createThermalBoundaryDiffusion(grid, conductivityWmK, boundaries);
  const conductiveFluxWm2 = diffusion.heatFluxWm2(temperatureK);
  const gradientKPerM = createSealedMacOperators(grid).gradient(temperatureK);
  const wallGradientAvailable = diffusion.conductivityWmK > 0;
  if (wallGradientAvailable) {
    for (const axis of AXES) {
      for (let i = 0; i < gradientKPerM[axis].length; i++) {
        if (grid.faceInfo(axis, i).boundary !== "sealed") continue;
        const gradient = -conductiveFluxWm2[axis][i]! / diffusion.conductivityWmK;
        if (!Number.isFinite(gradient)) throw new RangeError("Nonfinite wall gradient.");
        gradientKPerM[axis][i] = gradient === 0 ? 0 : gradient;
      }
    }
  }
  const advectiveFluxWm2 = createSealedThermalAdvection(grid, velocity).energyFluxWm2(temperatureK);
  return Object.freeze({
    gradientKPerM,
    conductiveFluxWm2,
    advectiveFluxWm2,
    wallGradientAvailable,
  });
}
