import type { MacFaceField } from "../../../packages/physics/src/index.js";
import type { ConvectionThermalDiagnostics } from "../../../packages/simulation/src/index.js";

export type ThermalMode = "gradient" | "conduction" | "advection";

export interface ThermalLayer {
  readonly field: MacFaceField;
  readonly label: string;
  readonly unit: string;
  readonly fixedHigh: number;
  readonly explanation: string;
}

export function isThermalMode(mode: string): mode is ThermalMode {
  return mode === "gradient" || mode === "conduction" || mode === "advection";
}

/** Choose a real solver field and its display metadata, not a physical reconstruction. */
export function thermalLayer(
  diagnostics: ConvectionThermalDiagnostics,
  mode: ThermalMode,
): ThermalLayer | null {
  switch (mode) {
    case "gradient":
      if (!diagnostics.wallGradientAvailable) return null;
      return {
        field: diagnostics.gradientKPerM,
        label: "Gradiente de temperatura",
        unit: "K/m",
        fixedHigh: 10,
        explanation: "Las flechas apuntan hacia temperaturas mayores.",
      };
    case "conduction":
      return {
        field: diagnostics.conductiveFluxWm2,
        label: "Flujo conductivo y de frontera",
        unit: "W/m²",
        fixedHigh: 100,
        explanation:
          "Las flechas muestran el transporte conductivo y el calor impuesto en paredes.",
      };
    case "advection":
      return {
        field: diagnostics.advectiveFluxWm2,
        label:
          diagnostics.advectiveFluxScheme === "donor-cell-reference"
            ? "Flujo advectivo · referencia Donor-cell"
            : "Flujo advectivo de energía interna",
        unit: "W/m²",
        fixedHigh: 150000,
        explanation:
          "Transporte de energía interna absoluta por el aire (ρ·cv·T). No es potencia de calefacción ni una medida de confort." +
          (diagnostics.advectiveFluxScheme === "donor-cell-reference"
            ? " Referencia instantánea Donor-cell sobre el estado FCT; no es el flujo integrado de sus etapas."
            : ""),
      };
  }
}
