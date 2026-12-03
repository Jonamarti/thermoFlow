import {
  inspectThermalBoundaries,
  THERMAL_SURFACES,
  toCelsius,
  toKelvin,
  type ThermalBoundary,
  type ThermalBoundarySet,
  type ThermalSurface,
} from "../../../packages/domain/src/index.js";
import type { ConvectionSnapshot } from "../../../packages/simulation/src/index.js";

const LABELS: Record<ThermalSurface, string> = {
  xMin: "Pared X mín.",
  xMax: "Pared X máx.",
  yMin: "Pared Y mín.",
  yMax: "Pared Y máx.",
  floor: "Suelo",
  ceiling: "Techo",
};
const format = new Intl.NumberFormat("es-ES", { maximumFractionDigits: 3 });

function element<T extends HTMLElement>(id: string, type: { new (): T }): T {
  const found = document.getElementById(id);
  if (!(found instanceof type)) throw new Error("Missing element: " + id);
  return found;
}

function read(input: HTMLInputElement): number {
  const value = input.valueAsNumber;
  if (!Number.isFinite(value)) throw new RangeError("Introduce un valor numérico finito.");
  return value;
}

function describe(condition: ThermalBoundary): string {
  switch (condition.kind) {
    case "adiabatic":
      return "Adiabática";
    case "temperature":
      return format.format(toCelsius(condition.temperatureK)) + " °C";
    case "flux":
      return format.format(condition.fluxWm2) + " W/m²";
    case "exchange":
      return (
        format.format(toCelsius(condition.exteriorTemperatureK)) +
        " °C · h " +
        format.format(condition.coefficientWm2K) +
        " W/m²·K"
      );
  }
}

function valueText(node: HTMLElement, value: number, unit: string): void {
  node.dataset.value = String(value);
  node.textContent = format.format(value) + " " + unit;
}

/** Purely presentation and commands: no thermal calculations in the DOM. */
export function bindBoundaryPanel(
  snapshot: () => ConvectionSnapshot,
  apply: (next: ThermalBoundarySet) => void,
) {
  const form = element("flow-boundary-form", HTMLFormElement);
  const surface = element("flow-boundary-surface", HTMLSelectElement);
  const kind = element("flow-boundary-kind", HTMLSelectElement);
  const value = element("flow-boundary-value", HTMLInputElement);
  const coefficient = element("flow-boundary-coefficient", HTMLInputElement);
  const valueRow = element("flow-boundary-value-row", HTMLElement);
  const coefficientRow = element("flow-boundary-coefficient-row", HTMLElement);
  const valueLabel = element("flow-boundary-value-label", HTMLElement);
  const error = element("flow-boundary-error", HTMLElement);
  const readouts = element("flow-boundary-readouts", HTMLElement);
  const netPower = element("flow-boundary-net-power", HTMLElement);
  const netEnergy = element("flow-boundary-net-energy", HTMLElement);

  const rows = THERMAL_SURFACES.map((id) => {
    const row = document.createElement("div");
    row.className = "boundary-readout";
    row.dataset.surface = id;
    const label = document.createElement("strong");
    label.textContent = LABELS[id];
    const condition = document.createElement("span");
    condition.className = "boundary-condition";
    const power = document.createElement("span");
    power.className = "boundary-power";
    const energy = document.createElement("span");
    energy.className = "boundary-energy";
    row.append(label, condition, power, energy);
    readouts.append(row);
    return { id, condition, power, energy };
  });

  function selectedSurface(): ThermalSurface {
    const id = THERMAL_SURFACES.find((candidate) => candidate === surface.value);
    if (!id) throw new RangeError("Superficie inválida.");
    return id;
  }

  function configureInputs(): void {
    valueRow.hidden = kind.value === "adiabatic";
    coefficientRow.hidden = kind.value !== "exchange";
    valueLabel.textContent =
      kind.value === "flux"
        ? "Flujo hacia el aire (W/m²)"
        : kind.value === "exchange"
          ? "Reservorio (°C)"
          : "Temperatura superficial (°C)";
  }

  function syncEditor(): void {
    const condition = snapshot().boundaries.surfaces[selectedSurface()];
    kind.value = condition.kind;
    value.value = String(
      condition.kind === "flux"
        ? condition.fluxWm2
        : condition.kind === "temperature"
          ? toCelsius(condition.temperatureK)
          : condition.kind === "exchange"
            ? toCelsius(condition.exteriorTemperatureK)
            : 20,
    );
    coefficient.value = String(condition.kind === "exchange" ? condition.coefficientWm2K : 3);
    configureInputs();
    error.hidden = true;
  }

  function readCondition(): ThermalBoundary {
    switch (kind.value) {
      case "adiabatic":
        return { kind: "adiabatic" };
      case "temperature":
        return { kind: "temperature", temperatureK: toKelvin(read(value)) };
      case "flux":
        return { kind: "flux", fluxWm2: read(value) };
      case "exchange":
        return {
          kind: "exchange",
          exteriorTemperatureK: toKelvin(read(value)),
          coefficientWm2K: read(coefficient),
        };
      default:
        throw new RangeError("Condición inválida.");
    }
  }

  surface.addEventListener("change", syncEditor);
  kind.addEventListener("change", () => {
    value.value = kind.value === "flux" ? "50" : kind.value === "exchange" ? "5" : "20";
    coefficient.value = "3";
    configureInputs();
    error.hidden = true;
  });
  form.addEventListener("submit", (event) => {
    event.preventDefault();
    try {
      const current = snapshot().boundaries;
      const next = inspectThermalBoundaries({
        schemaVersion: 1,
        surfaces: { ...current.surfaces, [selectedSurface()]: readCondition() },
      });
      apply(next);
      syncEditor();
    } catch (reason) {
      error.textContent = "Condición rechazada · " + String(reason);
      error.hidden = false;
    }
  });

  function render(state: ConvectionSnapshot): void {
    for (const row of rows) {
      row.condition.textContent = describe(state.boundaries.surfaces[row.id]);
      valueText(row.power, state.surfacePowerW[row.id], "W");
      valueText(row.energy, state.surfaceEnergyJ[row.id], "J");
    }
    valueText(netPower, state.boundaryThermalPowerW, "W");
    valueText(netEnergy, state.netBoundaryEnergyJ, "J");
  }

  syncEditor();
  return { render, syncEditor };
}
