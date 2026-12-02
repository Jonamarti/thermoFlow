/** Thermal conditions on the six complete surfaces of an impermeable box. */
export const THERMAL_SURFACES = ["xMin", "xMax", "yMin", "yMax", "zMin", "zMax"] as const;
export type ThermalSurface = (typeof THERMAL_SURFACES)[number];

export type ThermalBoundary =
  | { readonly kind: "adiabatic" }
  | { readonly kind: "temperature"; readonly temperatureK: number }
  | { readonly kind: "flux"; readonly inwardFluxWm2: number }
  | {
      readonly kind: "reservoir";
      readonly exteriorTemperatureK: number;
      readonly heatTransferWm2K: number;
    };

export interface ThermalBoundaryDocument {
  readonly schemaVersion: 1;
  readonly surfaces: Readonly<Record<ThermalSurface, ThermalBoundary>>;
}

function record(input: unknown, keys: readonly string[]): Record<string, unknown> {
  if (input === null || typeof input !== "object" || Array.isArray(input)) {
    throw new TypeError("Thermal boundary must be an object.");
  }
  const value = input as Record<string, unknown>;
  if (
    Reflect.ownKeys(value).some((key) => typeof key !== "string" || !keys.includes(key)) ||
    keys.some((key) => !Object.hasOwn(value, key))
  ) {
    throw new TypeError("Thermal boundary has missing or unknown fields.");
  }
  return value;
}

function finite(input: unknown): number {
  if (typeof input !== "number" || !Number.isFinite(input)) {
    throw new RangeError("Thermal boundary value must be finite.");
  }
  return input === 0 ? 0 : input;
}

function positiveTemperature(input: unknown): number {
  const temperature = finite(input);
  if (temperature <= 0) throw new RangeError("Boundary temperature must be positive in K.");
  return temperature;
}

function condition(input: unknown): ThermalBoundary {
  if (input === null || typeof input !== "object" || Array.isArray(input)) {
    throw new TypeError("Invalid thermal boundary condition.");
  }
  const kind = (input as Record<string, unknown>).kind;
  if (kind === "adiabatic") {
    record(input, ["kind"]);
    return Object.freeze({ kind });
  }
  if (kind === "temperature") {
    const value = record(input, ["kind", "temperatureK"]);
    return Object.freeze({ kind, temperatureK: positiveTemperature(value.temperatureK) });
  }
  if (kind === "flux") {
    const value = record(input, ["kind", "inwardFluxWm2"]);
    return Object.freeze({ kind, inwardFluxWm2: finite(value.inwardFluxWm2) });
  }
  if (kind === "reservoir") {
    const value = record(input, ["kind", "exteriorTemperatureK", "heatTransferWm2K"]);
    const heatTransferWm2K = finite(value.heatTransferWm2K);
    if (heatTransferWm2K < 0) throw new RangeError("Heat transfer must be nonnegative.");
    return Object.freeze({
      kind,
      exteriorTemperatureK: positiveTemperature(value.exteriorTemperatureK),
      heatTransferWm2K,
    });
  }
  throw new RangeError("Unsupported thermal boundary condition.");
}

/** Exact canonical, immutable v1 document; no implicit missing surfaces. */
export function inspectThermalBoundaries(input: unknown): ThermalBoundaryDocument {
  const document = record(input, ["schemaVersion", "surfaces"]);
  if (document.schemaVersion !== 1) throw new RangeError("Unsupported thermal boundary schema.");
  const value = record(document.surfaces, THERMAL_SURFACES);
  const surfaces = {
    xMin: condition(value.xMin),
    xMax: condition(value.xMax),
    yMin: condition(value.yMin),
    yMax: condition(value.yMax),
    zMin: condition(value.zMin),
    zMax: condition(value.zMax),
  };
  return Object.freeze({ schemaVersion: 1, surfaces: Object.freeze(surfaces) });
}

export const ADIABATIC_THERMAL_BOUNDARIES = inspectThermalBoundaries({
  schemaVersion: 1,
  surfaces: {
    xMin: { kind: "adiabatic" },
    xMax: { kind: "adiabatic" },
    yMin: { kind: "adiabatic" },
    yMax: { kind: "adiabatic" },
    zMin: { kind: "adiabatic" },
    zMax: { kind: "adiabatic" },
  },
});
