/** Thermal conditions on the six complete surfaces of an impermeable box. */
export const THERMAL_SURFACES = Object.freeze([
  "xMin",
  "xMax",
  "yMin",
  "yMax",
  "floor",
  "ceiling",
] as const);

export type ThermalSurface = (typeof THERMAL_SURFACES)[number];

export type ThermalBoundary =
  | { readonly kind: "adiabatic" }
  | { readonly kind: "temperature"; readonly temperatureK: number }
  | { readonly kind: "flux"; readonly fluxWm2: number }
  | {
      readonly kind: "exchange";
      readonly exteriorTemperatureK: number;
      readonly coefficientWm2K: number;
    };

export interface ThermalBoundarySet {
  readonly schemaVersion: 1;
  readonly surfaces: Readonly<Record<ThermalSurface, ThermalBoundary>>;
}

function record(value: unknown): Record<string, unknown> {
  if (value === null || typeof value !== "object" || Array.isArray(value)) {
    throw new TypeError("Thermal boundary must be an object.");
  }
  return value as Record<string, unknown>;
}

function exactKeys(value: Record<string, unknown>, keys: readonly string[]): void {
  if (
    Object.keys(value).some((key) => !keys.includes(key)) ||
    keys.some((key) => !Object.hasOwn(value, key))
  ) {
    throw new TypeError("Thermal boundary has missing or unknown fields.");
  }
}

function finite(value: unknown): number {
  if (typeof value !== "number" || !Number.isFinite(value)) {
    throw new RangeError("Thermal boundary coefficient must be finite.");
  }
  return value === 0 ? 0 : value;
}

function temperature(value: unknown): number {
  const result = finite(value);
  if (result <= 0) throw new RangeError("Thermal boundary temperature must be positive in K.");
  return result;
}

function boundary(raw: unknown): ThermalBoundary {
  const value = record(raw);
  if (value.kind === "adiabatic") {
    exactKeys(value, ["kind"]);
    return Object.freeze({ kind: "adiabatic" });
  }
  if (value.kind === "temperature") {
    exactKeys(value, ["kind", "temperatureK"]);
    return Object.freeze({ kind: "temperature", temperatureK: temperature(value.temperatureK) });
  }
  if (value.kind === "flux") {
    exactKeys(value, ["kind", "fluxWm2"]);
    return Object.freeze({ kind: "flux", fluxWm2: finite(value.fluxWm2) });
  }
  if (value.kind === "exchange") {
    exactKeys(value, ["kind", "exteriorTemperatureK", "coefficientWm2K"]);
    const coefficientWm2K = finite(value.coefficientWm2K);
    if (coefficientWm2K < 0) throw new RangeError("Negative thermal exchange coefficient.");
    return Object.freeze({
      kind: "exchange",
      exteriorTemperatureK: temperature(value.exteriorTemperatureK),
      coefficientWm2K,
    });
  }
  throw new RangeError("Unsupported thermal boundary kind.");
}

/** Strict, canonical and caller-independent v1 boundary configuration. */
export function inspectThermalBoundaries(raw: unknown): ThermalBoundarySet {
  const value = record(raw);
  exactKeys(value, ["schemaVersion", "surfaces"]);
  if (value.schemaVersion !== 1) throw new RangeError("Unsupported thermal boundary version.");
  const surfaces = record(value.surfaces);
  exactKeys(surfaces, THERMAL_SURFACES);
  return Object.freeze({
    schemaVersion: 1,
    surfaces: Object.freeze({
      xMin: boundary(surfaces.xMin),
      xMax: boundary(surfaces.xMax),
      yMin: boundary(surfaces.yMin),
      yMax: boundary(surfaces.yMax),
      floor: boundary(surfaces.floor),
      ceiling: boundary(surfaces.ceiling),
    }),
  });
}

export const ADIABATIC_THERMAL_BOUNDARIES = inspectThermalBoundaries({
  schemaVersion: 1,
  surfaces: {
    xMin: { kind: "adiabatic" },
    xMax: { kind: "adiabatic" },
    yMin: { kind: "adiabatic" },
    yMax: { kind: "adiabatic" },
    floor: { kind: "adiabatic" },
    ceiling: { kind: "adiabatic" },
  },
});
