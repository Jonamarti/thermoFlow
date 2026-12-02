import {
  type BuildingDocument,
  type OpeningPlan,
  type Scenario,
  inspectBuilding,
  inspectScenario,
  scenarioBuildingKey,
} from "../../domain/src/index.js";

export interface BuildingScenario {
  readonly building: BuildingDocument;
  readonly scenario: Scenario;
}

export interface LegacyScenarioSettings {
  readonly initialK: number;
  readonly exteriorK: number;
  readonly mesh: Scenario["mesh"];
  readonly time: Scenario["time"];
}

function record(value: unknown, keys: readonly string[], label: string): Record<string, unknown> {
  if (value === null || typeof value !== "object" || Array.isArray(value)) {
    throw new TypeError(label + " must be an object.");
  }
  const object = value as Record<string, unknown>;
  if (
    Object.keys(object).some((key) => !keys.includes(key)) ||
    keys.some((key) => !Object.hasOwn(object, key))
  ) {
    throw new TypeError(label + " has missing or unknown fields.");
  }
  return object;
}

function finite(value: unknown): number {
  if (typeof value !== "number" || !Number.isFinite(value)) {
    throw new RangeError("Legacy dimension must be finite.");
  }
  return value;
}

/** Explicit one-way adapter for the legacy adiabatic, single-room contract. */
export function adaptLegacySealedRoom(
  input: unknown,
  settings: LegacyScenarioSettings,
): BuildingScenario {
  const legacy = record(
    input,
    ["schemaVersion", "id", "dimensions", "envelope", "openings"],
    "Legacy",
  );
  if (legacy.schemaVersion !== 1 || legacy.envelope !== "adiabatic-impermeable") {
    throw new RangeError("Unsupported legacy room version or envelope.");
  }
  const dimensions = record(
    legacy.dimensions,
    ["widthM", "depthM", "heightM"],
    "Legacy dimensions",
  );
  const base = inspectBuilding({
    schemaVersion: 1,
    id: legacy.id,
    heightM: dimensions.heightM,
    rooms: [
      {
        id: "room-01",
        xM: 0,
        yM: 0,
        widthM: dimensions.widthM,
        depthM: dimensions.depthM,
      },
    ],
    openings: [],
  });
  if (!Array.isArray(legacy.openings) || legacy.openings.length > 2) {
    throw new RangeError("Legacy renderer supports at most one opening per north/west wall.");
  }
  const seen = new Set<string>();
  const openings = legacy.openings.map((raw): OpeningPlan => {
    const o = record(
      raw,
      ["id", "kind", "wall", "widthM", "heightM", "sillM", "offsetM", "state"],
      "Legacy opening",
    );
    if (
      typeof o.id !== "string" ||
      (o.kind !== "door" && o.kind !== "window") ||
      (o.wall !== "north" && o.wall !== "west") ||
      o.state !== "closed"
    ) {
      throw new RangeError("Unsupported legacy opening.");
    }
    if (seen.has(o.wall)) throw new RangeError("Legacy renderer supports one opening per wall.");
    seen.add(o.wall);
    const north = o.wall === "north";
    const wall = base.walls.find((w) =>
      north
        ? w.axis === "y" && w.positiveRoomId === null
        : w.axis === "x" && w.negativeRoomId === null,
    );
    if (!wall) throw new Error("Missing legacy wall.");
    const widthM = finite(o.widthM);
    const lengthM = wall.endM - wall.startM;
    // The old renderer uses a signed centre-relative offset; its local +x is east/north.
    const offsetM = lengthM / 2 + finite(o.offsetM) - widthM / 2;
    return {
      id: o.id,
      wallId: wall.id,
      kind: o.kind,
      offsetM,
      widthM,
      sillM: finite(o.sillM),
      heightM: finite(o.heightM),
      operation: o.kind === "door" ? "hinged" : "casement",
      hinge: "start",
      swing: north ? "negative" : "positive",
      shutter: false,
    };
  });
  const building = inspectBuilding({ ...base.document, openings }).document;
  const scenario = inspectScenario(
    {
      schemaVersion: 1,
      buildingId: building.id,
      buildingKey: scenarioBuildingKey(building),
      roomTemperatures: [{ roomId: "room-01", temperatureK: settings.initialK }],
      exteriorTemperatureK: settings.exteriorK,
      openingStates: building.openings.map((o) => ({
        openingId: o.id,
        mode: "closed",
        angleRad: 0,
        shutter: null,
      })),
      mesh: settings.mesh,
      time: settings.time,
    },
    building,
  );
  return Object.freeze({ building, scenario });
}
