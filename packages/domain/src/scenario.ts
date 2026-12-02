import type { BuildingDocument, OpeningPlan } from "./building-types.js";
import { inspectBuilding } from "./building.js";

export type OpeningMode = "closed" | "hinged" | "casement" | "tilt";

export interface ShutterState {
  readonly loweredHeightM: number;
  readonly bottomGapM: number;
}

export interface OpeningState {
  readonly openingId: string;
  readonly mode: OpeningMode;
  readonly angleRad: number;
  readonly shutter: ShutterState | null;
}

export interface RoomTemperature {
  readonly roomId: string;
  readonly temperatureK: number;
}

export interface Scenario {
  readonly schemaVersion: 1;
  readonly buildingId: string;
  readonly buildingKey: string;
  readonly roomTemperatures: readonly RoomTemperature[];
  readonly exteriorTemperatureK: number;
  readonly openingStates: readonly OpeningState[];
  readonly mesh: { readonly cellSizeM: number };
  readonly time: { readonly durationS: number; readonly maxStepS: number };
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

function positive(value: unknown, label: string): number {
  if (typeof value !== "number" || !Number.isFinite(value) || value <= 0) {
    throw new RangeError(label + " must be finite and positive.");
  }
  return value;
}

function canonicalKey(document: BuildingDocument): string {
  return JSON.stringify(document);
}

/** Exact canonical reference to the independently validated geometry. */
export function scenarioBuildingKey(building: unknown): string {
  return canonicalKey(inspectBuilding(building).document);
}

function shutterMm(value: unknown, maxMm: number): number {
  if (typeof value !== "number" || !Number.isFinite(value)) {
    throw new RangeError("Shutter dimensions must be finite.");
  }
  const scaled = value * 1000;
  const integer = Math.round(scaled);
  if (integer < 0 || integer > maxMm || Math.abs(integer - scaled) > 1e-6) {
    throw new RangeError("Shutter dimensions must be within the aperture at mm precision.");
  }
  return integer === 0 ? 0 : integer;
}

function shutterState(value: unknown, opening: OpeningPlan): ShutterState | null {
  if (!opening.shutter) {
    if (value !== null) throw new RangeError("Opening has no shutter.");
    return null;
  }
  const input = record(value, ["loweredHeightM", "bottomGapM"], "Shutter");
  const height = Math.round(opening.heightM * 1000);
  const lowered = shutterMm(input.loweredHeightM, height);
  const gap = shutterMm(input.bottomGapM, height);
  if (lowered + gap !== height) throw new RangeError("Inconsistent shutter position.");
  return Object.freeze({ loweredHeightM: lowered / 1000, bottomGapM: gap / 1000 });
}

function openingState(input: Record<string, unknown>, opening: OpeningPlan): OpeningState {
  const mode = input.mode;
  const operation = opening.operation;
  if (mode !== "closed") {
    const allowed =
      (mode === "hinged" && operation === "hinged") ||
      (mode === "casement" && (operation === "casement" || operation === "tilt-turn")) ||
      (mode === "tilt" && operation === "tilt-turn");
    if (!allowed) throw new RangeError("Opening mode is not supported by its geometry.");
  }
  const angle = input.angleRad;
  if (
    typeof angle !== "number" ||
    !Number.isFinite(angle) ||
    (mode === "closed" ? angle !== 0 : angle <= 0 || angle > Math.PI / 2)
  ) {
    throw new RangeError("Invalid opening angle.");
  }
  return Object.freeze({
    openingId: opening.id,
    mode: mode as OpeningMode,
    angleRad: angle === 0 ? 0 : angle,
    shutter: shutterState(input.shutter, opening),
  });
}

function indexedRecords<T, R>(
  value: unknown,
  elements: readonly T[],
  elementId: (element: T) => string,
  fields: readonly string[],
  reference: string,
  convert: (input: Record<string, unknown>, element: T) => R,
): readonly R[] {
  if (!Array.isArray(value) || value.length !== elements.length) {
    throw new RangeError("Expected exactly one state per " + reference + ".");
  }
  const byId = new Map(elements.map((element) => [elementId(element), element]));
  const states = new Map<string, R>();
  for (const raw of value) {
    const input = record(raw, fields, reference);
    const id = input[reference];
    if (typeof id !== "string" || states.has(id)) {
      throw new RangeError("Invalid or duplicate " + reference + ".");
    }
    const element = byId.get(id);
    if (element === undefined) throw new RangeError("Unknown " + reference + ".");
    states.set(id, convert(input, element));
  }
  // Building records are already canonical; preserve that order without locale collation.
  return Object.freeze(
    elements.map((element) => {
      const state = states.get(elementId(element));
      if (state === undefined) throw new RangeError("Missing " + reference + ".");
      return state;
    }),
  );
}

/** Validate a scenario against an independently supplied building, without mutating either. */
export function inspectScenario(input: unknown, building: unknown): Scenario {
  const document = inspectBuilding(building).document;
  const fields = [
    "schemaVersion",
    "buildingId",
    "buildingKey",
    "roomTemperatures",
    "exteriorTemperatureK",
    "openingStates",
    "mesh",
    "time",
  ];
  const value = record(input, fields, "Scenario");
  if (value.schemaVersion !== 1) throw new RangeError("Unsupported scenario schema version.");
  const key = canonicalKey(document);
  if (value.buildingId !== document.id || value.buildingKey !== key) {
    throw new RangeError("Scenario refers to a different building or geometry revision.");
  }
  const roomTemperatures = indexedRecords(
    value.roomTemperatures,
    document.rooms,
    (room) => room.id,
    ["roomId", "temperatureK"],
    "roomId",
    (state, room) =>
      Object.freeze({
        roomId: room.id,
        temperatureK: positive(state.temperatureK, "Room temperature"),
      }),
  );
  const openingStates = indexedRecords(
    value.openingStates,
    document.openings,
    (opening) => opening.id,
    ["openingId", "mode", "angleRad", "shutter"],
    "openingId",
    openingState,
  );
  const mesh = record(value.mesh, ["cellSizeM"], "Mesh settings");
  const time = record(value.time, ["durationS", "maxStepS"], "Time settings");
  const durationS = positive(time.durationS, "Duration");
  const maxStepS = positive(time.maxStepS, "Maximum time step");
  if (maxStepS > durationS) throw new RangeError("Maximum time step exceeds duration.");
  return Object.freeze({
    schemaVersion: 1,
    buildingId: document.id,
    buildingKey: key,
    roomTemperatures,
    exteriorTemperatureK: positive(value.exteriorTemperatureK, "Exterior temperature"),
    openingStates,
    mesh: Object.freeze({ cellSizeM: positive(mesh.cellSizeM, "Cell size") }),
    time: Object.freeze({ durationS, maxStepS }),
  });
}

export function parseScenario(json: string, building: unknown): Scenario {
  return inspectScenario(JSON.parse(json), building);
}

export function serializeScenario(input: unknown, building: unknown): string {
  return JSON.stringify(inspectScenario(input, building), null, 2) + "\n";
}
