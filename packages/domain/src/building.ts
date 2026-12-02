import type {
  BuildingDocument,
  BuildingGeometry,
  OpeningPlan,
  RectMm,
  RoomPlan,
  WallSegment,
} from "./building-types.js";
import { deriveWallSegments } from "./wall-segments.js";

export type {
  BuildingDocument,
  BuildingGeometry,
  OpeningPlan,
  RoomPlan,
  WallAxis,
  WallSegment,
} from "./building-types.js";

const MAX_MM = 1_000_000;
const MM_ROUNDOFF = 1e-6;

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

function id(value: unknown, label: string): string {
  if (typeof value !== "string" || !/^[a-zA-Z0-9][a-zA-Z0-9_-]{0,63}$/.test(value)) {
    throw new TypeError(label + " must be a stable ASCII identifier.");
  }
  return value;
}

function mm(value: unknown, label: string, minimum = 0): number {
  if (typeof value !== "number" || !Number.isFinite(value)) {
    throw new RangeError(label + " must be finite.");
  }
  const scaled = value * 1000;
  const integer = Math.round(scaled);
  if (integer < minimum || integer > MAX_MM || Math.abs(integer - scaled) > MM_ROUNDOFF) {
    throw new RangeError(label + " must use millimetre precision and be within bounds.");
  }
  return integer === 0 ? 0 : integer;
}

function choice<const T extends readonly string[]>(
  value: unknown,
  values: T,
  label: string,
): T[number] {
  if (typeof value !== "string" || !values.includes(value)) {
    throw new TypeError(label + " has an unsupported value.");
  }
  return value as T[number];
}

function ordered<T extends { readonly id: string }>(values: T[]): T[] {
  return values.sort((a, b) => (a.id < b.id ? -1 : a.id > b.id ? 1 : 0));
}

function room(value: unknown): { plan: RoomPlan; rect: RectMm } {
  const input = record(value, ["id", "xM", "yM", "widthM", "depthM"], "Room");
  const roomId = id(input.id, "Room id");
  const x = mm(input.xM, "Room x", -MAX_MM);
  const y = mm(input.yM, "Room y", -MAX_MM);
  const width = mm(input.widthM, "Room width", 1);
  const depth = mm(input.depthM, "Room depth", 1);
  if (x + width > MAX_MM || y + depth > MAX_MM) throw new RangeError("Room exceeds bounds.");
  return {
    plan: Object.freeze({
      id: roomId,
      xM: x / 1000,
      yM: y / 1000,
      widthM: width / 1000,
      depthM: depth / 1000,
    }),
    rect: { id: roomId, x0: x, x1: x + width, y0: y, y1: y + depth },
  };
}

function overlaps(a0: number, a1: number, b0: number, b1: number): boolean {
  return Math.max(a0, b0) < Math.min(a1, b1);
}

function opening(
  value: unknown,
  walls: ReadonlyMap<string, WallSegment>,
  height: number,
): OpeningPlan {
  const fields = [
    "id",
    "wallId",
    "kind",
    "offsetM",
    "widthM",
    "sillM",
    "heightM",
    "operation",
    "hinge",
    "swing",
    "shutter",
  ];
  const input = record(value, fields, "Opening");
  const openingId = id(input.id, "Opening id");
  const wall = typeof input.wallId === "string" ? walls.get(input.wallId) : undefined;
  if (!wall) throw new RangeError("Opening references an unknown wall.");
  const kind = choice(input.kind, ["window", "door"], "Opening kind");
  const operation = choice(
    input.operation,
    ["fixed", "casement", "tilt-turn", "hinged"],
    "Opening operation",
  );
  const offset = mm(input.offsetM, "Opening offset");
  const width = mm(input.widthM, "Opening width", 1);
  const sill = mm(input.sillM, "Opening sill");
  const openingHeight = mm(input.heightM, "Opening height", 1);
  const length = Math.round(wall.endM * 1000) - Math.round(wall.startM * 1000);
  if (offset + width > length || sill + openingHeight > height) {
    throw new RangeError("Opening exceeds wall bounds.");
  }
  if (typeof input.shutter !== "boolean") throw new TypeError("Shutter must be boolean.");
  if (kind === "door" && (sill !== 0 || operation !== "hinged" || input.shutter)) {
    throw new RangeError("Doors must be floor-level, hinged and without a shutter.");
  }
  if (
    kind === "window" &&
    (operation === "hinged" || (wall.negativeRoomId && wall.positiveRoomId))
  ) {
    throw new RangeError("Windows require an exterior wall and a supported window operation.");
  }
  const hinge = input.hinge === null ? null : choice(input.hinge, ["start", "end"], "Hinge");
  const swing =
    input.swing === null ? null : choice(input.swing, ["negative", "positive"], "Swing");
  if (operation === "fixed" ? hinge !== null || swing !== null : hinge === null || swing === null) {
    throw new RangeError("Fixed openings have no hinge/swing; operable openings require both.");
  }
  return Object.freeze({
    id: openingId,
    wallId: wall.id,
    kind,
    offsetM: offset / 1000,
    widthM: width / 1000,
    sillM: sill / 1000,
    heightM: openingHeight / 1000,
    operation,
    hinge,
    swing,
    shutter: input.shutter,
  });
}

function openingOverlap(a: OpeningPlan, b: OpeningPlan): boolean {
  if (a.wallId !== b.wallId) return false;
  const interval = (o: OpeningPlan) => {
    const x = Math.round(o.offsetM * 1000);
    const z = Math.round(o.sillM * 1000);
    return [x, x + Math.round(o.widthM * 1000), z, z + Math.round(o.heightM * 1000)] as const;
  };
  const [a0, a1, az0, az1] = interval(a);
  const [b0, b1, bz0, bz1] = interval(b);
  return overlaps(a0, a1, b0, b1) && overlaps(az0, az1, bz0, bz1);
}

/** Validate untrusted data and return an immutable canonical document and derived geometry. */
export function inspectBuilding(input: unknown): BuildingGeometry {
  const value = record(input, ["schemaVersion", "id", "heightM", "rooms", "openings"], "Building");
  if (value.schemaVersion !== 1) throw new RangeError("Unsupported building schema version.");
  const buildingId = id(value.id, "Building id");
  const height = mm(value.heightM, "Building height", 1);
  if (!Array.isArray(value.rooms) || value.rooms.length < 1 || value.rooms.length > 128) {
    throw new RangeError("Use 1–128 rooms.");
  }
  if (!Array.isArray(value.openings) || value.openings.length > 512) {
    throw new RangeError("Use at most 512 openings.");
  }
  const ids = new Set([buildingId]);
  const rooms: RoomPlan[] = [];
  const rectangles: RectMm[] = [];
  let floorAreaMm2 = 0;
  for (const inputRoom of value.rooms) {
    const { plan, rect } = room(inputRoom);
    if (ids.has(plan.id)) throw new RangeError("Duplicate element id: " + plan.id);
    ids.add(plan.id);
    for (const other of rectangles) {
      if (
        overlaps(rect.x0, rect.x1, other.x0, other.x1) &&
        overlaps(rect.y0, rect.y1, other.y0, other.y1)
      ) {
        throw new RangeError("Room interiors overlap: " + plan.id + " and " + other.id);
      }
    }
    rooms.push(plan);
    rectangles.push(rect);
    floorAreaMm2 += (rect.x1 - rect.x0) * (rect.y1 - rect.y0);
  }
  const walls = deriveWallSegments(rectangles);
  const byId = new Map(walls.map((wall) => [wall.id, wall]));
  const openings: OpeningPlan[] = [];
  for (const inputOpening of value.openings) {
    const plan = opening(inputOpening, byId, height);
    if (ids.has(plan.id)) throw new RangeError("Duplicate element id: " + plan.id);
    ids.add(plan.id);
    if (openings.some((other) => openingOverlap(plan, other))) {
      throw new RangeError("Openings overlap: " + plan.id);
    }
    openings.push(plan);
  }
  const document: BuildingDocument = Object.freeze({
    schemaVersion: 1,
    id: buildingId,
    heightM: height / 1000,
    rooms: Object.freeze(ordered(rooms)),
    openings: Object.freeze(ordered(openings)),
  });
  const floorAreaM2 = floorAreaMm2 / 1e6;
  return Object.freeze({
    document,
    walls,
    floorAreaM2,
    airVolumeM3: floorAreaM2 * document.heightM,
  });
}

export function parseBuildingDocument(json: string): BuildingDocument {
  return inspectBuilding(JSON.parse(json)).document;
}

export function serializeBuildingDocument(input: unknown): string {
  return JSON.stringify(inspectBuilding(input).document, null, 2) + "\n";
}
