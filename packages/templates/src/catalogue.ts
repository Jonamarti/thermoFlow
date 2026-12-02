import {
  type BuildingDocument,
  type OpeningPlan,
  type OpeningState,
  type RoomPlan,
  type RoomTemperature,
  inspectBuilding,
  inspectScenario,
  scenarioBuildingKey,
} from "../../domain/src/index.js";
import { type BuildingScenario, adaptLegacySealedRoom } from "./legacy.js";
import { SEALED_ROOM } from "./sealed-room.js";

interface SealedReference {
  readonly kind: "analytic-sealed-0d";
  readonly temperatureDriftK: 0;
  readonly energyErrorJ: 0;
  readonly massFlowKgS: 0;
}

export interface BuildingTemplate extends BuildingScenario {
  readonly id: string;
  readonly name: string;
  readonly purpose: string;
  readonly reference: SealedReference | null;
}

const mesh = Object.freeze({ cellSizeM: 0.2 });
const time = Object.freeze({ durationS: 3600, maxStepS: 1 });
const exteriorK = 278.15;

function room(id: string, xM: number, yM: number, widthM: number, depthM: number): RoomPlan {
  return { id, xM, yM, widthM, depthM };
}

function windowPlan(
  id: string,
  wallId: string,
  swing: "negative" | "positive",
  shutter = false,
): OpeningPlan {
  return {
    id,
    wallId,
    kind: "window",
    offsetM: 0.5,
    widthM: 1.5,
    sillM: 0.9,
    heightM: 1.15,
    operation: "tilt-turn",
    hinge: "start",
    swing,
    shutter,
  };
}

function doorPlan(id: string, wallId: string): OpeningPlan {
  return {
    id,
    wallId,
    kind: "door",
    offsetM: 0.3,
    widthM: 0.9,
    sillM: 0,
    heightM: 2.05,
    operation: "hinged",
    hinge: "start",
    swing: "positive",
    shutter: false,
  };
}

function state(opening: OpeningPlan, mode: OpeningState["mode"], angleRad: number): OpeningState {
  return {
    openingId: opening.id,
    mode,
    angleRad,
    shutter: opening.shutter ? { loweredHeightM: 0, bottomGapM: opening.heightM } : null,
  };
}

function fixture(
  id: string,
  name: string,
  purpose: string,
  rooms: readonly RoomPlan[],
  openings: readonly OpeningPlan[],
  roomTemperatures: readonly RoomTemperature[],
  openingStates: readonly OpeningState[],
): BuildingTemplate {
  const input: BuildingDocument = { schemaVersion: 1, id, heightM: 2.6, rooms, openings };
  const building = inspectBuilding(input).document;
  const scenario = inspectScenario(
    {
      schemaVersion: 1,
      buildingId: building.id,
      buildingKey: scenarioBuildingKey(building),
      roomTemperatures,
      exteriorTemperatureK: exteriorK,
      openingStates,
      mesh,
      time,
    },
    building,
  );
  return Object.freeze({ id, name, purpose, building, scenario, reference: null });
}

function sealed(): BuildingTemplate {
  const pair = adaptLegacySealedRoom(SEALED_ROOM, {
    initialK: 293.15,
    exteriorK,
    mesh,
    time,
  });
  const reference: SealedReference = Object.freeze({
    kind: "analytic-sealed-0d",
    temperatureDriftK: 0,
    energyErrorJ: 0,
    massFlowKgS: 0,
  });
  return Object.freeze({
    id: pair.building.id,
    name: "Sealed room",
    purpose: "Independent sealed adiabatic conservation reference.",
    ...pair,
    reference,
  });
}

function kitchen(): BuildingTemplate {
  const opening = windowPlan("kitchen-window", "y:3000:0:4000", "negative", true);
  return fixture(
    "kitchen-v1",
    "Kitchen with one window",
    "Single exterior opening and shutter experiments; no predicted airflow yet.",
    [room("kitchen", 0, 0, 4, 3)],
    [opening],
    [{ roomId: "kitchen", temperatureK: 293.15 }],
    [state(opening, "casement", Math.PI / 3)],
  );
}

function twoRooms(): BuildingTemplate {
  const door = doorPlan("connecting-door", "x:4000:0:3000");
  return fixture(
    "two-rooms-v1",
    "Two connected rooms",
    "Inter-room exchange with a temperature difference and sealed exterior.",
    [room("warm", 0, 0, 4, 3), room("cool", 4, 0, 3, 3)],
    [door],
    [
      { roomId: "warm", temperatureK: 295.15 },
      { roomId: "cool", temperatureK: 289.15 },
    ],
    [state(door, "hinged", Math.PI / 2)],
  );
}

function crossVentilation(): BuildingTemplate {
  const west = windowPlan("west-window", "x:0:0:3000", "positive");
  const east = windowPlan("east-window", "x:8000:0:3000", "negative");
  const door = doorPlan("connecting-door", "x:4000:0:3000");
  return fixture(
    "cross-ventilation-v1",
    "Cross ventilation",
    "Opposite exterior apertures connected by an interior door; no imposed wind.",
    [room("west-room", 0, 0, 4, 3), room("east-room", 4, 0, 4, 3)],
    [west, east, door],
    [
      { roomId: "west-room", temperatureK: 293.15 },
      { roomId: "east-room", temperatureK: 293.15 },
    ],
    [
      state(west, "casement", Math.PI / 2),
      state(east, "casement", Math.PI / 2),
      state(door, "hinged", Math.PI / 2),
    ],
  );
}

function dwelling(): BuildingTemplate {
  const openings = [
    windowPlan("kitchen-window", "y:0:0:4000", "positive", true),
    windowPlan("bedroom-window", "y:6000:0:4000", "negative", true),
    windowPlan("living-window", "x:8000:0:3000", "negative"),
    doorPlan("kitchen-living", "x:4000:0:3000"),
    doorPlan("living-hall", "y:3000:4000:8000"),
    doorPlan("bedroom-hall", "x:4000:3000:6000"),
  ];
  return fixture(
    "dwelling-v1",
    "Four-room dwelling",
    "Mixed opening states and internal connectivity for future multi-room experiments.",
    [
      room("kitchen", 0, 0, 4, 3),
      room("living", 4, 0, 4, 3),
      room("bedroom", 0, 3, 4, 3),
      room("hall", 4, 3, 4, 3),
    ],
    openings,
    [
      { roomId: "kitchen", temperatureK: 294.15 },
      { roomId: "living", temperatureK: 293.15 },
      { roomId: "bedroom", temperatureK: 291.15 },
      { roomId: "hall", temperatureK: 292.15 },
    ],
    openings.map((o) =>
      o.id === "kitchen-window"
        ? state(o, "tilt", 0.2)
        : o.kind === "door" && o.id !== "bedroom-hall"
          ? state(o, "hinged", Math.PI / 2)
          : state(o, "closed", 0),
    ),
  );
}

/** Synthetic, immutable fixtures. No actual building data or computed ventilation. */
export const TEMPLATES: readonly BuildingTemplate[] = Object.freeze([
  sealed(),
  kitchen(),
  twoRooms(),
  crossVentilation(),
  dwelling(),
]);

export function getTemplate(id: string): BuildingTemplate {
  const template = TEMPLATES.find((item) => item.id === id);
  if (!template) throw new RangeError("Unknown template: " + id);
  return template;
}

/** New independent immutable documents with a new building identity and rebound scenario. */
export function cloneTemplate(id: string, newBuildingId: string): BuildingScenario {
  const original = getTemplate(id);
  if (TEMPLATES.some((item) => item.building.id === newBuildingId)) {
    throw new RangeError("Clone requires a new building ID.");
  }
  const building = inspectBuilding({ ...original.building, id: newBuildingId }).document;
  const scenario = inspectScenario(
    {
      ...original.scenario,
      buildingId: building.id,
      buildingKey: scenarioBuildingKey(building),
    },
    building,
  );
  return Object.freeze({ building, scenario });
}
