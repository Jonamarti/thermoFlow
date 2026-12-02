import test from "node:test";
import assert from "node:assert/strict";
import {
  inspectBuilding,
  inspectScenario,
  parseBuildingDocument,
  parseScenario,
  serializeBuildingDocument,
  serializeScenario,
} from "../../dist/packages/domain/src/index.js";
import { SealedSimulation } from "../../dist/packages/simulation/src/index.js";
import {
  SEALED_ROOM,
  TEMPLATES,
  adaptLegacySealedRoom,
  cloneTemplate,
  getTemplate,
} from "../../dist/packages/templates/src/index.js";

const settings = {
  initialK: 293.15,
  exteriorK: 278.15,
  mesh: { cellSizeM: 0.2 },
  time: { durationS: 3600, maxStepS: 1 },
};

test("five synthetic templates have independent expected areas, volumes and topology", () => {
  const expected = [
    ["sealed-room-v1", 1, 12, 0, 2],
    ["kitchen-v1", 1, 12, 0, 1],
    ["two-rooms-v1", 2, 21, 1, 1],
    ["cross-ventilation-v1", 2, 24, 1, 3],
    ["dwelling-v1", 4, 48, 4, 6],
  ];
  assert.equal(TEMPLATES.length, expected.length);
  assert.deepEqual(
    TEMPLATES.map((t) => t.id),
    expected.map((e) => e[0]),
  );
  for (const [id, rooms, area, internalWalls, openingCount] of expected) {
    const t = getTemplate(id);
    const g = inspectBuilding(t.building);
    assert.equal(g.document.rooms.length, rooms);
    assert.equal(g.floorAreaM2, area);
    assert.ok(Math.abs(g.airVolumeM3 - area * 2.6) < 1e-12);
    assert.equal(g.walls.filter((w) => w.negativeRoomId && w.positiveRoomId).length, internalWalls);
    assert.equal(g.document.openings.length, openingCount);
    assert.equal(t.scenario.roomTemperatures.length, rooms);
    assert.equal(t.scenario.openingStates.length, openingCount);
    assert.equal(t.scenario.exteriorTemperatureK, 278.15);
    assert.ok(t.name.length > 0 && t.purpose.length > 0);
    assert.deepEqual(inspectScenario(t.scenario, t.building), t.scenario);
    if (id !== "sealed-room-v1") assert.equal(t.reference, null);
  }
  assert.equal(getTemplate("sealed-room-v1").reference.kind, "analytic-sealed-0d");
});

test("cross ventilation links opposite exterior windows through an actual shared door", () => {
  const t = getTemplate("cross-ventilation-v1");
  const g = inspectBuilding(t.building);
  const wallFor = (id) => {
    const o = g.document.openings.find((opening) => opening.id === id);
    return g.walls.find((wall) => wall.id === o.wallId);
  };
  const west = wallFor("west-window");
  const east = wallFor("east-window");
  const door = wallFor("connecting-door");
  assert.deepEqual(
    [west.axis, west.coordinateM, west.negativeRoomId, west.positiveRoomId],
    ["x", 0, null, "west-room"],
  );
  assert.deepEqual(
    [east.axis, east.coordinateM, east.negativeRoomId, east.positiveRoomId],
    ["x", 8, "east-room", null],
  );
  assert.equal(door.negativeRoomId, "west-room");
  assert.equal(door.positiveRoomId, "east-room");
  assert.ok(t.scenario.openingStates.every((o) => o.mode !== "closed"));
});

test("multi-room and two-room fixtures exercise mixed states and temperature differences", () => {
  const two = getTemplate("two-rooms-v1");
  assert.equal(two.scenario.roomTemperatures.find((r) => r.roomId === "warm").temperatureK, 295.15);
  assert.equal(two.scenario.roomTemperatures.find((r) => r.roomId === "cool").temperatureK, 289.15);
  const dwelling = getTemplate("dwelling-v1");
  const modes = new Map(dwelling.scenario.openingStates.map((o) => [o.openingId, o.mode]));
  assert.equal(modes.get("kitchen-window"), "tilt");
  assert.equal(modes.get("bedroom-hall"), "closed");
  assert.equal(modes.get("kitchen-living"), "hinged");
  assert.equal(modes.get("living-hall"), "hinged");
  const kitchen = getTemplate("kitchen-v1");
  assert.equal(kitchen.scenario.openingStates[0].shutter.bottomGapM, 1.15);
});

test("all templates round-trip and clone with new identity, without mutating originals", () => {
  assert.ok(Object.isFrozen(TEMPLATES));
  for (const t of TEMPLATES) {
    const buildingJson = serializeBuildingDocument(t.building);
    const scenarioJson = serializeScenario(t.scenario, t.building);
    const building = parseBuildingDocument(buildingJson);
    assert.deepEqual(parseScenario(scenarioJson, building), t.scenario);
    const copy = cloneTemplate(t.id, "copy-" + t.id);
    assert.equal(copy.building.id, "copy-" + t.id);
    assert.equal(copy.scenario.buildingId, copy.building.id);
    assert.notEqual(copy.scenario.buildingKey, t.scenario.buildingKey);
    assert.notEqual(copy.building.rooms[0], t.building.rooms[0]);
    assert.notEqual(copy.scenario.roomTemperatures[0], t.scenario.roomTemperatures[0]);
    assert.deepEqual(copy.building.rooms, t.building.rooms);
    assert.deepEqual(copy.scenario.openingStates, t.scenario.openingStates);
    assert.ok(Object.isFrozen(copy) && Object.isFrozen(t));
    assert.throws(() => inspectScenario(t.scenario, copy.building));
    assert.equal(serializeBuildingDocument(t.building), buildingJson);
    assert.equal(serializeScenario(t.scenario, t.building), scenarioJson);
  }
  assert.throws(() => getTemplate("unknown"));
  assert.throws(() => cloneTemplate("kitchen-v1", "sealed-room-v1"));
  assert.throws(() => cloneTemplate("kitchen-v1", ""));
});

test("legacy adapter preserves room geometry and converts centre-relative offsets", () => {
  const pair = adaptLegacySealedRoom(SEALED_ROOM, settings);
  const { building, scenario } = pair;
  const g = inspectBuilding(building);
  assert.equal(building.id, SEALED_ROOM.id);
  assert.equal(building.rooms[0].widthM, SEALED_ROOM.dimensions.widthM);
  assert.equal(building.rooms[0].depthM, SEALED_ROOM.dimensions.depthM);
  assert.equal(building.heightM, SEALED_ROOM.dimensions.heightM);
  assert.ok(Math.abs(g.airVolumeM3 - 31.2) < 1e-12);
  const window = building.openings.find((o) => o.id === "window-01");
  const door = building.openings.find((o) => o.id === "door-01");
  assert.equal(window.wallId, "y:3000:0:4000");
  assert.equal(window.offsetM, 1.25);
  assert.equal(door.wallId, "x:0:0:3000");
  assert.equal(door.offsetM, 1.17);
  assert.ok(scenario.openingStates.every((o) => o.mode === "closed" && o.angleRad === 0));
  for (const legacy of SEALED_ROOM.openings) {
    const converted = building.openings.find((o) => o.id === legacy.id);
    for (const field of ["widthM", "heightM", "sillM", "kind"]) {
      assert.equal(converted[field], legacy[field]);
    }
  }
});

test("legacy adapter rejects incompatible versions, open states and unrepresentable geometry", () => {
  const opening = SEALED_ROOM.openings[0];
  for (const bad of [
    { ...SEALED_ROOM, schemaVersion: 2 },
    { ...SEALED_ROOM, envelope: "conductive" },
    { ...SEALED_ROOM, extra: true },
    { ...SEALED_ROOM, openings: [{ ...opening, state: "open" }] },
    { ...SEALED_ROOM, openings: [{ ...opening, wall: "south" }] },
    { ...SEALED_ROOM, openings: [{ ...opening, offsetM: 2 }] },
    { ...SEALED_ROOM, openings: [{ ...opening, widthM: 1.501 }] },
    { ...SEALED_ROOM, openings: [opening, { ...opening, id: "another" }] },
  ]) {
    assert.throws(() => adaptLegacySealedRoom(bad, settings));
  }
  assert.throws(() => adaptLegacySealedRoom(SEALED_ROOM, { ...settings, initialK: 0 }));
});

test("adapted sealed fixture preserves the independent analytical solution", () => {
  const { building, scenario } = adaptLegacySealedRoom(SEALED_ROOM, settings);
  const dimensions = {
    widthM: building.rooms[0].widthM,
    depthM: building.rooms[0].depthM,
    heightM: building.heightM,
  };
  const original = new SealedSimulation(
    SEALED_ROOM.dimensions,
    settings.initialK,
    settings.exteriorK,
  );
  const adapted = new SealedSimulation(
    dimensions,
    scenario.roomTemperatures[0].temperatureK,
    scenario.exteriorTemperatureK,
  );
  for (const exteriorK of [243.15, 278.15, 323.15]) {
    for (const sim of [original, adapted]) {
      sim.setExterior(exteriorK);
      sim.advance(3600);
    }
    assert.deepEqual(adapted.snapshot(), original.snapshot());
    const snapshot = adapted.snapshot();
    assert.equal(snapshot.temperatureK, settings.initialK);
    assert.equal(snapshot.energyErrorJ, 0);
    assert.equal(snapshot.massFlowKgS, 0);
  }
});
