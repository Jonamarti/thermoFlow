import test from "node:test";
import assert from "node:assert/strict";
import {
  inspectBuilding,
  parseBuildingDocument,
  serializeBuildingDocument,
} from "../../dist/packages/domain/src/index.js";

const room = (id, xM, yM, widthM, depthM) => ({ id, xM, yM, widthM, depthM });
const building = (rooms, openings = []) => ({
  schemaVersion: 1,
  id: "fixture",
  heightM: 2.6,
  rooms,
  openings,
});
const door = (wallId, overrides = {}) => ({
  id: "door-01",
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
  ...overrides,
});
const window = (wallId, overrides = {}) => ({
  id: "window-01",
  wallId,
  kind: "window",
  offsetM: 0.5,
  widthM: 1.5,
  sillM: 0.9,
  heightM: 1.15,
  operation: "tilt-turn",
  hinge: "end",
  swing: "negative",
  shutter: true,
  ...overrides,
});

test("single rectangular room has four unique exterior walls and correct volume", () => {
  const result = inspectBuilding(building([room("kitchen", 0, 0, 4, 3)]));
  assert.equal(result.walls.length, 4);
  assert.equal(result.floorAreaM2, 12);
  // SI volume is Float64; allow only arithmetic roundoff, as in the original fixture.
  assert.ok(Math.abs(result.airVolumeM3 - 31.2) < 1e-12);
  assert.ok(result.walls.every((w) => (w.negativeRoomId === null) !== (w.positiveRoomId === null)));
  assert.deepEqual(
    result.walls.map((w) => w.id),
    ["x:0:0:3000", "x:4000:0:3000", "y:0:0:4000", "y:3000:0:4000"],
  );
});

test("adjacent rooms have one shared wall and one interior door", () => {
  const input = building([room("a", 0, 0, 4, 3), room("b", 4, 0, 2, 3)], [door("x:4000:0:3000")]);
  const result = inspectBuilding(input);
  const interior = result.walls.filter((w) => w.negativeRoomId && w.positiveRoomId);
  assert.equal(result.walls.length, 7);
  assert.equal(interior.length, 1);
  assert.equal(interior[0].id, "x:4000:0:3000");
  assert.equal(interior[0].negativeRoomId, "a");
  assert.equal(interior[0].positiveRoomId, "b");
  assert.equal(result.document.openings[0].wallId, interior[0].id);
  assert.equal(result.floorAreaM2, 18);
});

test("partial adjacency splits walls at T junctions, without duplicate surfaces", () => {
  const result = inspectBuilding(building([room("a", 0, 0, 4, 4), room("b", 4, 1, 2, 2)]));
  const onJoin = result.walls.filter((w) => w.axis === "x" && w.coordinateM === 4);
  assert.deepEqual(
    onJoin.map((w) => [w.startM, w.endM, w.negativeRoomId, w.positiveRoomId]),
    [
      [0, 1, "a", null],
      [1, 3, "a", "b"],
      [3, 4, "a", null],
    ],
  );
  const triple = inspectBuilding(
    building([room("a", 0, 0, 4, 4), room("b", 4, 0, 2, 2), room("c", 4, 2, 2, 2)]),
  );
  assert.equal(triple.walls.filter((w) => w.negativeRoomId && w.positiveRoomId).length, 3);
});

test("corner contact and disjoint rooms do not create shared wall segments", () => {
  const result = inspectBuilding(
    building([room("a", 0, 0, 2, 2), room("b", 2, 2, 2, 2), room("c", 8, 8, 2, 2)]),
  );
  assert.equal(result.walls.length, 12);
  assert.ok(result.walls.every((w) => !w.negativeRoomId || !w.positiveRoomId));
});

test("canonical JSON and wall identity are independent of input order", () => {
  const a = room("a", -4, 0, 4, 3);
  const b = room("b", 0, 0, 4, 3);
  const d = door("x:0:0:3000");
  const w = window("y:3000:-4000:0");
  const one = building([a, b], [d, w]);
  const two = building([b, a], [w, d]);
  const json = serializeBuildingDocument(one);
  assert.equal(json, serializeBuildingDocument(two));
  assert.equal(json, serializeBuildingDocument(parseBuildingDocument(json)));
  assert.deepEqual(inspectBuilding(one), inspectBuilding(two));
  const result = inspectBuilding(one);
  one.rooms[0].widthM = 99;
  assert.equal(result.document.rooms[0].widthM, 4);
  assert.ok(Object.isFrozen(result.document.rooms[0]));
  assert.ok(Object.isFrozen(result.document.openings[0]));
  assert.ok(Object.isFrozen(result.walls[0]));
  assert.ok(Object.isFrozen(result.document.rooms));
});

test("rejects malformed, unsupported and overlapping room geometry", () => {
  const base = building([room("a", 0, 0, 4, 3)]);
  for (const input of [
    null,
    { ...base, schemaVersion: 2 },
    { ...base, arbitrary: true },
    building([]),
    building([room("a", 0, 0, 0, 3)]),
    building([room("a", 0, 0, Infinity, 3)]),
    building([room("a", 0, 0, 4.0004, 3)]),
    building([room("a", 999, 0, 4, 3)]),
    building([room("a", 0, 0, 4, 3), room("b", 3, 1, 4, 3)]),
    building([room("a", 0, 0, 4, 3), room("a", 4, 0, 4, 3)]),
  ]) {
    assert.throws(() => inspectBuilding(input));
  }
  assert.throws(() => parseBuildingDocument("{bad"));
  assert.equal(
    inspectBuilding(building([room("a", 0.1 + 0.2, 0, 4, 3)])).document.rooms[0].xM,
    0.3,
  );
});

test("rejects invalid opening references, geometry, capabilities and overlap", () => {
  const rooms = [room("a", 0, 0, 4, 3), room("b", 4, 0, 4, 3)];
  const exterior = "y:3000:0:4000";
  const interior = "x:4000:0:3000";
  for (const openings of [
    [door("nonexistent")],
    [door(interior, { offsetM: 2.5 })],
    [door(interior, { sillM: 0.1 })],
    [door(interior, { shutter: true })],
    [window(interior)],
    [window(exterior, { heightM: 2 })],
    [window(exterior, { hinge: null })],
    [window(exterior, { operation: "fixed" })],
    [window(exterior, { id: "a" })],
    [window(exterior), window(exterior, { id: "other", offsetM: 1.2 })],
  ]) {
    assert.throws(() => inspectBuilding(building(rooms, openings)));
  }
  const valid = inspectBuilding(
    building(rooms, [
      window(exterior),
      window(exterior, { id: "other", offsetM: 2, widthM: 1 }),
      door(interior),
    ]),
  );
  assert.equal(valid.document.openings.length, 3);
});
