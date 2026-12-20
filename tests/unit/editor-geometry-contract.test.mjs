import assert from "node:assert/strict";
import test from "node:test";
import {
  inspectBuilding,
  parseBuildingDocument,
  serializeBuildingDocument,
} from "../../dist/packages/domain/src/index.js";

const makeRoom = (id, xM, yM, widthM, depthM) => ({ id, xM, yM, widthM, depthM });
const makeBuilding = (rooms, openings = []) => ({
  schemaVersion: 1,
  id: "editor-contract-fixture",
  heightM: 2.6,
  rooms,
  openings,
});

const windowOn = (wallId, offsetM, widthM = 0.9) => ({
  id: "window-01",
  wallId,
  kind: "window",
  offsetM,
  widthM,
  sillM: 0.85,
  heightM: 1.15,
  operation: "fixed",
  hinge: null,
  swing: null,
  shutter: false,
});

test("extending a wall changes its derived ID without changing the existing project", () => {
  const before = inspectBuilding(
    makeBuilding([makeRoom("west", 0, 0, 4, 3)], [windowOn("y:3000:0:4000", 1.2)]),
  ).document;
  const bytes = serializeBuildingDocument(before);
  const expandedRooms = [makeRoom("west", 0, 0, 5, 3)];
  assert.throws(
    () => inspectBuilding(makeBuilding(expandedRooms, before.openings)),
    /unknown wall/,
  );
  assert.equal(serializeBuildingDocument(before), bytes);

  const changedWall = inspectBuilding(makeBuilding(expandedRooms)).walls.find(
    (wall) => wall.axis === "y" && wall.coordinateM === 3 && wall.negativeRoomId === "west",
  );
  assert.equal(changedWall?.id, "y:3000:0:5000");
  assert.ok(changedWall);
  const originalOpening = before.openings[0];
  const edited = inspectBuilding(
    makeBuilding(expandedRooms, [{ ...originalOpening, wallId: changedWall.id }]),
  ).document;
  assert.equal(edited.openings[0].id, originalOpening.id);
  assert.equal(changedWall.startM + edited.openings[0].offsetM, 1.2);
  assert.equal(edited.openings[0].widthM, originalOpening.widthM);
  assert.deepEqual(parseBuildingDocument(serializeBuildingDocument(edited)), edited);
});

test("a window cannot be silently assigned across a T junction", () => {
  const pristine = inspectBuilding(
    makeBuilding([makeRoom("west", 0, 0, 4, 4)], [windowOn("x:4000:0:4000", 0.5)]),
  ).document;
  const mutatedRooms = [makeRoom("west", 0, 0, 4, 4), makeRoom("annex", 4, 1, 2, 2)];
  const geometry = inspectBuilding(makeBuilding(mutatedRooms));
  const split = geometry.walls
    .filter((wall) => wall.axis === "x" && wall.coordinateM === 4)
    .map((wall) => [wall.startM, wall.endM, wall.negativeRoomId, wall.positiveRoomId]);
  assert.deepEqual(split, [
    [0, 1, "west", null],
    [1, 3, "west", "annex"],
    [3, 4, "west", null],
  ]);
  const opening = pristine.openings[0];
  assert.throws(() => inspectBuilding(makeBuilding(mutatedRooms, [opening])), /unknown wall/);
  assert.throws(
    () => inspectBuilding(makeBuilding(mutatedRooms, [{ ...opening, wallId: "x:4000:0:1000" }])),
    /exceeds wall bounds/,
  );
  assert.equal(pristine.openings[0].wallId, "x:4000:0:4000");
});

test("an unchanged wall ID can hide an exterior-to-shared door change", () => {
  const door = {
    ...windowOn("x:5000:0:3000", 1.2),
    kind: "door",
    sillM: 0,
    heightM: 2.1,
    operation: "hinged",
    hinge: "start",
    swing: "positive",
  };
  const east = makeRoom("east", 5, 0, 3, 3);
  const old = inspectBuilding(makeBuilding([makeRoom("west", 0, 0, 4, 3), east], [door]));
  const edited = inspectBuilding(makeBuilding([makeRoom("west", 0, 0, 5, 3), east], [door]));
  const beforeHost = old.walls.find(({ id }) => id === door.wallId);
  const afterHost = edited.walls.find(({ id }) => id === door.wallId);
  assert.ok(beforeHost);
  assert.ok(afterHost);
  assert.deepEqual([beforeHost.negativeRoomId, beforeHost.positiveRoomId], [null, "east"]);
  assert.deepEqual([afterHost.negativeRoomId, afterHost.positiveRoomId], ["west", "east"]);
  // Both are valid v1 documents; the editor has to identify the semantic change.
  assert.deepEqual(old.document.openings[0], edited.document.openings[0]);
});

test("in four rooms a full interval fits against a junction while crossing it does not", () => {
  const west = makeRoom("west", 0, -1, 4, 4);
  const nextRooms = [
    west,
    makeRoom("link", 4, 0, 2, 2),
    makeRoom("north", 4, 2, 2, 2),
    makeRoom("south", 5, -2, 2, 1.5),
  ];
  const original = inspectBuilding(
    makeBuilding([west], [windowOn("x:4000:-1000:3000", 0.05, 0.95)]),
  );
  const prior = serializeBuildingDocument(original.document);
  const split = inspectBuilding(makeBuilding(nextRooms)).walls.filter(
    (wall) => wall.axis === "x" && wall.coordinateM === 4 && wall.negativeRoomId === "west",
  );
  assert.deepEqual(
    split.map((w) => [w.startM, w.endM, w.positiveRoomId]),
    [
      [-1, 0, null],
      [0, 2, "link"],
      [2, 3, "north"],
    ],
  );
  const [outside] = split;
  assert.ok(outside);
  const originalOpening = original.document.openings[0];
  const assigned = inspectBuilding(
    makeBuilding(nextRooms, [{ ...originalOpening, wallId: outside.id }]),
  );
  assert.equal(assigned.document.openings[0].id, originalOpening.id);
  assert.equal(
    Math.round(outside.startM * 1000) + Math.round(originalOpening.offsetM * 1000),
    -950,
  );
  assert.equal(
    1000 * (outside.endM - outside.startM),
    Math.round(originalOpening.offsetM * 1000) + Math.round(originalOpening.widthM * 1000),
  );
  assert.throws(
    () => inspectBuilding(makeBuilding(nextRooms, [windowOn(outside.id, 0.8, 0.4)])),
    /exceeds wall bounds/,
  );
  assert.equal(serializeBuildingDocument(original.document), prior);
});
