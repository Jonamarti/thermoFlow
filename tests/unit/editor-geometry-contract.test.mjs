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
