import assert from "node:assert/strict";
import test from "node:test";
import { createGeometryEditor } from "../../dist/apps/web/src/editor/geometry-transaction.js";
import { serializeBuildingDocument } from "../../dist/packages/domain/src/index.js";

const room = (id, xM, widthM, yM = 0, depthM = 3) => ({ id, xM, yM, widthM, depthM });
const door = {
  id: "d-1",
  wallId: "x:4000:0:3000",
  kind: "door",
  offsetM: 1.101,
  widthM: 0.8,
  sillM: 0,
  heightM: 2.1,
  operation: "hinged",
  hinge: "start",
  swing: "positive",
  shutter: false,
};
const building = (rooms, openings = [door]) => ({
  schemaVersion: 1,
  id: "shared-wall-fixture",
  heightM: 3,
  rooms,
  openings,
});
const initial = building([room("west", 0, 4), room("east", 4, 4)]);
const move = (coordinateMm, wallId = door.wallId) => ({
  type: "move-shared-wall",
  wallId,
  coordinateMm,
});
function get(result) {
  assert.equal(result.ok, true, JSON.stringify(result));
  return result.value;
}
function code(result, expected) {
  assert.equal(result.ok, false, JSON.stringify(result));
  assert.equal(result.error.code, expected);
}
function area(doc) {
  return doc.rooms.reduce((n, r) => n + r.widthM * r.depthM, 0);
}

test("moves a full shared wall and its door as one reversible transaction", () => {
  const editor = createGeometryEditor(initial);
  const old = editor.snapshot();
  const proposed = get(editor.preview(old.revision, move(5000)));
  assert.deepEqual(editor.snapshot(), old);
  assert.deepEqual(proposed.document.rooms, [room("east", 5, 3), room("west", 0, 5)]);
  assert.deepEqual(proposed.document.openings, [{ ...door, wallId: "x:5000:0:3000" }]);
  assert.equal(area(proposed.document), area(old.document));
  const undoCandidate = get(editor.commit(proposed));
  assert.equal(undoCandidate.revision, old.revision + 1);
  const restored = get(editor.undo());
  assert.equal(
    serializeBuildingDocument(restored.document),
    serializeBuildingDocument(old.document),
  );
  assert.equal(restored.canUndo, false);
  assert.deepEqual(get(editor.redo()).document, undoCandidate.document);
  code(editor.preview(old.revision, move(4500)), "STALE_PREVIEW");
});
test("handles a horizontal wall at a nonzero offset, and cancellation changes nothing", () => {
  const horizontal = { ...door, wallId: "y:4000:-2000:1000" };
  const editor = createGeometryEditor(
    building([room("south", -2, 3, 0, 4), room("north", -2, 3, 4, 4)], [horizontal]),
  );
  const old = editor.snapshot();
  const p = get(editor.preview(0, move(3501, horizontal.wallId)));
  assert.deepEqual(p.document.rooms, [
    room("north", -2, 3, 3.501, 4.499),
    room("south", -2, 3, 0, 3.501),
  ]);
  assert.deepEqual(p.document.openings, [{ ...horizontal, wallId: "y:3501:-2000:1000" }]);
  get(editor.cancel(p));
  code(editor.commit(p), "UNKNOWN_PREVIEW");
  assert.deepEqual(editor.snapshot(), old);
});
test("rejects exterior walls, no-ops, collapse, unknown IDs, and fractional millimetres", () => {
  const editor = createGeometryEditor(initial);
  const old = editor.snapshot();
  code(editor.preview(0, move(1000, "x:0:0:3000")), "SHARED_WALL_UNSUPPORTED");
  code(editor.preview(0, move(4000)), "NO_CHANGE");
  code(editor.preview(0, move(8000)), "INVALID_GEOMETRY");
  code(editor.preview(0, move(5000, "old-wall")), "SHARED_WALL_UNSUPPORTED");
  code(editor.preview(0, move(5000.1)), "INVALID_COMMAND");
  assert.deepEqual(editor.snapshot(), old);
});
test("rejects partial sides and a third room touching the swept region without changing history", () => {
  const partial = { ...door, wallId: "x:4000:0:2000" };
  const a = createGeometryEditor(
    building([room("west", 0, 4), room("east", 4, 4, 0, 2)], [partial]),
  );
  const b = createGeometryEditor(
    building([room("west", 0, 4), room("east", 4, 4), room("north", 0, 8, 3, 2)]),
  );
  for (const [editor, wallId] of [
    [a, partial.wallId],
    [b, door.wallId],
  ]) {
    const old = editor.snapshot();
    code(editor.preview(0, move(5000, wallId)), "SHARED_WALL_UNSUPPORTED");
    assert.deepEqual(editor.snapshot(), old);
  }
});
test("preserves a window away from the tabique and refuses an opening crossed by the move", () => {
  const window = {
    ...door,
    id: "w-1",
    wallId: "y:3000:4000:8000",
    kind: "window",
    offsetM: 1.101,
    sillM: 0.8,
    heightM: 1.2,
    operation: "fixed",
    hinge: null,
    swing: null,
  };
  const editor = createGeometryEditor(building(initial.rooms, [door, window]));
  const old = editor.snapshot();
  const acceptedWindow = get(editor.preview(0, move(5000))).document.openings.find(
    (o) => o.id === window.id,
  );
  assert.deepEqual(acceptedWindow, { ...window, wallId: "y:3000:5000:8000", offsetM: 0.101 });
  const denied = editor.preview(0, move(5500));
  code(denied, "HOST_UNRESOLVED");
  assert.equal(denied.error.openingId, window.id);
  assert.deepEqual(editor.snapshot(), old);
});
