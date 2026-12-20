import assert from "node:assert/strict";
import test from "node:test";
import { createGeometryEditor } from "../../dist/apps/web/src/editor/geometry-transaction.js";
import { serializeBuildingDocument } from "../../dist/packages/domain/src/index.js";

const room = (id, xM, widthM) => ({ id, xM, yM: 0, widthM, depthM: 3 });
const window = {
  id: "w-1",
  wallId: "y:3000:0:4000",
  kind: "window",
  offsetM: 1.101,
  widthM: 0.8,
  sillM: 0.8,
  heightM: 1.2,
  operation: "fixed",
  hinge: null,
  swing: null,
  shutter: false,
};
const building = (rooms, openings) => ({
  schemaVersion: 1,
  id: "unit-editor-fixture",
  heightM: 3,
  rooms,
  openings,
});
const seed = building([room("west", 0, 4)], [window]);
const resize = (widthMm, depthMm = 3000) => ({
  type: "resize-room",
  roomId: "west",
  widthMm,
  depthMm,
});
const get = (result) => {
  assert.equal(result.ok, true, JSON.stringify(result));
  return result.value;
};
const code = (result, expected) => {
  assert.equal(result.ok, false, JSON.stringify(result));
  assert.equal(result.error.code, expected);
};

test("invalid/cancelled/foreign proposals and inspection leave the accepted document intact", () => {
  const editor = createGeometryEditor(seed);
  const old = editor.snapshot();
  code(editor.preview(0, resize(4000)), "NO_CHANGE");
  code(editor.preview(20, resize(5000)), "STALE_PREVIEW");
  code(editor.preview(0, resize(4000.1)), "INVALID_COMMAND");
  code(editor.preview(0, resize(5000, 3100)), "HOST_UNRESOLVED");
  const proposal = get(editor.preview(0, resize(5000)));
  assert.strictEqual(editor.snapshot().document, old.document);
  assert.throws(() => {
    proposal.document.openings[0].offsetM = 0;
  }, TypeError);
  const other = createGeometryEditor(seed);
  code(other.commit(proposal), "UNKNOWN_PREVIEW");
  get(editor.cancel(proposal));
  code(editor.commit(proposal), "UNKNOWN_PREVIEW");
  assert.deepEqual(editor.snapshot(), old);
});

test("committing a resize retains opening identity and exact offset; undo and redo reuse snapshots", () => {
  const editor = createGeometryEditor(seed);
  const initial = serializeBuildingDocument(editor.snapshot().document);
  const pending = get(editor.preview(0, resize(5000)));
  const commit = get(editor.commit(pending));
  assert.equal(commit.revision, 1);
  assert.equal(commit.document.rooms[0].id, "west");
  assert.deepEqual(commit.document.openings[0], { ...window, wallId: "y:3000:0:5000" });
  code(editor.commit(pending), "UNKNOWN_PREVIEW");
  assert.equal(serializeBuildingDocument(get(editor.undo()).document), initial);
  assert.strictEqual(get(editor.redo()).document, commit.document);
});

test("the delayed preview remains stale after undo to byte-identical geometry, without consuming redo", () => {
  const editor = createGeometryEditor(seed);
  const initial = serializeBuildingDocument(editor.snapshot().document);
  const delayed = get(editor.preview(0, resize(6000)));
  const other = get(editor.commit(get(editor.preview(0, resize(5000)))));
  const undone = get(editor.undo());
  assert.equal(serializeBuildingDocument(undone.document), initial);
  assert.equal(undone.revision, 2);
  assert.equal(undone.canRedo, true);
  code(editor.commit(delayed), "STALE_PREVIEW");
  assert.deepEqual(editor.snapshot(), undone);
  assert.strictEqual(get(editor.redo()).document, other.document);
  get(editor.undo());
  get(editor.commit(get(editor.preview(editor.snapshot().revision, resize(7000)))));
  code(editor.redo(), "NO_REDO");
});

test("the unchanged ID of a newly shared wall does not grandfather its exterior door", () => {
  const door = {
    ...window,
    id: "d-1",
    wallId: "x:5000:0:3000",
    kind: "door",
    sillM: 0,
    heightM: 2.1,
    operation: "hinged",
    hinge: "start",
    swing: "positive",
  };
  const editor = createGeometryEditor(building([room("west", 0, 4), room("east", 5, 3)], [door]));
  const before = editor.snapshot();
  const proposal = editor.preview(0, resize(5000));
  code(proposal, "HOST_UNRESOLVED");
  assert.equal(proposal.error.openingId, "d-1");
  assert.deepEqual(editor.snapshot(), before);
  code(editor.preview(0, resize(5500)), "INVALID_GEOMETRY");
  assert.deepEqual(editor.snapshot(), before);
});
