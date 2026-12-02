import test from "node:test";
import assert from "node:assert/strict";
import {
  inspectScenario,
  parseScenario,
  scenarioBuildingKey,
  serializeScenario,
} from "../../dist/packages/domain/src/index.js";

const window = (id, offsetM, operation, shutter = false) => ({
  id,
  wallId: "y:3000:0:4000",
  kind: "window",
  offsetM,
  widthM: 1,
  sillM: 1,
  heightM: 1,
  operation,
  hinge: operation === "fixed" ? null : "start",
  swing: operation === "fixed" ? null : "negative",
  shutter,
});
const building = () => ({
  schemaVersion: 1,
  id: "scenario-fixture",
  heightM: 2.6,
  rooms: [
    { id: "a", xM: 0, yM: 0, widthM: 4, depthM: 3 },
    { id: "b", xM: 4, yM: 0, widthM: 2, depthM: 3 },
  ],
  openings: [
    window("fixed", 0, "fixed"),
    window("casement", 1, "casement"),
    window("tilt", 2, "tilt-turn", true),
    {
      id: "door",
      wallId: "x:4000:0:3000",
      kind: "door",
      offsetM: 0.1,
      widthM: 0.9,
      sillM: 0,
      heightM: 2,
      operation: "hinged",
      hinge: "start",
      swing: "positive",
      shutter: false,
    },
  ],
});
const scenario = (b) => ({
  schemaVersion: 1,
  buildingId: b.id,
  buildingKey: scenarioBuildingKey(b),
  roomTemperatures: [
    { roomId: "b", temperatureK: 294.15 },
    { roomId: "a", temperatureK: 293.15 },
  ],
  exteriorTemperatureK: 278.15,
  openingStates: [
    {
      openingId: "tilt",
      mode: "tilt",
      angleRad: 0.2,
      shutter: { loweredHeightM: 0.9, bottomGapM: 0.1 },
    },
    { openingId: "fixed", mode: "closed", angleRad: 0, shutter: null },
    { openingId: "door", mode: "hinged", angleRad: Math.PI / 2, shutter: null },
    { openingId: "casement", mode: "casement", angleRad: 0.5, shutter: null },
  ],
  mesh: { cellSizeM: 0.2 },
  time: { durationS: 3600, maxStepS: 1 },
});

test("scenario round-trips independently of room, opening and state order", () => {
  const b = building();
  const s = scenario(b);
  const json = serializeScenario(s, b);
  const result = parseScenario(json, b);
  b.rooms.reverse();
  b.openings.reverse();
  s.roomTemperatures.reverse();
  s.openingStates.reverse();
  assert.equal(serializeScenario(s, b), json);
  assert.equal(serializeScenario(result, b), json);
  assert.deepEqual(result.roomTemperatures.map((r) => r.roomId), ["a", "b"]);
  assert.deepEqual(result.openingStates.map((o) => o.openingId), [
    "casement",
    "door",
    "fixed",
    "tilt",
  ]);
});

test("scenario is a deeply frozen, independent snapshot", () => {
  const b = building();
  const s = scenario(b);
  const result = inspectScenario(s, b);
  s.roomTemperatures[0].temperatureK = 999;
  s.openingStates[0].shutter.bottomGapM = 0.9;
  s.mesh.cellSizeM = 0.9;
  assert.equal(result.roomTemperatures[1].temperatureK, 294.15);
  assert.equal(result.openingStates[3].shutter.bottomGapM, 0.1);
  assert.equal(result.mesh.cellSizeM, 0.2);
  for (const obj of [
    result,
    result.mesh,
    result.time,
    result.roomTemperatures,
    ...result.roomTemperatures,
    result.openingStates,
    ...result.openingStates,
    result.openingStates[3].shutter,
  ]) {
    assert.ok(Object.isFrozen(obj));
  }
});

test("scenario rejects a different building or changed geometry with the same IDs", () => {
  const b = building();
  const s = scenario(b);
  assert.throws(() => inspectScenario(s, { ...b, id: "different" }), /different building/);
  assert.throws(() => inspectScenario(s, { ...b, heightM: 3 }), /geometry revision/);
  assert.throws(() => inspectScenario({ ...s, buildingKey: "wrong" }, b), /geometry revision/);
});

test("scenario requires exactly one known room and opening record per element", () => {
  const b = building();
  const s = scenario(b);
  for (const field of ["roomTemperatures", "openingStates"]) {
    const records = s[field];
    const ref = field === "roomTemperatures" ? "roomId" : "openingId";
    for (const invalid of [
      records.slice(1),
      [...records, records[0]],
      [records[1], ...records.slice(1)],
      [{ ...records[0], [ref]: "unknown" }, ...records.slice(1)],
      [{ ...records[0], unexpected: true }, ...records.slice(1)],
    ]) {
      assert.throws(() => inspectScenario({ ...s, [field]: invalid }, b));
    }
  }
});

test("opening modes and angles follow the geometry capability matrix", () => {
  const b = building();
  const s = scenario(b);
  const change = (id, patch) => ({
    ...s,
    openingStates: s.openingStates.map((o) => (o.openingId === id ? { ...o, ...patch } : o)),
  });
  assert.doesNotThrow(() => inspectScenario(change("tilt", { mode: "casement" }), b));
  for (const o of s.openingStates) {
    assert.doesNotThrow(() =>
      inspectScenario(change(o.openingId, { mode: "closed", angleRad: 0 }), b),
    );
  }
  for (const [id, patch] of [
    ["fixed", { mode: "casement", angleRad: 0.1 }],
    ["door", { mode: "tilt" }],
    ["casement", { mode: "tilt" }],
    ["tilt", { mode: "hinged" }],
    ["tilt", { mode: "sliding" }],
    ["tilt", { mode: "closed" }],
    ["door", { angleRad: 0 }],
    ["door", { angleRad: -0.1 }],
    ["door", { angleRad: Math.PI }],
    ["door", { angleRad: NaN }],
  ]) {
    assert.throws(() => inspectScenario(change(id, patch), b));
  }
});

test("shutter dimensions are consistent and independent of sash mode", () => {
  const b = building();
  const s = scenario(b);
  const change = (id, shutter) => ({
    ...s,
    openingStates: s.openingStates.map((o) => (o.openingId === id ? { ...o, shutter } : o)),
  });
  for (const gap of [0, 0.1, 0.3, 1]) {
    const lowered = 1 - gap;
    const result = inspectScenario(
      change("tilt", { loweredHeightM: lowered, bottomGapM: gap }),
      b,
    );
    assert.equal(result.openingStates[3].shutter.bottomGapM, gap);
  }
  for (const invalid of [
    null,
    { loweredHeightM: 0.9, bottomGapM: 0.2 },
    { loweredHeightM: 1.1, bottomGapM: -0.1 },
    { loweredHeightM: 0.9995, bottomGapM: 0.0005 },
    { loweredHeightM: Infinity, bottomGapM: 0 },
  ]) {
    assert.throws(() => inspectScenario(change("tilt", invalid), b));
  }
  assert.throws(() =>
    inspectScenario(change("door", { loweredHeightM: 0, bottomGapM: 2 }), b),
  );
});

test("scenario rejects unsupported versions, fields and nonphysical scalar inputs", () => {
  const b = building();
  const s = scenario(b);
  for (const bad of [
    null,
    { ...s, schemaVersion: 2 },
    { ...s, wind: 0 },
    { ...s, exteriorTemperatureK: 0 },
    { ...s, exteriorTemperatureK: "278.15" },
    { ...s, exteriorTemperatureK: Infinity },
    { ...s, mesh: { cellSizeM: 0 } },
    { ...s, time: { durationS: 0, maxStepS: 1 } },
    { ...s, time: { durationS: 1, maxStepS: 2 } },
    {
      ...s,
      roomTemperatures: [{ ...s.roomTemperatures[0], temperatureK: -1 }, s.roomTemperatures[1]],
    },
  ]) {
    assert.throws(() => inspectScenario(bad, b));
  }
  assert.throws(() => parseScenario("{bad", b));
});

test("a building with no openings requires an explicitly empty opening state array", () => {
  const b = { ...building(), openings: [] };
  const s = { ...scenario(b), openingStates: [] };
  assert.deepEqual(inspectScenario(s, b).openingStates, []);
  assert.throws(() => inspectScenario({ ...s, openingStates: null }, b));
});
