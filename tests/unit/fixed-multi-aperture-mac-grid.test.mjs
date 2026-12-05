import test from "node:test";
import assert from "node:assert/strict";
import { scenarioBuildingKey } from "../../dist/packages/domain/src/index.js";
import {
  createFixedApertureMacGrid,
  createFixedMultiApertureMacGrid,
  createSealedMacGrid,
} from "../../dist/packages/mesh/src/index.js";

const axes = ["x", "y", "z"];
const room = { id: "room", xM: -1, yM: 0.5, widthM: 2, depthM: 2 };
const plans = [
  ["a", "x:1000:500:2500", 0, 0.5, 0.5, 1],
  ["b", "x:1000:500:2500", 0.5, 0.5, 0.5, 1],
  ["c", "x:-1000:500:2500", 1, 1, 1, 1],
  ["d", "y:2500:-1000:1000", 0.5, 0.5, 0, 0.5],
  ["e", "y:500:-1000:1000", 1.5, 0.5, 1.5, 0.5],
];

function fixture(active = plans.map((p) => p[0]), h = 0.5) {
  const building = {
    schemaVersion: 1,
    id: "multiple-windows",
    heightM: 2,
    rooms: [{ ...room }],
    openings: plans.map(([id, wallId, offsetM, widthM, sillM, heightM]) => ({
      id,
      wallId,
      kind: "window",
      offsetM,
      widthM,
      sillM,
      heightM,
      operation: "casement",
      hinge: "start",
      swing: "positive",
      shutter: false,
    })),
  };
  const scenario = {
    schemaVersion: 1,
    buildingId: building.id,
    buildingKey: scenarioBuildingKey(building),
    roomTemperatures: [{ roomId: room.id, temperatureK: 305 }],
    exteriorTemperatureK: 300,
    openingStates: building.openings.map(({ id }) => ({
      openingId: id,
      mode: active.includes(id) ? "casement" : "closed",
      angleRad: active.includes(id) ? Math.PI / 2 : 0,
      shutter: null,
    })),
    mesh: { cellSizeM: h },
    time: { durationS: 1, maxStepS: 0.01 },
  };
  return { building, scenario };
}

function rekey(building, scenario) {
  scenario.buildingKey = scenarioBuildingKey(building);
}

test("multiple aligned exterior windows have unique face owners, conserved area and unchanged volume", () => {
  const { building, scenario } = fixture();
  const g = createFixedMultiApertureMacGrid(building, scenario);
  const closed = createSealedMacGrid(building, fixture([]).scenario);
  assert.deepEqual(g.shape, [4, 4, 4]);
  assert.equal(g.cellCount, 64);
  assert.equal(g.totalFaceCount, 240);
  assert.equal(g.cellCount * g.cellVolumeM3, 8);
  assert.equal(g.apertureFaceCount, 10);
  assert.equal(g.apertureAreaM2, 2.5);
  assert.deepEqual(
    g.apertures.map((a) => a.openingId),
    ["a", "b", "c", "d", "e"],
  );
  assert.deepEqual(
    g.apertures.map((a) => a.faceCount),
    [2, 2, 4, 1, 1],
  );
  assert.deepEqual(
    g.apertures.map((a) => a.areaM2),
    [0.5, 0.5, 1, 0.25, 0.25],
  );
  const counts = { interior: 0, solid: 0, aperture: 0 };
  const perOpening = new Map(plans.map(([id]) => [id, 0]));
  const incidence = new Uint8Array(g.cellCount);
  let exteriorArea = 0;
  let openArea = 0;
  // Independent physical face-center rectangles in the shifted global coordinate system.
  const rectangles = [
    { id: "a", axis: "x", plane: 1, low: 0.5, high: 1, z0: 0.5, z1: 1.5 },
    { id: "b", axis: "x", plane: 1, low: 1, high: 1.5, z0: 0.5, z1: 1.5 },
    { id: "c", axis: "x", plane: -1, low: 1.5, high: 2.5, z0: 1, z1: 2 },
    { id: "d", axis: "y", plane: 2.5, low: -0.5, high: 0, z0: 0, z1: 0.5 },
    { id: "e", axis: "y", plane: 0.5, low: 0.5, high: 1, z0: 1.5, z1: 2 },
  ];
  for (const axis of axes) {
    for (let i = 0; i < g.faceCounts[axis]; i++) {
      const face = g.faceInfo(axis, i);
      const reference = closed.faceInfo(axis, i);
      assert.deepEqual({ ...face, boundary: reference.boundary }, reference);
      const [x, y, z] = face.centerM;
      const normal = axis === "x" ? x : y;
      const tangent = axis === "x" ? y : x;
      const matches = rectangles.filter(
        (r) =>
          r.axis === axis &&
          r.plane === normal &&
          r.low <= tangent &&
          tangent < r.high &&
          r.z0 <= z &&
          z < r.z1,
      );
      assert.ok(matches.length <= 1);
      const owner = g.apertureForFace(axis, i);
      const expected = matches[0];
      if (expected) {
        assert.equal(face.boundary, "aperture");
        assert.equal(owner.openingId, expected.id);
        assert.equal(
          owner,
          g.apertures.find((a) => a.openingId === expected.id),
        );
        assert.equal(owner.outwardSign, face.minusCell === null ? -1 : 1);
        perOpening.set(expected.id, perOpening.get(expected.id) + 1);
        openArea += face.areaM2;
      } else {
        assert.equal(owner, null);
        assert.equal(face.boundary, reference.boundary === "sealed" ? "solid" : "interior");
      }
      counts[face.boundary]++;
      if (face.boundary !== "interior") exteriorArea += face.areaM2;
      for (const cell of [face.minusCell, face.plusCell]) {
        if (cell !== null) incidence[cell]++;
      }
    }
  }
  assert.deepEqual(counts, { interior: 144, solid: 86, aperture: 10 });
  assert.deepEqual([...perOpening.values()], [2, 2, 4, 1, 1]);
  assert.ok(incidence.every((n) => n === 6));
  assert.equal(exteriorArea, 24);
  assert.equal(openArea, g.apertureAreaM2);
});

test("one active window in the plural API has exact singular topology parity on every wall", () => {
  for (const [id] of plans) {
    const { building, scenario } = fixture([id]);
    const g = createFixedMultiApertureMacGrid(building, scenario);
    const single = createFixedApertureMacGrid(building, scenario);
    assert.deepEqual(g.apertures, [single.aperture]);
    assert.equal(g.apertureFaceCount, single.aperture.faceCount);
    assert.equal(g.apertureAreaM2, single.aperture.areaM2);
    assert.ok(!Object.hasOwn(g, "aperture"));
    for (const axis of axes) {
      for (let i = 0; i < g.faceCounts[axis]; i++) {
        const face = g.faceInfo(axis, i);
        assert.deepEqual(face, single.faceInfo(axis, i));
        assert.equal(
          g.apertureForFace(axis, i),
          face.boundary === "aperture" ? g.apertures[0] : null,
        );
      }
    }
  }
});

test("canonical ordering, immutable metadata, closed windows and nested alignment are deterministic", () => {
  const { building, scenario } = fixture(["b", "c", "d"]);
  const a = createFixedMultiApertureMacGrid(building, scenario);
  building.openings.reverse();
  scenario.openingStates.reverse();
  const b = createFixedMultiApertureMacGrid(building, scenario);
  assert.deepEqual(a.apertures, b.apertures);
  assert.deepEqual(
    a.apertures.map((p) => p.openingId),
    ["b", "c", "d"],
  );
  assert.equal(a.apertureFaceCount, 7);
  assert.ok(Object.isFrozen(a));
  assert.ok(Object.isFrozen(a.apertures));
  assert.ok(a.apertures.every(Object.isFrozen));
  const fine = createFixedMultiApertureMacGrid(building, {
    ...scenario,
    mesh: { cellSizeM: 0.25 },
  });
  assert.equal(fine.apertureFaceCount, 28);
  assert.equal(fine.apertureAreaM2, a.apertureAreaM2);
  assert.equal(fine.cellVolumeM3 * fine.cellCount, a.cellVolumeM3 * a.cellCount);
  building.openings[0].widthM = 0.1;
  scenario.openingStates[0].mode = "closed";
  assert.equal(a.apertureFaceCount, 7);
  assert.equal(a.apertureForFace("x", a.faceIndex("x", 4, 0, 1)), null);
  assert.equal(a.apertureForFace("x", a.faceIndex("x", 4, 1, 1)).openingId, "b");
  assert.throws(() => a.apertureForFace("x", -1));
  assert.throws(() => a.apertureForFace("bad", 0));
});

test("one-cell room supports multiple opposite full-face windows without exterior cells", () => {
  const { building, scenario } = fixture(["a", "c"], 2);
  building.openings = building.openings
    .filter((o) => o.id === "a" || o.id === "c")
    .map((o) => ({ ...o, offsetM: 0, widthM: 2, sillM: 0, heightM: 2 }));
  scenario.openingStates = scenario.openingStates.filter(
    (o) => o.openingId === "a" || o.openingId === "c",
  );
  rekey(building, scenario);
  const g = createFixedMultiApertureMacGrid(building, scenario);
  assert.deepEqual(g.shape, [1, 1, 1]);
  assert.equal(g.cellCount, 1);
  assert.equal(g.totalFaceCount, 6);
  assert.equal(g.apertureFaceCount, 2);
  assert.equal(g.apertureAreaM2, 8);
  assert.equal(g.apertureForFace("x", 0).openingId, "c");
  assert.equal(g.apertureForFace("x", 1).openingId, "a");
  for (const axis of ["y", "z"]) {
    assert.equal(g.apertureForFace(axis, 0), null);
    assert.equal(g.apertureForFace(axis, 1), null);
  }
});

test("plural topology rejects invalid states and geometry without relaxing singular/closed contracts", () => {
  const { building, scenario } = fixture();
  assert.throws(() => createFixedApertureMacGrid(building, scenario), /exactly one open window/);
  assert.throws(() => createSealedMacGrid(building, scenario), /closed/);
  assert.throws(
    () => createFixedMultiApertureMacGrid(building, fixture([]).scenario),
    /at least one/,
  );
  const partial = fixture(["a", "b"]);
  partial.scenario.openingStates[0].angleRad = Math.PI / 4;
  assert.throws(
    () => createFixedMultiApertureMacGrid(partial.building, partial.scenario),
    /fully open casement/,
  );
  const offGrid = fixture(["a", "c"]);
  offGrid.building.openings[0].widthM = 0.499;
  rekey(offGrid.building, offGrid.scenario);
  assert.throws(
    () => createFixedMultiApertureMacGrid(offGrid.building, offGrid.scenario),
    /align exactly/,
  );
  const shutter = fixture(["a", "c"]);
  shutter.building.openings[0].shutter = true;
  shutter.scenario.openingStates[0].shutter = { loweredHeightM: 0, bottomGapM: 1 };
  rekey(shutter.building, shutter.scenario);
  assert.throws(
    () => createFixedMultiApertureMacGrid(shutter.building, shutter.scenario),
    /fully open casement/,
  );
  const twoRooms = fixture(["a", "c"]);
  twoRooms.building.rooms.push({ ...room, id: "other", xM: 10 });
  twoRooms.scenario.roomTemperatures.push({ roomId: "other", temperatureK: 305 });
  rekey(twoRooms.building, twoRooms.scenario);
  assert.throws(
    () => createFixedMultiApertureMacGrid(twoRooms.building, twoRooms.scenario),
    /exactly one rectangular room/,
  );
});
