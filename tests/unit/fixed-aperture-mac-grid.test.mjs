import test from "node:test";
import assert from "node:assert/strict";
import { scenarioBuildingKey } from "../../dist/packages/domain/src/index.js";
import {
  createFixedApertureMacGrid,
  createSealedMacGrid,
} from "../../dist/packages/mesh/src/index.js";

const axes = ["x", "y", "z"];
const room = { id: "room", xM: -3.2, yM: 1.5, widthM: 4, depthM: 3 };

function near(actual, expected, tolerance = 1e-12) {
  assert.ok(Math.abs(actual - expected) <= tolerance, actual + " != " + expected);
}

function fixture(axis = "x", sign = 1, options = {}) {
  const plan = { ...room, ...options.room };
  const heightM = options.heightM ?? 2.6;
  const normalLow = axis === "x" ? plan.xM : plan.yM;
  const normalLength = axis === "x" ? plan.widthM : plan.depthM;
  const tangentLow = axis === "x" ? plan.yM : plan.xM;
  const tangentLength = axis === "x" ? plan.depthM : plan.widthM;
  const coordinate = normalLow + (sign === 1 ? normalLength : 0);
  const mm = (value) => Math.round(value * 1000);
  const wallId = [axis, mm(coordinate), mm(tangentLow), mm(tangentLow + tangentLength)].join(":");
  const opening = {
    id: "window",
    wallId,
    kind: "window",
    offsetM: 0.8,
    widthM: 1.2,
    sillM: 0.8,
    heightM: 1.2,
    operation: "casement",
    hinge: "start",
    swing: "positive",
    shutter: false,
    ...options.opening,
  };
  const building = {
    schemaVersion: 1,
    id: "aperture-fixture",
    heightM,
    rooms: [plan],
    openings: [opening],
  };
  const state = {
    openingId: opening.id,
    mode: "casement",
    angleRad: Math.PI / 2,
    shutter: null,
    ...options.state,
  };
  const scenario = {
    schemaVersion: 1,
    buildingId: building.id,
    buildingKey: scenarioBuildingKey(building),
    roomTemperatures: [{ roomId: plan.id, temperatureK: 293.15 }],
    exteriorTemperatureK: 283.15,
    openingStates: [state],
    mesh: { cellSizeM: options.h ?? 0.2 },
    time: { durationS: 1, maxStepS: 0.01 },
  };
  return { building, scenario };
}

function withClosed(scenario) {
  return {
    ...scenario,
    openingStates: scenario.openingStates.map((state) => ({
      ...state,
      mode: "closed",
      angleRad: 0,
    })),
  };
}

function openGrid(axis, sign, options) {
  const { building, scenario } = fixture(axis, sign, options);
  return createFixedApertureMacGrid(building, scenario);
}

test("all four vertical apertures have exact independent face masks and sealed lattice parity", () => {
  for (const axis of ["x", "y"]) {
    for (const sign of [-1, 1]) {
      const { building, scenario } = fixture(axis, sign);
      const g = createFixedApertureMacGrid(building, scenario);
      const closed = createSealedMacGrid(building, withClosed(scenario));
      const normal = axis === "x" ? 0 : 1;
      const tangent = 1 - normal;
      const plane = sign === -1 ? 0 : g.shape[normal];
      assert.deepEqual(g.shape, [20, 15, 13]);
      assert.deepEqual(g.originM, [-3.2, 1.5, 0]);
      assert.deepEqual(g.faceCounts, { x: 4095, y: 4160, z: 4200 });
      assert.equal(g.cellCount, 3900);
      assert.equal(g.totalFaceCount, 12455);
      assert.equal(g.buildingKey, scenario.buildingKey);
      assert.equal(g.roomId, "room");
      near(g.cellCount * g.cellVolumeM3, 31.2);
      assert.deepEqual(g.aperture, {
        openingId: "window",
        wallId: building.openings[0].wallId,
        axis,
        outwardSign: sign,
        tangentAxis: axis === "x" ? "y" : "x",
        facePlaneIndex: plane,
        tangentStartIndex: 4,
        tangentEndIndex: 10,
        zStartIndex: 4,
        zEndIndex: 10,
        faceCount: 36,
        areaM2: 36 * g.faceAreasM2[axis],
      });
      near(g.aperture.areaM2, 1.44);

      for (let i = 0; i < g.cellCount; i++) {
        assert.deepEqual(g.cellCoordinates(i), closed.cellCoordinates(i));
        assert.deepEqual(g.cellCenterM(i), closed.cellCenterM(i));
        assert.equal(g.cellIndex(...g.cellCoordinates(i)), i);
      }
      const incidence = new Uint8Array(g.cellCount);
      const counts = { interior: 0, solid: 0, aperture: 0 };
      let totalExteriorArea = 0;
      let apertureArea = 0;
      for (const a of axes) {
        for (let i = 0; i < g.faceCounts[a]; i++) {
          const f = g.faceInfo(a, i);
          const s = closed.faceInfo(a, i);
          const ijk = f.coordinates;
          const isOpen =
            a === axis &&
            ijk[normal] === plane &&
            ijk[tangent] >= 4 &&
            ijk[tangent] < 10 &&
            ijk[2] >= 4 &&
            ijk[2] < 10;
          const expected = isOpen ? "aperture" : s.boundary === "sealed" ? "solid" : "interior";
          assert.equal(f.boundary, expected);
          assert.deepEqual({ ...f, boundary: s.boundary }, s);
          assert.equal(g.faceIndex(a, ...ijk), i);
          counts[f.boundary]++;
          for (const neighbor of [f.minusCell, f.plusCell]) {
            if (neighbor !== null) incidence[neighbor]++;
          }
          if (f.boundary !== "interior") totalExteriorArea += f.areaM2;
          if (isOpen) {
            apertureArea += f.areaM2;
            assert.equal(sign === -1 ? f.minusCell : f.plusCell, null);
            const adjacent = [...ijk];
            if (sign === 1) adjacent[normal]--;
            assert.equal(sign === -1 ? f.plusCell : f.minusCell, g.cellIndex(...adjacent));
          }
        }
      }
      assert.deepEqual(counts, { interior: 10945, solid: 1474, aperture: 36 });
      assert.ok(incidence.every((n) => n === 6));
      near(totalExteriorArea, 60.4, 1e-9);
      near(apertureArea, 1.44);
      assert.throws(() => createSealedMacGrid(building, scenario), /closed/);
    }
  }
});

test("anisotropic grid preserves full face area and accepts only exact rational alignment", () => {
  const a = openGrid("x", -1, {
    room: { widthM: 2, depthM: 1.2 },
    heightM: 1.5,
    h: 0.6,
    opening: { offsetM: 0.6, widthM: 0.6, sillM: 0.5, heightM: 1 },
  });
  assert.deepEqual(a.shape, [4, 2, 3]);
  assert.deepEqual(a.spacingM, [0.5, 0.6, 0.5]);
  assert.equal(a.aperture.faceCount, 2);
  near(a.aperture.areaM2, 0.6);
  assert.equal(a.faceInfo("x", a.faceIndex("x", 0, 1, 1)).boundary, "aperture");
  assert.equal(a.faceInfo("x", a.faceIndex("x", 0, 1, 2)).boundary, "aperture");
  assert.equal(a.faceInfo("x", a.faceIndex("x", 0, 1, 0)).boundary, "solid");
  assert.equal(a.faceInfo("x", a.faceIndex("x", 4, 1, 1)).boundary, "solid");

  const rational = {
    room: { widthM: 1, depthM: 1 },
    heightM: 1,
    h: 0.18,
    opening: { offsetM: 0.5, widthM: 0.5, sillM: 0, heightM: 0.5 },
  };
  const b = openGrid("y", 1, rational);
  assert.deepEqual(b.shape, [6, 6, 6]);
  assert.equal(b.aperture.faceCount, 9);
  near(b.aperture.areaM2, 0.25);
  assert.throws(
    () =>
      openGrid("y", 1, {
        ...rational,
        opening: { ...rational.opening, offsetM: 0.167, widthM: 0.333 },
      }),
    /align exactly/,
  );
});

test("single-cell and full-wall aperture have no additional exterior air volume", () => {
  const single = openGrid("y", -1, {
    room: { widthM: 1, depthM: 1 },
    heightM: 1,
    h: 2,
    opening: { offsetM: 0, widthM: 1, sillM: 0, heightM: 1 },
  });
  assert.deepEqual(single.shape, [1, 1, 1]);
  assert.equal(single.cellCount, 1);
  assert.equal(single.cellVolumeM3, 1);
  assert.equal(single.totalFaceCount, 6);
  assert.equal(single.aperture.faceCount, 1);
  assert.equal(single.aperture.areaM2, 1);
  for (const axis of axes) {
    for (let i = 0; i < 2; i++) {
      const face = single.faceInfo(axis, i);
      assert.equal(face.boundary, axis === "y" && i === 0 ? "aperture" : "solid");
      assert.deepEqual([face.minusCell, face.plusCell], i === 0 ? [null, 0] : [0, null]);
    }
  }

  const full = openGrid("x", 1, {
    opening: { offsetM: 0, widthM: 3, sillM: 0, heightM: 2.6 },
  });
  assert.equal(full.aperture.faceCount, 15 * 13);
  near(full.aperture.areaM2, 7.8);
});

test("off-grid edges, unsupported opening modes and invalid requests fail", () => {
  for (const opening of [
    { offsetM: 0.801 },
    { widthM: 1.201 },
    { sillM: 0.801 },
    { heightM: 1.201 },
  ]) {
    assert.throws(() => openGrid("x", 1, { opening }), /align exactly/);
  }
  assert.throws(
    () => openGrid("x", 1, { state: { mode: "closed", angleRad: 0 } }),
    /exactly one open window/,
  );
  assert.throws(
    () => openGrid("x", 1, { state: { angleRad: Math.PI / 4 } }),
    /fully open casement/,
  );
  assert.throws(
    () =>
      openGrid("x", 1, {
        opening: { operation: "tilt-turn" },
        state: { mode: "tilt", angleRad: Math.PI / 2 },
      }),
    /fully open casement/,
  );
  assert.throws(
    () =>
      openGrid("x", 1, {
        opening: { shutter: true },
        state: { shutter: { loweredHeightM: 0, bottomGapM: 1.2 } },
      }),
    /fully open casement/,
  );
  assert.throws(
    () =>
      openGrid("x", 1, {
        opening: { operation: "fixed", hinge: null, swing: null },
      }),
    /not supported/,
  );
  assert.throws(
    () =>
      openGrid("x", 1, {
        opening: { kind: "door", operation: "hinged", sillM: 0 },
        state: { mode: "hinged" },
      }),
    /fully open casement/,
  );
  for (const h of [0, -1, NaN, Infinity, Number.MIN_VALUE, 0.001]) {
    assert.throws(() => openGrid("x", 1, { h }));
  }
  const { building, scenario } = fixture();
  assert.throws(
    () => createFixedApertureMacGrid(building, { ...scenario, buildingKey: "wrong" }),
    /different building/,
  );
  assert.throws(() =>
    createFixedApertureMacGrid(building, {
      ...scenario,
      openingStates: [{ ...scenario.openingStates[0], openingId: "unknown" }],
    }),
  );
});

test("second closed window stays solid; multiple active apertures and rooms are rejected", () => {
  const { building, scenario } = fixture("x", 1);
  const opposite = fixture("x", -1).building.openings[0];
  const twoWindows = {
    ...building,
    openings: [...building.openings, { ...opposite, id: "other-window" }],
  };
  const second = { openingId: "other-window", mode: "closed", angleRad: 0, shutter: null };
  const withSecond = {
    ...scenario,
    buildingKey: scenarioBuildingKey(twoWindows),
    openingStates: [...scenario.openingStates, second],
  };
  const g = createFixedApertureMacGrid(twoWindows, withSecond);
  assert.equal(g.aperture.faceCount, 36);
  assert.equal(g.faceInfo("x", g.faceIndex("x", 0, 4, 4)).boundary, "solid");
  assert.throws(
    () =>
      createFixedApertureMacGrid(twoWindows, {
        ...withSecond,
        openingStates: [
          scenario.openingStates[0],
          { ...second, mode: "casement", angleRad: Math.PI / 2 },
        ],
      }),
    /exactly one open window/,
  );
  const twoRooms = {
    ...building,
    rooms: [...building.rooms, { ...room, id: "second-room", xM: 10 }],
  };
  assert.throws(
    () =>
      createFixedApertureMacGrid(twoRooms, {
        ...scenario,
        buildingKey: scenarioBuildingKey(twoRooms),
        roomTemperatures: [
          ...scenario.roomTemperatures,
          { roomId: "second-room", temperatureK: 293.15 },
        ],
      }),
    /one rectangular room/,
  );
});

test("aperture topology owns immutable metadata and checks indices", () => {
  const { building, scenario } = fixture("y", 1);
  const original = JSON.stringify({ building, scenario });
  const a = createFixedApertureMacGrid(building, scenario);
  const b = createFixedApertureMacGrid(building, scenario);
  assert.equal(JSON.stringify({ building, scenario }), original);
  assert.deepEqual(a.aperture, b.aperture);
  assert.deepEqual(a.faceInfo("y", 0), b.faceInfo("y", 0));
  for (const object of [
    a,
    a.aperture,
    a.shape,
    a.originM,
    a.spacingM,
    a.faceCounts,
    a.faceShapes,
    a.faceShapes.x,
    a.faceInfo("x", 0),
    a.faceInfo("x", 0).coordinates,
    a.faceInfo("x", 0).centerM,
    a.cellCoordinates(0),
  ]) {
    assert.ok(Object.isFrozen(object));
  }
  building.openings[0].widthM = 0.2;
  scenario.openingStates[0].angleRad = 0;
  assert.equal(a.aperture.faceCount, 36);
  assert.equal(a.faceInfo("y", a.faceIndex("y", 4, 15, 4)).boundary, "aperture");
  for (const index of [-1, 0.5, NaN, Infinity, a.cellCount]) {
    assert.throws(() => a.cellCoordinates(index));
  }
  for (const axis of axes) {
    assert.throws(() => a.faceIndex(axis, -1, 0, 0));
    assert.throws(() => a.faceInfo(axis, a.faceCounts[axis]));
  }
  assert.throws(() => a.faceInfo("bad", 0));
});
