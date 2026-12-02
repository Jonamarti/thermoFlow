import test from "node:test";
import assert from "node:assert/strict";
import { scenarioBuildingKey } from "../../dist/packages/domain/src/index.js";
import { createSealedMacGrid } from "../../dist/packages/mesh/src/index.js";
import { getTemplate } from "../../dist/packages/templates/src/index.js";

const sealed = getTemplate("sealed-room-v1");
const axes = ["x", "y", "z"];

function grid(h = 0.2) {
  return createSealedMacGrid(sealed.building, { ...sealed.scenario, mesh: { cellSizeM: h } });
}

function near(actual, expected, tolerance = 1e-12) {
  assert.ok(Math.abs(actual - expected) <= tolerance, actual + " != " + expected);
}

test("reference room has the independent expected MAC counts and volume", () => {
  const g = grid();
  assert.deepEqual(g.shape, [20, 15, 13]);
  assert.deepEqual(g.faceShapes, { x: [21, 15, 13], y: [20, 16, 13], z: [20, 15, 14] });
  assert.equal(g.cellCount, 3900);
  assert.deepEqual(g.faceCounts, { x: 4095, y: 4160, z: 4200 });
  assert.equal(g.totalFaceCount, 12455);
  near(g.cellCount * g.cellVolumeM3, 31.2);
  assert.equal(g.buildingKey, sealed.scenario.buildingKey);
  assert.equal(g.roomId, "room-01");
  g.spacingM.forEach((value) => near(value, 0.2));
  for (const axis of axes) near(g.faceAreasM2[axis], 0.04);
});

test("every scalar centre round-trips through x-fastest indexing", () => {
  const g = grid();
  const [nx, ny, nz] = g.shape;
  for (let k = 0; k < nz; k++) {
    for (let j = 0; j < ny; j++) {
      for (let i = 0; i < nx; i++) {
        const index = g.cellIndex(i, j, k);
        assert.equal(index, i + nx * (j + ny * k));
        assert.deepEqual(g.cellCoordinates(index), [i, j, k]);
        const center = g.cellCenterM(index);
        near(center[0], (i + 0.5) * 0.2);
        near(center[1], (j + 0.5) * 0.2);
        near(center[2], (k + 0.5) * 0.2);
      }
    }
  }
});

test("every face has correct orientation, mask, coordinates and incidence", () => {
  const g = grid();
  const incidence = new Uint8Array(g.cellCount);
  let boundaries = 0;
  let interior = 0;
  let area = 0;
  for (const [normal, axis] of axes.entries()) {
    const shape = g.faceShapes[axis];
    for (let k = 0; k < shape[2]; k++) {
      for (let j = 0; j < shape[1]; j++) {
        for (let i = 0; i < shape[0]; i++) {
          const index = g.faceIndex(axis, i, j, k);
          assert.equal(index, i + shape[0] * (j + shape[1] * k));
          const f = g.faceInfo(axis, index);
          assert.equal(f.index, index);
          assert.equal(f.axis, axis);
          assert.deepEqual(f.coordinates, [i, j, k]);
          near(f.areaM2, 0.04);
          const ijk = [i, j, k];
          for (let a = 0; a < 3; a++) {
            near(f.centerM[a], (ijk[a] + (a === normal ? 0 : 0.5)) * g.spacingM[a]);
          }
          const minus = [...ijk];
          minus[normal]--;
          const expectedMinus = minus[normal] < 0 ? null : g.cellIndex(...minus);
          const expectedPlus = ijk[normal] === g.shape[normal] ? null : g.cellIndex(...ijk);
          assert.equal(f.minusCell, expectedMinus);
          assert.equal(f.plusCell, expectedPlus);
          for (const neighbour of [f.minusCell, f.plusCell]) {
            if (neighbour !== null) incidence[neighbour]++;
          }
          if (f.minusCell === null || f.plusCell === null) {
            assert.notEqual(f.minusCell, f.plusCell);
            assert.equal(f.boundary, "sealed");
            boundaries++;
            area += f.areaM2;
          } else {
            assert.equal(f.boundary, "interior");
            interior++;
            const cm = g.cellCenterM(f.minusCell);
            const cp = g.cellCenterM(f.plusCell);
            for (let a = 0; a < 3; a++) {
              near(cp[a] - cm[a], a === normal ? g.spacingM[a] : 0);
            }
          }
        }
      }
    }
  }
  assert.equal(boundaries, 1510);
  assert.equal(interior, 10945);
  near(area, 60.4, 1e-9);
  assert.ok(incidence.every((n) => n === 6));
});

test("nondividing requested spacing preserves dimensions and displaced origin", () => {
  const building = {
    schemaVersion: 1,
    id: "displaced-room",
    heightM: 2.6,
    rooms: [{ id: "room", xM: -3.2, yM: 1.5, widthM: 4, depthM: 3 }],
    openings: [],
  };
  const scenario = {
    ...sealed.scenario,
    buildingId: building.id,
    buildingKey: scenarioBuildingKey(building),
    roomTemperatures: [{ roomId: "room", temperatureK: 293.15 }],
    openingStates: [],
    mesh: { cellSizeM: 0.7 },
  };
  const g = createSealedMacGrid(building, scenario);
  assert.deepEqual(g.originM, [-3.2, 1.5, 0]);
  assert.deepEqual(g.shape, [6, 5, 4]);
  for (let a = 0; a < 3; a++) {
    near(g.spacingM[a] * g.shape[a], g.lengthsM[a]);
    assert.ok(g.spacingM[a] <= 0.7);
  }
  near(g.cellCount * g.cellVolumeM3, 31.2);
  const first = g.cellCenterM(0);
  const last = g.cellCenterM(g.cellCount - 1);
  for (let a = 0; a < 3; a++) {
    near(first[a] - g.spacingM[a] / 2, g.originM[a]);
    near(last[a] + g.spacingM[a] / 2, g.originM[a] + g.lengthsM[a]);
  }
});

test("one cell has six distinct sealed faces and no interior neighbours", () => {
  const g = grid(10);
  assert.deepEqual(g.shape, [1, 1, 1]);
  assert.equal(g.cellCount, 1);
  assert.equal(g.totalFaceCount, 6);
  near(g.cellVolumeM3, 31.2);
  for (const axis of axes) {
    const low = g.faceInfo(axis, 0);
    const high = g.faceInfo(axis, 1);
    assert.deepEqual([low.minusCell, low.plusCell], [null, 0]);
    assert.deepEqual([high.minusCell, high.plusCell], [0, null]);
    assert.equal(low.boundary, "sealed");
    assert.equal(high.boundary, "sealed");
  }
});

test("grid and returned topology are immutable and deterministic", () => {
  const a = grid();
  const b = grid();
  assert.deepEqual(a.shape, b.shape);
  assert.deepEqual(a.faceInfo("z", 300), b.faceInfo("z", 300));
  for (const value of [
    a,
    a.shape,
    a.originM,
    a.lengthsM,
    a.spacingM,
    a.faceCounts,
    a.faceAreasM2,
    a.faceShapes,
    a.faceShapes.x,
    a.cellCoordinates(0),
    a.cellCenterM(0),
    a.faceInfo("x", 0),
    a.faceInfo("x", 0).centerM,
  ]) {
    assert.ok(Object.isFrozen(value));
  }
});

test("invalid references, unsupported geometry, openings and resource requests fail", () => {
  const kitchen = getTemplate("kitchen-v1");
  const two = getTemplate("two-rooms-v1");
  assert.throws(() => createSealedMacGrid(kitchen.building, kitchen.scenario), /closed/);
  assert.throws(() => createSealedMacGrid(two.building, two.scenario), /one rectangular room/);
  assert.throws(() => createSealedMacGrid(sealed.building, kitchen.scenario), /different building/);
  for (const h of [0, -1, NaN, Infinity, Number.MIN_VALUE, 0.00001, 0.001]) {
    assert.throws(() => grid(h));
  }
});

test("invalid cell and face indices fail instead of aliasing another cell", () => {
  const g = grid();
  for (const i of [-1, 0.5, NaN, Infinity, g.cellCount]) {
    assert.throws(() => g.cellCoordinates(i));
    assert.throws(() => g.cellCenterM(i));
  }
  assert.throws(() => g.cellIndex(g.shape[0], 0, 0));
  assert.throws(() => g.cellIndex(0, g.shape[1], 0));
  assert.throws(() => g.cellIndex(0, 0, g.shape[2]));
  for (const axis of axes) {
    assert.throws(() => g.faceIndex(axis, -1, 0, 0));
    assert.throws(() => g.faceIndex(axis, g.faceShapes[axis][0], 0, 0));
    assert.throws(() => g.faceInfo(axis, g.faceCounts[axis]));
  }
  assert.throws(() => g.faceIndex("bad", 0, 0, 0));
  assert.throws(() => g.faceInfo("bad", 0));
});
