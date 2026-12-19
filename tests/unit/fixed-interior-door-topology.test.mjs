import test from "node:test";
import assert from "node:assert/strict";
import { scenarioBuildingKey } from "../../dist/packages/domain/src/index.js";
import {
  createFixedInteriorDoorTopology,
  createFixedMultiApertureMacGrid,
  createSealedMacGrid,
} from "../../dist/packages/mesh/src/index.js";

const room = (id, xM, yM, widthM, depthM) => ({ id, xM, yM, widthM, depthM });
const door = (id, wallId, offsetM, widthM = 1) => ({
  id,
  wallId,
  kind: "door",
  offsetM,
  widthM,
  sillM: 0,
  heightM: 1.5,
  operation: "hinged",
  hinge: "start",
  swing: "positive",
  shutter: false,
});
const a = room("a", -2, 0, 2, 3);
const b = room("b", 0, 1, 2, 2);
const c = room("c", -2, 3, 2, 1);
const d = room("d", 6, 0, 1, 1);
const east = door("east", "x:0:1000:3000", 0.5);
const eastEdge = door("east-edge", "x:0:1000:3000", 1.5, 0.5);
const north = door("north", "y:3000:-2000:0", 0.5);
const external = door("outside", "x:-2000:0:3000", 0.5);
const plan = (rooms, openings) => ({
  schemaVersion: 1,
  id: "interior-pairing",
  heightM: 2,
  rooms,
  openings,
});
function scenario(building, active, h = 0.5, angle = Math.PI / 2) {
  return {
    schemaVersion: 1,
    buildingId: building.id,
    buildingKey: scenarioBuildingKey(building),
    roomTemperatures: building.rooms.map((r) => ({ roomId: r.id, temperatureK: 300 })),
    exteriorTemperatureK: 300,
    openingStates: building.openings.map(({ id }) => ({
      openingId: id,
      mode: active.includes(id) ? "hinged" : "closed",
      angleRad: active.includes(id) ? angle : 0,
      shutter: null,
    })),
    mesh: { cellSizeM: h },
    time: { durationS: 1, maxStepS: 0.1 },
  };
}

test("aligned interior door enumerates one oriented shared face with two local cells", () => {
  const bld = plan([b, a], [east]);
  const g = createFixedInteriorDoorTopology(bld, scenario(bld, ["east"]));
  assert.deepEqual(g.components, [["a", "b"]]);
  assert.equal(g.cellCount, 96 + 64);
  assert.equal(g.doors[0].areaM2, 1.5);
  assert.deepEqual(g.interfaceAt("east", 0), {
    centerM: [0, 1.75, 0.25],
    areaM2: 0.25,
    minusCellIndex: 15,
    plusCellIndex: 4,
  });
  assert.deepEqual(g.interfaceAt("east", 5), {
    centerM: [0, 2.25, 1.25],
    areaM2: 0.25,
    minusCellIndex: 67,
    plusCellIndex: 40,
  });
  assert.throws(() => g.interfaceAt("east", 6), RangeError);
  assert.throws(() => g.interfaceAt("east", -1), RangeError);
  assert.throws(() => g.interfaceAt("east", 0.5), RangeError);
  assert.throws(() => g.interfaceAt("unlisted", 0), RangeError);
  assert(
    Object.isFrozen(g.rooms[0].shape) &&
      Object.isFrozen(g.doors[0]) &&
      Object.isFrozen(g.components[0]),
  );
});

test("touching doors remain distinct and only explicit doors join components", () => {
  const bld = plan([d, c, a, b], [north, eastEdge, east]);
  const open = createFixedInteriorDoorTopology(bld, scenario(bld, ["north", "east", "east-edge"]));
  assert.deepEqual(open.components, [["a", "b", "c"], ["d"]]);
  assert.deepEqual(
    open.doors.map((x) => [x.openingId, x.axis]),
    [
      ["east", "x"],
      ["east-edge", "x"],
      ["north", "y"],
    ],
  );
  const centers = open.doors.flatMap((x) =>
    Array.from({ length: x.tangentCount * x.heightCount }, (_, i) =>
      open.interfaceAt(x.openingId, i).centerM.join(","),
    ),
  );
  assert.equal(new Set(centers).size, centers.length);
  assert.deepEqual(open.interfaceAt("north", 0), {
    centerM: [-1.25, 3, 0.25],
    areaM2: 0.25,
    minusCellIndex: 21,
    plusCellIndex: 1,
  });
  const partlyClosed = createFixedInteriorDoorTopology(bld, scenario(bld, ["east"]));
  assert.deepEqual(partlyClosed.components, [["a", "b"], ["c"], ["d"]]);
  const closed = createFixedInteriorDoorTopology(bld, scenario(bld, []));
  assert.deepEqual(closed.components, [["a"], ["b"], ["c"], ["d"]]);
  assert.deepEqual(closed.doors, []);
  assert.equal(closed.cellCount, open.cellCount);
  const rearranged = plan([a, b, c, d], [east, eastEdge, north]),
    again = createFixedInteriorDoorTopology(
      rearranged,
      scenario(rearranged, ["east-edge", "east", "north"]),
    );
  assert.deepEqual(again.rooms, open.rooms);
  assert.deepEqual(again.doors, open.doors);
  assert.deepEqual(again.components, open.components);
});

test("fail closed on uneven resolution, partial angle and running exterior openings", () => {
  const bld = plan([a, b], [east, external]);
  assert.throws(
    () => createFixedInteriorDoorTopology(bld, scenario(bld, ["outside"])),
    /interior doors/,
  );
  assert.throws(
    () => createFixedInteriorDoorTopology(bld, scenario(bld, ["east"], 0.5, Math.PI / 4)),
    /interior doors/,
  );
  assert.throws(
    () => createFixedInteriorDoorTopology(bld, scenario(bld, ["east"], 0.3)),
    /alignment/,
  );
  assert.throws(
    () => createFixedInteriorDoorTopology(bld, scenario(bld, ["east"], 0.5005)),
    /whole-mm/,
  );
  const borderline = plan([a, b], [door("unaligned", east.wallId, 0.4)]);
  assert.throws(
    () => createFixedInteriorDoorTopology(borderline, scenario(borderline, ["unaligned"])),
    /alignment/,
  );
  assert.throws(() => createSealedMacGrid(bld, scenario(bld, [])), /one room|one rectangular room/);
  assert.throws(
    () => createFixedMultiApertureMacGrid(bld, scenario(bld, ["east"])),
    /one rectangular room/,
  );
});
