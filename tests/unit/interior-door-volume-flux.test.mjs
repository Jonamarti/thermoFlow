import test from "node:test";
import assert from "node:assert/strict";
import { scenarioBuildingKey } from "../../dist/packages/domain/src/index.js";
import { createFixedInteriorDoorTopology } from "../../dist/packages/mesh/src/index.js";
import {
  accumulateInteriorDoorVolumeFlux,
  sampleInteriorDoorPressureGradient,
} from "../../dist/packages/physics/src/index.js";

function fixture(active = ["ab", "bc"]) {
  const opening = (id, wallId) => ({
    id,
    wallId,
    kind: "door",
    offsetM: 0,
    widthM: 1,
    sillM: 0,
    heightM: 1,
    operation: "hinged",
    hinge: "start",
    swing: "positive",
    shutter: false,
  });
  const building = {
    schemaVersion: 1,
    id: "signed-door-chain",
    heightM: 1,
    rooms: [
      ["a", -1],
      ["b", 0],
      ["c", 1],
      ["disjoint", 4],
    ].map(([id, xM]) => ({ id, xM, yM: 0, widthM: 1, depthM: 1 })),
    openings: [opening("ab", "x:0:0:1000"), opening("bc", "x:1000:0:1000")],
  };
  const scenario = {
    schemaVersion: 1,
    buildingId: building.id,
    buildingKey: scenarioBuildingKey(building),
    roomTemperatures: building.rooms.map((r) => ({ roomId: r.id, temperatureK: 300 })),
    exteriorTemperatureK: 300,
    openingStates: building.openings.map(({ id }) => ({
      openingId: id,
      mode: active.includes(id) ? "hinged" : "closed",
      angleRad: active.includes(id) ? Math.PI / 2 : 0,
      shutter: null,
    })),
    mesh: { cellSizeM: 0.5 },
    time: { durationS: 1, maxStepS: 0.1 },
  };
  return createFixedInteriorDoorTopology(building, scenario);
}

const field = (openingId, ...values) => ({ openingId, valuesMps: Float64Array.from(values) });
const signed = [2, -1, 0, 3];

test("one oriented flux contributes opposite signs to two local cells and keeps gross counterflow", () => {
  const geometry = fixture();
  const first = field("ab", ...signed),
    second = field("bc", ...signed);
  const a = accumulateInteriorDoorVolumeFlux(geometry, [second, first]);
  assert.deepEqual(a, accumulateInteriorDoorVolumeFlux(geometry, [first, second]));
  assert.deepEqual(
    a.openings.map((r) => [
      r.openingId,
      r.lowToHighM3PerS,
      r.highToLowM3PerS,
      r.netLowToHighM3PerS,
    ]),
    [
      ["ab", 1.25, 0.25, 1],
      ["bc", 1.25, 0.25, 1],
    ],
  );
  assert.deepEqual(
    a.rooms.map((r) => r.signedOutwardM3PerS),
    [1, 0, -1, 0],
  );
  assert.deepEqual(
    a.rooms.map((r) => [...r.outwardM3PerSByCell]),
    [
      [0, 0.5, 0, -0.25, 0, 0, 0, 0.75],
      [-0.5, 0.5, 0.25, -0.25, 0, 0, -0.75, 0.75],
      [-0.5, 0, 0.25, 0, 0, 0, -0.75, 0],
      [0, 0, 0, 0, 0, 0, 0, 0],
    ],
  );
  assert.deepEqual(
    a.rooms.map((r) => [r.incomingM3PerS, r.outgoingM3PerS]),
    [
      [0.25, 1.25],
      [1.5, 1.5],
      [1.25, 0.25],
      [0, 0],
    ],
  );
  assert.deepEqual(a.components, [
    { roomIds: ["a", "b", "c"], netOutwardM3PerS: 0 },
    { roomIds: ["disjoint"], netOutwardM3PerS: 0 },
  ]);
  assert.deepEqual([...first.valuesMps], signed);
  assert.notStrictEqual(
    a.rooms[0].outwardM3PerSByCell,
    accumulateInteriorDoorVolumeFlux(geometry, [second, first]).rooms[0].outwardM3PerSByCell,
  );
});

test("reversing orientations reverses the cell fluxes and exchanges gross directions", () => {
  const g = fixture();
  const positive = accumulateInteriorDoorVolumeFlux(g, [
    field("ab", ...signed),
    field("bc", ...signed),
  ]);
  const negated = signed.map((x) => -x);
  const negative = accumulateInteriorDoorVolumeFlux(g, [
    field("ab", ...negated),
    field("bc", ...negated),
  ]);
  const reverse = (x) => (x === 0 ? 0 : -x);
  for (let i = 0; i < positive.rooms.length; i++) {
    assert.deepEqual(
      [...negative.rooms[i].outwardM3PerSByCell],
      [...positive.rooms[i].outwardM3PerSByCell].map(reverse),
    );
  }
  assert.deepEqual(
    negative.openings.map((x) => [x.lowToHighM3PerS, x.highToLowM3PerS]),
    [
      [0.25, 1.25],
      [0.25, 1.25],
    ],
  );
  assert(negative.components.every((x) => x.netOutwardM3PerS === 0));
});

test("closed doors or zero velocity mean no exchange; reject ambiguous ownership and invalid inputs", () => {
  const ones = field("ab", 1, 1, 1, 1),
    zeros = field("ab", 0, 0, 0, 0);
  const noDoors = fixture([]),
    one = fixture(["ab"]);
  for (const [g, f] of [
    [noDoors, []],
    [one, [zeros]],
  ]) {
    const r = accumulateInteriorDoorVolumeFlux(g, f);
    assert(r.rooms.every((room) => room.outwardM3PerSByCell.every((x) => x === 0)));
    assert(r.components.every((c) => c.netOutwardM3PerS === 0));
  }
  assert.throws(() => accumulateInteriorDoorVolumeFlux(noDoors, [ones]), /ownership/);
  assert.throws(() => accumulateInteriorDoorVolumeFlux(one, []), /Missing/);
  assert.throws(() => accumulateInteriorDoorVolumeFlux(one, [ones, ones]), /ownership/);
  assert.throws(() => accumulateInteriorDoorVolumeFlux(one, [field("ab", 1)]), /length/);
  assert.throws(
    () => accumulateInteriorDoorVolumeFlux(one, [field("ab", 1, 2, 3, NaN)]),
    /Nonfinite/,
  );
  assert.throws(
    () => accumulateInteriorDoorVolumeFlux(one, [field("ab", 1, 2, 3, Infinity)]),
    /Nonfinite/,
  );
  assert.deepEqual([...ones.valuesMps], [1, 1, 1, 1]);
});

const pressure = (roomId, values) => ({ roomId, valuesPa: Float64Array.from(values) });

test("shared face has an independently known pressure-gradient sign and cell pairing", () => {
  const g = fixture(["ab"]);
  const a = pressure("a", [10, 2, 10, 3, 10, 4, 10, 5]);
  const b = pressure("b", [3, 10, 1, 10, 4, 10, 9, 10]);
  const unused = [pressure("c", Array(8).fill(-7)), pressure("disjoint", Array(8).fill(20))];
  const fields = [b, ...unused, a];
  const before = structuredClone(fields);
  const x = sampleInteriorDoorPressureGradient(g, fields);
  assert.deepEqual([...x[0].normalPaPerM], [2, -4, 0, 8]);
  assert.equal(x[0].openingId, "ab");
  assert.deepEqual(fields, before);
  assert.deepEqual(x, sampleInteriorDoorPressureGradient(g, fields.toReversed()));
  assert.notStrictEqual(
    x[0].normalPaPerM,
    sampleInteriorDoorPressureGradient(g, fields)[0].normalPaPerM,
  );
  assert.deepEqual(sampleInteriorDoorPressureGradient(fixture([]), fields), []);
});

test("shared door operators are negative adjoints in volume-weighted pressure work", () => {
  const g = fixture();
  const ids = ["a", "b", "c", "disjoint"];
  const fields = ids.map((id, i) =>
    pressure(
      id,
      Array.from({ length: 8 }, (_, j) => i - (j * j) / 2),
    ),
  );
  const u = [field("ab", 2, -1, 0, 3), field("bc", -3, 1, 2, -2)];
  const vCellM3 = g.cellSizeM ** 3;
  const grad = sampleInteriorDoorPressureGradient(g, fields);
  const flux = accumulateInteriorDoorVolumeFlux(g, u);
  const cellWorkW = flux.rooms.reduce(
    (work, r, i) =>
      work +
      r.outwardM3PerSByCell.reduce(
        (sum, q, j) => sum + vCellM3 * fields[i].valuesPa[j] * (q / vCellM3),
        0,
      ),
    0,
  );
  const faceWorkW = grad.reduce(
    (work, r, i) =>
      work +
      r.normalPaPerM.reduce(
        (sum, dpdx, f) =>
          sum + g.interfaceAt(r.openingId, f).areaM2 * g.cellSizeM * u[i].valuesMps[f] * dpdx,
        0,
      ),
    0,
  );
  assert.notEqual(cellWorkW, 0);
  assert.equal(cellWorkW, -faceWorkW);
  assert.equal(cellWorkW, -4.25);
  const offset = fields.map(({ roomId, valuesPa }) =>
    pressure(
      roomId,
      valuesPa.map((p) => p + (roomId === "disjoint" ? -400 : 100)),
    ),
  );
  assert.deepEqual(sampleInteriorDoorPressureGradient(g, offset), grad);
  const constant = ids.map((id) => pressure(id, Array(8).fill(id === "disjoint" ? 11 : 300)));
  assert(
    sampleInteriorDoorPressureGradient(g, constant).every((r) =>
      r.normalPaPerM.every((x) => x === 0),
    ),
  );
});

test("door gradients reject incomplete, duplicate, or non-finite room fields", () => {
  const g = fixture();
  const ids = ["a", "b", "c", "disjoint"];
  const p = ids.map((id) => pressure(id, Array(8).fill(0)));
  const sample = (f) => sampleInteriorDoorPressureGradient(g, f);
  assert.throws(() => sample(p.slice(1)), /Missing/);
  assert.throws(() => sample([p[0], ...p]), /ownership/);
  for (const invalid of [
    pressure("unknown", Array(8).fill(0)),
    pressure("a", [0]),
    pressure("a", [0, 0, 0, 0, 0, 0, 0, NaN]),
  ])
    assert.throws(() => sample([invalid, ...p.slice(1)]), /length|Nonfinite/);
  const huge = [
    pressure("a", Array(8).fill(-Number.MAX_VALUE)),
    pressure("b", Array(8).fill(Number.MAX_VALUE)),
    ...p.slice(2),
  ];
  assert.throws(() => sample(huge), /Nonfinite/);
});
