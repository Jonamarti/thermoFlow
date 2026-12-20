import test from "node:test";
import assert from "node:assert/strict";
import { scenarioBuildingKey } from "../../dist/packages/domain/src/index.js";
import {
  createFixedInteriorCellGraph,
  createFixedInteriorDoorTopology,
} from "../../dist/packages/mesh/src/index.js";
import {
  accumulateInteriorDoorVolumeFlux,
  solveClosedInteriorCellPressure,
  projectClosedInteriorFaceRatesReference,
  projectClosedInteriorMacVelocitiesReference,
  sampleInteriorDoorPressureGradient,
} from "../../dist/packages/physics/src/index.js";

function fixture(active = ["ab", "bc"], cellSizeM = 0.5) {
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
    mesh: { cellSizeM },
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

test("manufactured constant-density pressure correction cancels a real shared-cell door chain", () => {
  const g = fixture(["ab", "bc"], 1);
  // One cell per room. AB and BC share B's one cell, not a room average.
  assert.equal(g.interfaceAt("ab", 0).plusCellIndex, g.interfaceAt("bc", 0).minusCellIndex);
  const u = [field("ab", 2), field("bc", -1)];
  const dt = 0.25,
    rho = 1.25;
  const before = accumulateInteriorDoorVolumeFlux(g, u);
  assert.deepEqual(
    before.rooms.map((r) => [...r.outwardM3PerSByCell]),
    [[2], [-3], [1], [0]],
  );
  const p = [
    pressure("a", [0]),
    pressure("b", [10]),
    pressure("c", [5]),
    pressure("disjoint", [0]),
  ];
  const grad = sampleInteriorDoorPressureGradient(g, p);
  assert.deepEqual(
    grad.map((r) => [...r.normalPaPerM]),
    [[10], [-5]],
  );
  const corrected = grad.map((r, i) =>
    field(r.openingId, u[i].valuesMps[0] - (dt / rho) * r.normalPaPerM[0]),
  );
  const after = accumulateInteriorDoorVolumeFlux(g, corrected);
  assert(after.rooms.every((r) => r.outwardM3PerSByCell.every((q) => q === 0)));
  const energy = (us) =>
    us.reduce(
      (sum, r) =>
        sum + 0.5 * rho * g.cellSizeM * g.interfaceAt(r.openingId, 0).areaM2 * r.valuesMps[0] ** 2,
      0,
    );
  assert.equal(energy(u), 3.125);
  assert.equal(energy(corrected), 0);
});

test("room-net zero is not cell conservation: isolated face pairs need independent pressures", () => {
  const g = fixture();
  const u = [field("ab", 2, -1, 0, 3), field("bc", -3, 1, 2, -2)];
  // Subtracting one room-pair mean can zero each opening's aggregate
  // but cannot cancel counterflow in four separate pairs of local cells.
  const roomOnly = u.map(({ openingId, valuesMps }) => {
    const mean = valuesMps.reduce((a, b) => a + b, 0) / valuesMps.length;
    return field(openingId, ...valuesMps.map((x) => x - mean));
  });
  const falseRest = accumulateInteriorDoorVolumeFlux(g, roomOnly);
  assert(falseRest.rooms.every((r) => r.signedOutwardM3PerS === 0));
  assert.equal(
    Math.max(...falseRest.rooms.flatMap((r) => [...r.outwardM3PerSByCell].map(Math.abs))),
    0.625,
  );
  // With only door edges there are eight disjoint two-cell pairs, despite
  // a connected room graph A-B-C. Define analytic pressure for each edge,
  // p_plus-p_minus = h u*/(dt/rho), with no fictitious interior coupling.
  const h = g.cellSizeM,
    dt = 0.25,
    rho = 1.25,
    cellFields = new Map(g.rooms.map((r) => [r.id, new Float64Array(r.cellCount)]));
  const touched = new Set();
  for (const { openingId, valuesMps } of u) {
    const door = g.doors.find((d) => d.openingId === openingId);
    for (const [ordinal, x] of valuesMps.entries()) {
      const f = g.interfaceAt(openingId, ordinal);
      for (const key of [
        door.minusRoomId + ":" + f.minusCellIndex,
        door.plusRoomId + ":" + f.plusCellIndex,
      ]) {
        assert.equal(touched.has(key), false);
        touched.add(key);
      }
      cellFields.get(door.plusRoomId)[f.plusCellIndex] = (h * x) / (dt / rho);
    }
  }
  assert.equal(touched.size, 16);
  assert.equal(g.rooms.reduce((n, r) => n + r.cellCount, 0) - touched.size, 16);
  const grad = sampleInteriorDoorPressureGradient(
    g,
    [...cellFields].map(([roomId, valuesPa]) => ({ roomId, valuesPa })),
  );
  const corrected = grad.map((r, i) =>
    field(r.openingId, ...r.normalPaPerM.map((g, j) => u[i].valuesMps[j] - (dt / rho) * g)),
  );
  const final = accumulateInteriorDoorVolumeFlux(g, corrected);
  assert(final.rooms.every((r) => r.outwardM3PerSByCell.every((x) => x === 0)));
});

test("internal cell edges connect a rectangular room without wrapping or doubling faces", () => {
  const mesh = createFixedInteriorCellGraph(fixture([]));
  assert.equal(mesh.cellCount, 32);
  assert.equal(mesh.cellVolumeM3, 0.125);
  assert.equal(mesh.faceAreaM2, 0.25);
  assert.equal(mesh.centerDistanceM, 0.5);
  assert.deepEqual(
    mesh.rooms.map((r) => [r.roomId, r.offset, r.cellCount]),
    [
      ["a", 0, 8],
      ["b", 8, 8],
      ["c", 16, 8],
      ["disjoint", 24, 8],
    ],
  );
  const ref = {
    x: [
      [0, 1],
      [2, 3],
      [4, 5],
      [6, 7],
    ],
    y: [
      [0, 2],
      [1, 3],
      [4, 6],
      [5, 7],
    ],
    z: [
      [0, 4],
      [1, 5],
      [2, 6],
      [3, 7],
    ],
  };
  const edges = [...mesh.edges()];
  assert.equal(edges.length, 48);
  for (const room of mesh.rooms) {
    for (const axis of ["x", "y", "z"]) {
      assert.deepEqual(
        edges
          .filter(
            (e) => e.axis === axis && e.minusCell >= room.offset && e.minusCell < room.offset + 8,
          )
          .map((e) => [e.minusCell - room.offset, e.plusCell - room.offset]),
        ref[axis],
      );
    }
  }
  assert(edges.every((e) => e.openingId === null));
  assert.deepEqual(edges, [...mesh.edges()]);
});

test("cell components merge only across real open door faces", () => {
  for (const [active, expected] of [
    [[], [8, 8, 8, 8]],
    [["ab"], [16, 8, 8]],
    [
      ["ab", "bc"],
      [24, 8],
    ],
  ]) {
    const mesh = createFixedInteriorCellGraph(fixture(active));
    const neighbors = Array.from({ length: mesh.cellCount }, () => []);
    const faces = new Set();
    const byOpening = new Map();
    for (const e of mesh.edges()) {
      const key = [Math.min(e.minusCell, e.plusCell), Math.max(e.minusCell, e.plusCell)].join(":");
      assert(!faces.has(key));
      faces.add(key);
      neighbors[e.minusCell].push(e.plusCell);
      neighbors[e.plusCell].push(e.minusCell);
      if (e.openingId)
        (byOpening.get(e.openingId) ?? byOpening.set(e.openingId, []).get(e.openingId)).push([
          e.minusCell,
          e.plusCell,
        ]);
    }
    const seen = new Set(),
      sizes = [];
    for (let i = 0; i < neighbors.length; i++) {
      if (seen.has(i)) continue;
      const queue = [i];
      seen.add(i);
      for (const here of queue)
        for (const peer of neighbors[here]) {
          if (!seen.has(peer)) {
            seen.add(peer);
            queue.push(peer);
          }
        }
      sizes.push(queue.length);
    }
    assert.deepEqual(sizes, expected);
    assert.deepEqual(
      sizes.map((n) => n * mesh.cellVolumeM3),
      expected.map((n) => n / 8),
    );
    assert.equal(faces.size, 48 + 4 * active.length);
    assert.deepEqual([...byOpening.keys()], active);
    if (active.includes("ab"))
      assert.deepEqual(byOpening.get("ab"), [
        [1, 8],
        [3, 10],
        [5, 12],
        [7, 14],
      ]);
    if (active.includes("bc"))
      assert.deepEqual(byOpening.get("bc"), [
        [9, 16],
        [11, 18],
        [13, 20],
        [15, 22],
      ]);
  }
  const graph = createFixedInteriorCellGraph(fixture(["ab", "bc"], 1));
  assert.deepEqual(
    [...graph.edges()].map((e) => [e.minusCell, e.plusCell, e.openingId]),
    [
      [0, 1, "ab"],
      [1, 2, "bc"],
    ],
  );
});
test("full cell graph transports the manufactured pressure residual across interior and door faces", () => {
  const mesh = createFixedInteriorCellGraph(fixture());
  const h = mesh.centerDistanceM,
    dt = 0.25,
    rho = 1.25;
  const g = ((dt / rho) * mesh.faceAreaM2) / h;
  const p = Float64Array.from({ length: mesh.cellCount }, (_, i) =>
    i >= 24 ? 500 : 5 * (2 * Math.floor(i / 8) + (i % 2)),
  );
  const response = (field) => {
    const outward = new Float64Array(mesh.cellCount);
    let workW = 0;
    for (const { minusCell, plusCell } of mesh.edges()) {
      const dp = field[minusCell] - field[plusCell],
        q = g * dp;
      outward[minusCell] += q;
      outward[plusCell] -= q;
      workW += dp * q;
    }
    return { outward, workW };
  };
  const expected = [
    -0.5,
    0,
    -0.5,
    0,
    -0.5,
    0,
    -0.5,
    0,
    ...Array(8).fill(0),
    0,
    0.5,
    0,
    0.5,
    0,
    0.5,
    0,
    0.5,
    ...Array(8).fill(0),
  ];
  const result = response(p);
  assert.deepEqual([...result.outward], expected);
  assert.equal(result.workW, 50);
  assert.equal(
    [...p].reduce((n, x, i) => n + x * result.outward[i], 0),
    50,
  );
  assert.deepEqual(result, response(p.map((x, i) => x + (i >= 24 ? -777 : 63))));
  const q = Float64Array.from(p, (_, i) => ((i * i) % 17) - 6);
  assert.ok(
    Math.abs(
      [...p].reduce((n, x, i) => n + x * response(q).outward[i], 0) -
        [...q].reduce((n, x, i) => n + x * result.outward[i], 0),
    ) < 1e-12,
  );
  const corrected = new Float64Array(mesh.cellCount);
  let edgeMax = 0;
  for (const e of mesh.edges()) {
    const provisional = e.axis === "x" && e.minusCell < 24 ? 2 : 0;
    const u = provisional + ((dt / rho) * (p[e.minusCell] - p[e.plusCell])) / h;
    edgeMax = Math.max(edgeMax, Math.abs(u));
    corrected[e.minusCell] += mesh.faceAreaM2 * u;
    corrected[e.plusCell] -= mesh.faceAreaM2 * u;
  }
  assert.equal(edgeMax, 0);
  assert.ok(corrected.every((x) => x === 0));
  const disconnected = createFixedInteriorCellGraph(fixture(["ab"]));
  const raw = new Float64Array(mesh.cellCount);
  for (const { minusCell, plusCell } of disconnected.edges()) {
    const q = g * (p[minusCell] - p[plusCell]);
    raw[minusCell] += q;
    raw[plusCell] -= q;
  }
  for (const [a, b] of [
    [0, 16],
    [16, 24],
    [24, 32],
  ])
    assert.equal(
      raw.slice(a, b).reduce((s, x) => s + x, 0),
      0,
    );
  assert.equal(raw[9], 0.5);
  assert.equal(raw[16], -0.5);
});

test("bounded reference solves actual cell pressure and rejects stranded component sources", () => {
  const mesh = createFixedInteriorCellGraph(fixture());
  const source = Float64Array.from({ length: mesh.cellCount }, (_, i) =>
    i < 8 && i % 2 === 0 ? -0.5 : i >= 16 && i < 24 && i % 2 === 1 ? 0.5 : 0,
  );
  const dt = 0.25,
    density = 1.25;
  const r = solveClosedInteriorCellPressure(mesh, source, dt, density);
  assert.deepEqual(
    r.components.map(({ referenceCell, cellCount }) => [referenceCell, cellCount]),
    [
      [0, 24],
      [24, 8],
    ],
  );
  assert.ok(r.components.every((c) => c.maxResidualM3PerS <= c.toleranceM3PerS));
  for (const [i, p] of r.pressurePa.entries()) {
    const exact = i >= 24 ? 0 : 5 * (2 * Math.floor(i / 8) + (i % 2));
    assert.ok(Math.abs(p - exact) < 1e-11);
  }
  const g = ((dt / density) * mesh.faceAreaM2) / mesh.centerDistanceM;
  for (const { axis, minusCell, plusCell } of mesh.edges()) {
    const provisional = axis === "x" && minusCell < 24 ? 0.5 : 0;
    assert.ok(
      Math.abs(provisional + g * (r.pressurePa[minusCell] - r.pressurePa[plusCell])) < 1e-12,
    );
  }
  const disconnected = createFixedInteriorCellGraph(fixture(["ab"]));
  assert.throws(
    () => solveClosedInteriorCellPressure(disconnected, source, dt, density),
    /Unbalanced closed cell/,
  );
  assert.throws(() => solveClosedInteriorCellPressure(mesh, source, 0, density), /positive finite/);
  assert.throws(() => solveClosedInteriorCellPressure(mesh, source, dt, NaN), /positive finite/);
  assert.throws(
    () => solveClosedInteriorCellPressure(mesh, new Float64Array(31), dt, density),
    /source per cell/,
  );
  const tooLarge = createFixedInteriorCellGraph(fixture(["ab"], 0.25));
  assert.throws(
    () =>
      solveClosedInteriorCellPressure(tooLarge, new Float64Array(tooLarge.cellCount), dt, density),
    /32 cells/,
  );
});

test("cell reference preserves exact isolated rest and fails on unrepresentable g", () => {
  const mesh = createFixedInteriorCellGraph(fixture(["ab"], 1));
  const idle = new Float64Array(mesh.cellCount);
  const rest = solveClosedInteriorCellPressure(mesh, idle, 0.25, 1.25);
  assert.deepEqual(rest.pressurePa, idle);
  assert.deepEqual(rest.outwardM3PerS, idle);
  assert.deepEqual(
    rest.components.map((e) => e.referenceCell),
    [0, 2, 3],
  );
  const tiny = Float64Array.of(-1e-201, 1e-201, 0, 0);
  const small = solveClosedInteriorCellPressure(mesh, tiny, 0.25, 1.25);
  assert.ok(Math.abs(small.pressurePa[1] / 5e-201 - 1) < 1e-12);
  assert.throws(
    () => solveClosedInteriorCellPressure(mesh, tiny, Number.MAX_VALUE, Number.MIN_VALUE),
    /conductance/,
  );
  assert.throws(
    () => solveClosedInteriorCellPressure(mesh, Float64Array.of(0, 0, 1, 0), 0.25, 1.25),
    /component: 2/,
  );
});

test("the reconstructed face balance uses each disconnected component's own scale", () => {
  const mesh = createFixedInteriorCellGraph(fixture([]));
  const edges = [...mesh.edges()];
  const u = Float64Array.from(edges, ({ minusCell, plusCell }) =>
    minusCell < 8
      ? (plusCell - minusCell) * 1e30
      : minusCell < 16
        ? (plusCell - minusCell) * 1e-30
        : 0,
  );
  const original = u.slice(),
    projected = projectClosedInteriorFaceRatesReference(mesh, u, 0.25, 1.25);
  assert.deepEqual(u, original);
  assert.deepEqual(
    projected.components.map((c) => c.referenceCell),
    [0, 8, 16, 24],
  );
  assert.ok(projected.correctedToleranceM3PerS[0] > 1e15);
  assert.ok(
    projected.correctedToleranceM3PerS[8] > 0 && projected.correctedToleranceM3PerS[8] < 1e-41,
  );
  assert.ok(projected.correctedToleranceM3PerS.slice(16).every((v) => v === 0));
  assert.ok(
    projected.correctedOutwardM3PerS.every(
      (v, i) => Math.abs(v) <= projected.correctedToleranceM3PerS[i],
    ),
  );
  assert.ok(projected.correctedM3PerS.every((v, i) => Math.abs(v) <= Math.abs(u[i]) * 1e-12));
  assert.throws(
    () => projectClosedInteriorFaceRatesReference(mesh, u.slice(1), 0.25, 1.25),
    /real oriented edge/,
  );
  const bad = u.slice();
  bad[0] = NaN;
  assert.throws(
    () => projectClosedInteriorFaceRatesReference(mesh, bad, 0.25, 1.25),
    /real oriented edge/,
  );
});

test("MAC address owners are unique; partial x and y doors alias their two boundary slots", () => {
  const opening = (id, wallId) => ({
    id,
    wallId,
    kind: "door",
    offsetM: 0.5,
    widthM: 0.5,
    sillM: 0,
    heightM: id === "ab" ? 1 : 0.5,
    operation: "hinged",
    hinge: "start",
    swing: "positive",
    shutter: false,
  });
  const building = {
    schemaVersion: 1,
    id: "mac-address-test",
    heightM: 1,
    rooms: [
      { id: "a", xM: 0, yM: 0, widthM: 1, depthM: 1 },
      { id: "b", xM: 1, yM: 0, widthM: 1.5, depthM: 1 },
      { id: "c", xM: 0, yM: 1, widthM: 1, depthM: 1.5 },
    ],
    openings: [opening("ab", "x:1000:0:1000"), opening("ac", "y:1000:0:1000")],
  };
  const scenario = {
    schemaVersion: 1,
    buildingId: building.id,
    buildingKey: scenarioBuildingKey(building),
    roomTemperatures: building.rooms.map((r) => ({ roomId: r.id, temperatureK: 300 })),
    exteriorTemperatureK: 300,
    mesh: { cellSizeM: 0.5 },
    time: { durationS: 1, maxStepS: 0.1 },
    openingStates: building.openings.map(({ id }) => ({
      openingId: id,
      mode: "hinged",
      angleRad: Math.PI / 2,
      shutter: null,
    })),
  };
  const topology = createFixedInteriorDoorTopology(building, scenario);
  const graph = createFixedInteriorCellGraph(topology);
  const { edgesWithMacAddresses } = graph;
  const addresses = [...edgesWithMacAddresses()];
  assert.deepEqual(
    addresses.map((a) => a.edge),
    [...graph.edges()],
  );
  const slots = addresses.flatMap((a) => a.aliases.map((s) => JSON.stringify(s)));
  assert.equal(new Set(slots).size, slots.length);
  const doors = addresses.filter((a) => a.owner.kind === "door");
  assert.deepEqual(
    doors.map((a) => a.owner),
    [
      { kind: "door", openingId: "ab", ordinal: 0 },
      { kind: "door", openingId: "ab", ordinal: 1 },
      { kind: "door", openingId: "ac", ordinal: 0 },
    ],
  );
  assert.deepEqual(
    doors.map((a) => a.aliases),
    [
      [
        { roomId: "a", axis: "x", index: 5 },
        { roomId: "b", axis: "x", index: 4 },
      ],
      [
        { roomId: "a", axis: "x", index: 11 },
        { roomId: "b", axis: "x", index: 12 },
      ],
      [
        { roomId: "a", axis: "y", index: 5 },
        { roomId: "c", axis: "y", index: 1 },
      ],
    ],
  );
  const z = addresses.find(({ edge }) => edge.axis === "z" && edge.minusCell === 0);
  assert.deepEqual(z, {
    edge: { axis: "z", minusCell: 0, plusCell: 4, openingId: null },
    owner: { kind: "room", roomId: "a", axis: "z", index: 4 },
    aliases: [{ roomId: "a", axis: "z", index: 4 }],
  });
  scenario.openingStates[1] = { openingId: "ac", mode: "closed", angleRad: 0, shutter: null };
  const closed = [
    ...createFixedInteriorCellGraph(
      createFixedInteriorDoorTopology(building, scenario),
    ).edgesWithMacAddresses(),
  ];
  assert.equal(closed.length, addresses.length - 1);
  assert(!closed.some((a) => a.owner.openingId === "ac"));
});

test("room MAC adapter preserves a two-door-sample circulation without duplicating rates", () => {
  const mesh = fixture(["ab"]);
  const fields = mesh.rooms.map(({ id }) => ({
    roomId: id,
    velocitiesMps: { x: new Float64Array(12), y: new Float64Array(12), z: new Float64Array(12) },
  }));
  const [a, b, c, separate] = fields.map(({ velocitiesMps }) => velocitiesMps);
  // A 2x2 counterclockwise loop across the x door at z=0. Set both
  // room-local alias slots independently; transport is along each axis.
  a.x[2] = b.x[0] = 2;
  a.x[5] = b.x[3] = -2;
  a.y[3] = -2;
  b.y[2] = 2;
  const input = structuredClone(fields);
  const result = projectClosedInteriorMacVelocitiesReference(
    mesh,
    [...fields].reverse(),
    0.25,
    1.25,
  );
  assert.deepEqual(fields, input);
  assert.deepEqual(result.rooms, fields);
  assert.notEqual(result.rooms[0].velocitiesMps.x, a.x);
  assert.deepEqual(
    [...result.correctedM3PerS].filter((q) => q !== 0).sort(),
    [-0.5, -0.5, 0.5, 0.5],
  );
  assert.ok(result.pressurePa.every((p) => p === 0));
  // An isolated wall-normal input must not be silently erased; a door
  // alias mismatch is not averaged. Neither rejection touches the input.
  b.x[0] = 3;
  assert.throws(
    () => projectClosedInteriorMacVelocitiesReference(mesh, fields, 0.25, 1.25),
    /Unequal shared/,
  );
  assert.equal(b.x[0], 3);
  b.x[0] = 2;
  c.x[0] = 1;
  assert.throws(
    () => projectClosedInteriorMacVelocitiesReference(mesh, fields, 0.25, 1.25),
    /closed MAC face/,
  );
  assert.equal(c.x[0], 1);
  c.x[0] = 0;
  separate.x[1] = Number.MIN_VALUE; // Interior slot; converting at A=.25 would lose it.
  assert.throws(
    () => projectClosedInteriorMacVelocitiesReference(mesh, fields, 0.25, 1.25),
    /Unrepresentable provisional/,
  );
  separate.x[1] = 0;
  separate.z[0] = NaN;
  assert.throws(
    () => projectClosedInteriorMacVelocitiesReference(mesh, fields, 0.25, 1.25),
    /Invalid room MAC field/,
  );
  assert.throws(
    () =>
      projectClosedInteriorMacVelocitiesReference(
        mesh,
        [fields[0], ...fields.slice(0, 3)],
        0.25,
        1.25,
      ),
    /one MAC field per room/,
  );
});

test("scattered room velocities independently balance each cell after a non-solenoidal door prediction", () => {
  const mesh = fixture(["ab"]);
  const fields = mesh.rooms.map(({ id }) => ({
    roomId: id,
    velocitiesMps: { x: new Float64Array(12), y: new Float64Array(12), z: new Float64Array(12) },
  }));
  fields[0].velocitiesMps.x[2] = fields[1].velocitiesMps.x[0] = 2;
  const r = projectClosedInteriorMacVelocitiesReference(mesh, fields, 0.25, 1.25);
  assert.ok(r.pressurePa.some((p) => Math.abs(p) > 0.01));
  assert.equal(fields[0].velocitiesMps.x[2], 2);
  assert.equal(r.rooms[0].velocitiesMps.x[2], r.rooms[1].velocitiesMps.x[0]);
  assert.ok(r.rooms[0].velocitiesMps.x[2] < 2);
  assert.equal(r.rooms[1].velocitiesMps.x[2], 0); // Closed b/c wall.
  for (const { velocitiesMps: v } of r.rooms) {
    for (let z = 0; z < 2; z++) {
      for (let y = 0; y < 2; y++) {
        for (let x = 0; x < 2; x++) {
          const i = x + 3 * (y + 2 * z);
          const j = x + 2 * (y + 3 * z);
          const k = x + 2 * (y + 2 * z);
          const netM3PerS =
            0.25 * (v.x[i + 1] - v.x[i] + v.y[j + 2] - v.y[j] + v.z[k + 4] - v.z[k]);
          assert.ok(Math.abs(netM3PerS) < 1e-12);
        }
      }
    }
  }
});
