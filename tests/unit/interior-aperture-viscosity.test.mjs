import assert from "node:assert/strict";
import { test } from "node:test";
import { scenarioBuildingKey } from "../../dist/packages/domain/src/index.js";
import {
  createFixedInteriorCellGraph,
  createFixedInteriorDoorTopology,
  createSealedMacGrid,
} from "../../dist/packages/mesh/src/index.js";
import {
  createSealedViscosity,
  createSealedMacOperators,
} from "../../dist/packages/physics/src/index.js";
const nu = 0.02,
  rho = 1.2,
  tEnd = 0.25,
  axes = ["x", "y", "z"];
function geometries(n, width, open) {
  const rooms = [
    { id: "a", xM: 0, yM: 0, widthM: 1, depthM: 1 },
    { id: "b", xM: 1, yM: 0, widthM: 1, depthM: 1 },
  ];
  const model = {
    schemaVersion: 1,
    id: "two-cubes",
    heightM: 1,
    rooms,
    openings: [
      {
        id: "ab",
        wallId: "x:1000:0:1000",
        kind: "door",
        offsetM: 0,
        widthM: width,
        sillM: 0,
        heightM: 1,
        operation: "hinged",
        hinge: "start",
        swing: "positive",
        shutter: false,
      },
    ],
  };
  const one = { ...model, id: "two-box-oracle", rooms: [{ ...rooms[0], widthM: 2 }], openings: [] };
  const scenario = (b, isOpen) => ({
    schemaVersion: 1,
    buildingId: b.id,
    buildingKey: scenarioBuildingKey(b),
    roomTemperatures: b.rooms.map((r) => ({ roomId: r.id, temperatureK: 300 })),
    exteriorTemperatureK: 300,
    openingStates: b.openings.map((r) => ({
      openingId: r.id,
      mode: isOpen ? "hinged" : "closed",
      angleRad: isOpen ? Math.PI / 2 : 0,
      shutter: null,
    })),
    mesh: { cellSizeM: 1 / n },
    time: { durationS: tEnd, maxStepS: 0.125 },
  });
  return {
    graph: createFixedInteriorCellGraph(
      createFixedInteriorDoorTopology(model, scenario(model, open)),
    ),
    full: createSealedMacGrid(one, scenario(one, false)),
    local: rooms.map((room) => {
      const single = { ...model, id: "sealed-" + room.id, rooms: [room], openings: [] };
      return createSealedMacGrid(single, scenario(single, false));
    }),
  };
}
const rms = (values) => Math.sqrt(values.reduce((s, v) => s + v * v, 0) / values.length);

function assemble(n, width, open, zero = false) {
  const { graph, full, local } = geometries(n, width, open);
  const h = graph.centerDistanceM,
    mass = rho * graph.cellVolumeM3,
    g0 = nu / (h * h);
  const doors = Array.from(graph.edgesWithMacAddresses()).filter((f) => f.edge.openingId !== null);
  if (open && doors.length !== n * n)
    throw RangeError("Partial opening needs a dual-subface closure");
  const door = new Set(
    doors.flatMap((edge) =>
      edge.aliases.map(({ roomId, axis, index }) => [roomId, axis, index].join("|")),
    ),
  );
  const nodes = new Map();
  const key = (group, a, q) => [group, a, ...q].join("|");
  for (const grid of local)
    for (const a of axes)
      for (let i = 0; i < grid.faceCounts[a]; i++) {
        const f = grid.faceInfo(a, i),
          onDoor = door.has([grid.roomId, a, i].join("|"));
        if (!onDoor && (f.minusCell === null || f.plusCell === null)) continue;
        const q = f.coordinates.map((j, m) => j + (open ? Math.round(grid.originM[m] / h) : 0));
        const group = open ? "union" : grid.roomId,
          k = key(group, a, q);
        let u = nodes.get(k);
        if (!u) {
          u = { group, a, q, aliases: [], interior: [], wall: 0, rate: 0, k };
          nodes.set(k, u);
        }
        u.aliases.push({ room: grid.roomId, i });
      }
  let maxRate = 0,
    seamNodes = 0,
    crossTangential = 0;
  for (const u of nodes.values()) {
    assert(
      u.aliases.length === 1 || (open && u.a === "x" && u.q[0] === n && u.aliases.length === 2),
    );
    if (u.aliases.length === 2) seamNodes++;
    for (const [m, a] of axes.entries())
      for (const sign of [-1, 1]) {
        const q = u.q.slice();
        q[m] += sign;
        const v = nodes.get(key(u.group, u.a, q));
        if (v) {
          u.interior.push(v.k);
          if (open && m === 0 && u.a !== "x" && Math.min(q[0], u.q[0]) === n - 1) crossTangential++;
        } else u.wall += g0 * (u.a === a ? 1 : 2);
      }
    u.rate = u.wall + g0 * u.interior.length;
    maxRate = Math.max(maxRate, u.rate);
  }
  assert.equal(seamNodes, open ? n * n : 0);
  assert.equal(door.size, 2 * seamNodes);
  assert.equal(crossTangential, open ? 4 * n * (n - 1) : 0);
  const dt = 0.0125;
  assert(dt * maxRate <= 1);
  const length = open ? [2, 1, 1] : [1, 1, 1];
  const offsets = (a) => axes.map((x) => (x === a ? 0 : 0.5));
  const value = (a, q, zScale = 1) =>
    (zero ? 0 : zScale) *
    (1 + axes.indexOf(a)) *
    q.reduce((v, j, m) => v * Math.sin((Math.PI * (j + offsets(a)[m]) * h) / length[m]), 1);
  const lambda = length.reduce((s, L) => s - 4 * g0 * Math.sin((Math.PI * h) / (2 * L)) ** 2, 0),
    multiplier = (1 + dt * lambda) ** (tEnd / dt);
  function scatter(values) {
    const fields = new Map(
      local.map((g) => [g.roomId, createSealedMacOperators(g).zeroFaceField()]),
    );
    for (const u of nodes.values())
      for (const { room, i } of u.aliases) fields.get(room)[u.a][i] = values.get(u.k);
    return fields;
  }
  function pack(fields) {
    const values = new Map();
    for (const u of nodes.values()) {
      const samples = u.aliases.map(({ room, i }) => fields.get(room)[u.a][i]);
      if (!samples.every((v) => Number.isFinite(v) && v === samples[0]))
        throw RangeError("Physical face aliases disagree");
      values.set(u.k, samples[0]);
    }
    return values;
  }
  const rows = new Map(
    [...nodes].map(([k, u]) => [k, value(u.a, u.q, u.group === "b" ? -0.6 : 1)]),
  );
  assert.deepEqual(pack(scatter(rows)), rows);
  if (open) {
    const seam = [...nodes.values()].find((u) => u.aliases.length === 2);
    const fields = scatter(rows),
      changed = seam.aliases[0];
    fields.get(changed.room)[seam.a][changed.i] += 1e-3;
    assert.throws(() => pack(fields), /aliases disagree/);
    assert.deepEqual(pack(scatter(rows)), rows);
  }
  let current = rows;
  const boxes = open ? [full] : local;
  const ops = boxes.map((grid) => createSealedViscosity(grid, nu, rho));
  let refs = boxes.map((grid) => {
    const field = createSealedMacOperators(grid).zeroFaceField();
    for (const a of axes)
      for (let i = 0; i < field[a].length; i++) {
        const f = grid.faceInfo(a, i);
        if (f.minusCell === null || f.plusCell === null) continue;
        field[a][i] = value(a, f.coordinates, grid.roomId === "b" ? -0.6 : 1);
      }
    return field;
  });
  const energy = (f) => [...f.values()].reduce((v, x) => v + 0.5 * mass * x * x, 0);
  const impulse = (f) =>
    axes.map((a) =>
      [...nodes.values()].filter((u) => u.a === a).reduce((v, u) => v + mass * f.get(u.k), 0),
    );
  const initialEnergy = energy(rows);
  let maxImpulseError = 0,
    maxWholeError = 0;
  for (let i = 0; i < tEnd / dt; i++) {
    const wall = axes.map((a) =>
      [...nodes.values()]
        .filter((u) => u.a === a)
        .reduce((v, u) => v - dt * mass * u.wall * current.get(u.k), 0),
    );
    const next = new Map(
      [...nodes.values()].map((u) => [
        u.k,
        (1 - dt * u.rate) * current.get(u.k) +
          dt * g0 * u.interior.reduce((v, k) => v + current.get(k), 0),
      ]),
    );
    const b = impulse(current),
      c = impulse(next),
      error = Math.max(...wall.map((v, m) => Math.abs(c[m] - b[m] - v)));
    assert(energy(next) <= energy(current) + 1e-12);
    maxImpulseError = Math.max(error, maxImpulseError);
    refs = ops.map((op, j) => op.step(refs[j], dt).velocity);
    for (const u of nodes.values()) {
      const j = open ? 0 : local.findIndex((g) => g.roomId === u.group),
        idx = boxes[j].faceIndex(u.a, ...u.q);
      maxWholeError = Math.max(maxWholeError, Math.abs(refs[j][u.a][idx] - next.get(u.k)));
    }
    current = next;
  }
  const modeError = Math.max(
    ...[...rows.keys()].map((k) => Math.abs(current.get(k) - rows.get(k) * multiplier)),
  );
  assert(maxWholeError < 1e-11 && modeError < 1e-10 && maxImpulseError < 1e-11);
  assert(zero ? energy(current) === 0 : energy(current) < initialEnergy);
  assert.deepEqual(pack(scatter(current)), current);
  const refEnergy = refs.reduce(
    (sum, f) =>
      sum +
      axes.reduce(
        (v, a) => v + Array.from(f[a]).reduce((acc, q) => acc + 0.5 * mass * q * q, 0),
        0,
      ),
    0,
  );
  assert(Math.abs(refEnergy - energy(current)) < 1e-11);
  return {
    n,
    open,
    nodes: nodes.size,
    seamNodes,
    crossTangential,
    initialEnergy,
    finalEnergy: energy(current),
    maxWholeError,
    modeError,
    maxImpulseError,
    maxRate,
  };
}
test("closed and fully open aligned interiors reproduce independent sealed no-slip predictors", (t) => {
  for (const n of [2, 4, 8])
    for (const open of [false, true]) t.diagnostic(JSON.stringify(assemble(n, 1, open)));
});
test("zero velocity stays zero, and this reference rejects a partial interior opening", () => {
  assert.equal(assemble(4, 1, true, true).finalEnergy, 0);
  assert.equal(assemble(4, 1, false, true).finalEnergy, 0);
  assert.throws(() => assemble(4, 0.5, true), /dual-subface closure/);
});
