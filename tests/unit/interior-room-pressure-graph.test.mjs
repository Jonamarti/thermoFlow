import test from "node:test";
import assert from "node:assert/strict";
import { scenarioBuildingKey } from "../../dist/packages/domain/src/index.js";
import { createFixedInteriorDoorTopology } from "../../dist/packages/mesh/src/index.js";
import {
  createInteriorRoomPressureGraph,
  solveClosedInteriorRoomPressure,
} from "../../dist/packages/physics/src/index.js";

const field = (...values) => values.map((value, i) => ({ roomId: "abcde"[i], value }));
const valuesOf = (array) => array.map(({ value }) => value);
const g = (openingId, conductanceM3PerSPa) => ({ openingId, conductanceM3PerSPa });

function topology(active = ["ab", "bc", "de"]) {
  const door = (id, wallId) => ({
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
    id: "pressure-references",
    heightM: 1,
    rooms: [
      ["a", -1],
      ["b", 0],
      ["c", 1],
      ["d", 10],
      ["e", 11],
    ].map(([id, xM]) => ({ id, xM, yM: 0, widthM: 1, depthM: 1 })),
    openings: [door("ab", "x:0:0:1000"), door("bc", "x:1000:0:1000"), door("de", "x:11000:0:1000")],
  };
  return createFixedInteriorDoorTopology(building, {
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
  });
}
const standard = [g("ab", 2), g("bc", 4), g("de", 8)];
const dot = (a, b) => a.reduce((n, x, i) => n + x * b[i], 0);

test("series pressure graph has independently known fluxes, powers and one reference per component", () => {
  const graph = createInteriorRoomPressureGraph(topology(), standard.toReversed());
  const p = field(3, 1, 0, 9, 10),
    r = graph.pressureResponse(p);
  assert.deepEqual(graph.references, [
    { roomIds: ["a", "b", "c"], referenceRoomId: "a" },
    { roomIds: ["d", "e"], referenceRoomId: "d" },
  ]);
  assert.deepEqual(
    r.fluxes.map((x) => [x.openingId, x.lowToHighM3PerS]),
    [
      ["ab", 4],
      ["bc", 4],
      ["de", -8],
    ],
  );
  assert.deepEqual(valuesOf(r.rooms), [4, 0, -4, -8, 8]);
  assert.equal(r.quadraticPowerW, 20);
  assert.equal(dot(valuesOf(p), valuesOf(r.rooms)), 20);
  const shifted = field(103, 101, 100, -91, -90);
  assert.deepEqual(graph.pressureResponse(shifted), r);
  assert.deepEqual(valuesOf(graph.normalizePressure(shifted)), [0, -2, -3, 0, 1]);
  assert.deepEqual(graph.pressureResponse(graph.normalizePressure(shifted)), r);
  const other = field(4, -2, 7, -4, 5);
  assert.equal(
    dot(valuesOf(p), valuesOf(graph.pressureResponse(other).rooms)),
    dot(valuesOf(other), valuesOf(r.rooms)),
  );
  const constant = graph.pressureResponse(field(7, 7, 7, -22, -22));
  assert.deepEqual(valuesOf(constant.rooms), [0, 0, 0, 0, 0]);
  assert.equal(constant.quadraticPowerW, 0);
});

test("global zero source is insufficient when sealed components are individually unbalanced", () => {
  const graph = createInteriorRoomPressureGraph(topology(), standard);
  assert.deepEqual(
    graph.validateClosedSource(field(3, -1, -2, 4, -4)).map((x) => x.residualM3PerS),
    [0, 0],
  );
  assert.throws(
    () => graph.validateClosedSource(field(1, 0, 0, -1, 0)),
    /Unbalanced closed pressure component: a/,
  );
  const split = createInteriorRoomPressureGraph(topology(["ab", "de"]), [g("ab", 2), g("de", 8)]);
  assert.deepEqual(
    split.references.map((x) => x.referenceRoomId),
    ["a", "c", "d"],
  );
  assert.throws(() => split.validateClosedSource(field(0, 0, 1e-12, 0, 0)), /component: c/);
  assert.equal(split.pressureResponse(field(0, 0, 100, 0, 0)).rooms[2].value, 0);
});

test("rejects incomplete or duplicate pressure fields and invalid conductances without modifying inputs", () => {
  const topo = topology();
  assert.throws(() => createInteriorRoomPressureGraph(topo, standard.slice(1)), /Missing/);
  for (const invalid of [
    [g("bc", 1), g("bc", 2)],
    [g("ab", 0)],
    [g("ab", Infinity)],
    [g("outside", 1)],
  ]) {
    assert.throws(() => createInteriorRoomPressureGraph(topo, invalid), /conductance/);
  }
  const graph = createInteriorRoomPressureGraph(topo, standard);
  assert.throws(() => graph.pressureResponse(field(1, 2)), /Incomplete/);
  assert.throws(
    () => graph.pressureResponse([...field(1, 2, 3, 4, 5), { roomId: "a", value: 0 }]),
    /Invalid/,
  );
  assert.throws(() => graph.normalizePressure(field(1, 2, 3, 4, NaN)), /finite/);
  const base = field(1, 2, 3, 4, 5),
    copy = structuredClone(base);
  graph.normalizePressure(base);
  assert.deepEqual(base, copy);
});

test("grounded solve recovers independent manufactured pressures and both directions of flow", () => {
  const graph = createInteriorRoomPressureGraph(topology(), standard);
  const near = (a, b) => assert.ok(Math.abs(a - b) <= 1e-12, [a, b].join(" != "));
  for (const sign of [1, -1]) {
    const source = field(4 * sign, 0, -4 * sign, -8 * sign, 8 * sign).reverse();
    const before = structuredClone(source);
    const result = solveClosedInteriorRoomPressure(graph, source);
    assert.deepEqual(
      result.pressurePa.map((x) => x.roomId),
      ["a", "b", "c", "d", "e"],
    );
    assert.equal(result.pressurePa[0].value, 0);
    assert.equal(result.pressurePa[3].value, 0);
    valuesOf(result.pressurePa).forEach((value, i) => near(value, sign * [0, -2, -3, 0, 1][i]));
    result.response.fluxes.forEach((value, i) => near(value.lowToHighM3PerS, sign * [4, 4, -8][i]));
    result.response.rooms.forEach((value, i) => near(value.value, sign * [4, 0, -4, -8, 8][i]));
    near(result.response.quadraticPowerW, 20);
    assert.ok(result.residuals.every((x) => x.maxResidualM3PerS <= x.toleranceM3PerS));
    assert.deepEqual(source, before);
  }
});

test("disconnected source compatibility precedes inversion; rest and an isolated room are exact", () => {
  const graph = createInteriorRoomPressureGraph(topology(["ab", "de"]), [g("ab", 2), g("de", 8)]);
  const rest = solveClosedInteriorRoomPressure(graph, field(0, 0, 0, 0, 0));
  assert.deepEqual(valuesOf(rest.pressurePa), [0, 0, 0, 0, 0]);
  assert.deepEqual(
    rest.residuals.map((r) => r.maxResidualM3PerS),
    [0, 0, 0],
  );
  assert.throws(
    () => solveClosedInteriorRoomPressure(graph, field(1, 0, 0, -1, 0)),
    /component: a/,
  );
  assert.throws(
    () => solveClosedInteriorRoomPressure(graph, field(0, 0, 1e-12, 0, 0)),
    /component: c/,
  );
  const paired = solveClosedInteriorRoomPressure(graph, field(2, -2, 0, 0, 0));
  assert.equal(paired.pressurePa[2].value, 0);
  assert.equal(paired.response.fluxes[1].lowToHighM3PerS, 0);
});

test("a tiny but representable component solves without false cross-component flux", () => {
  const graph = createInteriorRoomPressureGraph(topology(["ab", "de"]), [
    g("ab", 1e-180),
    g("de", 8),
  ]);
  const solved = solveClosedInteriorRoomPressure(graph, field(1e-180, -1e-180, 0, 8, -8));
  assert.deepEqual(valuesOf(solved.pressurePa), [0, -1, 0, 0, -1]);
  assert.deepEqual(
    solved.response.fluxes.map((x) => x.lowToHighM3PerS),
    [1e-180, 8],
  );
  const bad = createInteriorRoomPressureGraph(topology(), [
    g("ab", 1e-320),
    g("bc", 1e300),
    g("de", 8),
  ]);
  assert.throws(
    () => solveClosedInteriorRoomPressure(bad, field(1, 0, -1, 0, 0)),
    /Unrepresentable|Unresolved/,
  );
});
