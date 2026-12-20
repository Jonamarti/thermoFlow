import { test } from "node:test";
import { solveInteriorSparsePilot } from "../../scripts/qa/interior-sparse-pressure-pilot.mjs";
import assert from "node:assert/strict";
import { scenarioBuildingKey } from "../../dist/packages/domain/src/index.js";
import {
  createFixedInteriorCellGraph,
  createFixedInteriorDoorTopology,
} from "../../dist/packages/mesh/src/index.js";
import {
  solveClosedInteriorCellPressure,
  projectClosedInteriorFaceRatesReference,
} from "../../dist/packages/physics/src/index.js";

const rho = 1.2,
  dt = 0.125;
const inf = (a) => a.reduce((s, x) => Math.max(s, Math.abs(x)), 0);
const solve = (graph, source, maxIterations = 256, maxEdgeVisits = 1000000) =>
  solveInteriorSparsePilot(graph, source, dt, rho, { maxIterations, maxEdgeVisits });
function operator(n, edges) {
  return (p) => {
    const sums = new Float64Array(n);
    for (const [a, b] of edges) {
      const d = p[a] - p[b];
      sums[a] += d;
      sums[b] -= d;
    }
    return sums;
  };
}
function mesh(h, open) {
  const building = {
    schemaVersion: 1,
    id: "interior-sparse-pilot",
    heightM: 1,
    rooms: [
      { id: "a", xM: 0, yM: 0, widthM: 1, depthM: 1 },
      { id: "b", xM: 1, yM: 0, widthM: 1, depthM: 1 },
    ],
    openings: [
      {
        id: "ab",
        wallId: "x:1000:0:1000",
        kind: "door",
        offsetM: 0,
        widthM: 0.5,
        sillM: 0,
        heightM: 1,
        operation: "hinged",
        hinge: "start",
        swing: "positive",
        shutter: false,
      },
    ],
  };
  const scenario = {
    schemaVersion: 1,
    buildingId: building.id,
    buildingKey: scenarioBuildingKey(building),
    roomTemperatures: building.rooms.map((r) => ({ roomId: r.id, temperatureK: 300 })),
    exteriorTemperatureK: 300,
    openingStates: [
      {
        openingId: "ab",
        mode: open ? "hinged" : "closed",
        angleRad: open ? Math.PI / 2 : 0,
        shutter: null,
      },
    ],
    mesh: { cellSizeM: h },
    time: { durationS: 1, maxStepS: dt },
  };
  return createFixedInteriorCellGraph(createFixedInteriorDoorTopology(building, scenario));
}
for (const h of [0.5, 0.25])
  for (const open of [false, true])
    test(`manufactured pressure h=${h} open=${open}`, () => {
      const graph = mesh(h, open),
        n = 1 / h,
        coefficient = ((dt / rho) * graph.faceAreaM2) / graph.centerDistanceM;
      const known = Float64Array.from({ length: graph.cellCount }, (_, i) => {
        const local = i % n ** 3,
          x = (local % n) + (open && i >= n ** 3 ? n : 0),
          y = Math.floor(local / n) % n,
          z = Math.floor(local / (n * n));
        return 0.8 * x + 1.5 * z * z + 0.3 * x * y - 0.14 * y;
      });
      const edges = [...graph.edges()].map((e) => [e.minusCell, e.plusCell]),
        apply = operator(graph.cellCount, edges);
      const rhs = apply(known).map((x) => coefficient * x);
      const result = solve(graph, rhs),
        error = inf(known.map((x, i) => x - result.pressure[i]));
      assert.ok(error < 1e-8);
      assert.deepEqual(result, solve(graph, rhs));
      if (h === 0.5) {
        const dense = solveClosedInteriorCellPressure(graph, rhs, dt, rho);
        assert.ok(inf(dense.pressurePa.map((x, i) => x - result.pressure[i])) < 1e-8);
      }
      const realResidual = inf(apply(result.pressure).map((x, i) => coefficient * x - rhs[i]));
      assert.ok(realResidual < 1e-10);
      assert.throws(() => solve(graph, rhs, 1), /budget/);
      if (!open) {
        const split = new Float64Array(graph.cellCount);
        split[0] = 1;
        split[n ** 3] = -1;
        assert.throws(() => solve(graph, split), /incompatible/);
      }
      assert.equal(result.components.length, open ? 1 : 2);
      for (const { anchor } of result.components) assert.equal(result.pressure[anchor], 0);
    });
for (const h of [0.5, 0.25])
  for (const open of [false, true])
    test(`prescribed face loop h=${h} open=${open}`, () => {
      const graph = mesh(h, open),
        n = 1 / h,
        edges = [...graph.edges()],
        N = graph.cellCount;
      const g = ((dt / rho) * graph.faceAreaM2) / graph.centerDistanceM;
      const cell = (room, x, y, z) => room * n ** 3 + x + n * y + n * n * z;
      // A prescribed discrete circulation, independently written as four actual edges.
      const lowerA = cell(0, n - 1, 0, 0),
        lowerB = open ? cell(1, 0, 0, 0) : cell(0, n - 2, 0, 0);
      const upperA = cell(0, n - 1, 0, 1),
        upperB = open ? cell(1, 0, 0, 1) : cell(0, n - 2, 0, 1);
      const cycle = [lowerA, lowerB, upperB, upperA, lowerA],
        truth = new Float64Array(edges.length);
      for (let i = 0; i < 4; i++) {
        const a = cycle[i],
          b = cycle[i + 1],
          e = edges.findIndex(
            ({ minusCell, plusCell }) =>
              (minusCell === a && plusCell === b) || (minusCell === b && plusCell === a),
          );
        assert.ok(e >= 0);
        truth[e] = (edges[e].minusCell === a ? 1 : -1) * 0.025;
      }
      const known = Float64Array.from(
        { length: N },
        (_, i) => Math.sin(i * 0.15) + 0.005 * (i % n ** 3),
      );
      if (!open) for (let i = n ** 3; i < N; i++) known[i] -= Math.sin(n ** 3 * 0.15);
      const provisional = truth.map(
        (q, i) => q - g * (known[edges[i].minusCell] - known[edges[i].plusCell]),
      );
      const div = (q) => {
        const result = new Float64Array(N);
        edges.forEach(({ minusCell, plusCell }, i) => {
          result[minusCell] += q[i];
          result[plusCell] -= q[i];
        });
        return result;
      };
      assert.equal(inf(div(truth)), 0);
      const residualSource = div(provisional).map((q) => -q);
      const result = solve(graph, residualSource);
      const corrected = provisional.map(
        (q, i) =>
          q + g * (result.pressure[edges[i].minusCell] - result.pressure[edges[i].plusCell]),
      );
      const faceError = inf(corrected.map((q, i) => q - truth[i])),
        cellResidual = inf(div(corrected));
      assert.ok(faceError < 1e-10 && cellResidual < 1e-10);
      assert.throws(() => solve(graph, residualSource, 256, 2), /edge budget/);
      if (N === 16) {
        const dense = projectClosedInteriorFaceRatesReference(graph, provisional, dt, rho);
        assert.ok(inf(dense.correctedM3PerS.map((q, i) => q - corrected[i])) < 1e-10);
      }
      if (!open && N === 128) {
        const good = new Float64Array(N),
          lowStep = 1e-80,
          highStep = 1e80;
        good[0] = lowStep;
        good[1] = -lowStep;
        good[n ** 3] = highStep;
        good[n ** 3 + 1] = -highStep;
        const mixed = solve(graph, good);
        const phys = operator(
          N,
          edges.map(({ minusCell, plusCell }) => [minusCell, plusCell]),
        )(mixed.pressure);
        phys.forEach((v, i) =>
          assert.ok(Math.abs((v * g - good[i]) / (i < n ** 3 ? lowStep : highStep)) < 1e-10),
        );
        const nonfinite = good.slice();
        nonfinite[4] = Infinity;
        assert.throws(() => solve(graph, nonfinite), /shape/);
      }
      const doorway = edges.reduce((items, e, i) => {
        if (e.openingId !== null) items.push(corrected[i]);
        return items;
      }, []);
      assert.ok(Math.abs(doorway.reduce((s, q) => s + q, 0)) < 1e-10);
      assert.ok(Math.abs(doorway.reduce((s, q) => s + Math.abs(q), 0) - (open ? 0.05 : 0)) < 1e-10);
      assert.ok(result.edgeVisits > 0 && result.edgeVisits < 20000);
    });

test("rejects malformed, oversized, degenerate and unsafe budget", () => {
  const graph = mesh(0.5, true),
    zero = new Float64Array(graph.cellCount);
  assert.throws(() => solve({ ...graph, cellCount: 257 }, new Float64Array(257)), /shape/);
  assert.throws(() => solve(graph, zero, 257), /budget/);
  assert.throws(() => solveInteriorSparsePilot(graph, zero, dt, 0), /density/);
  assert.throws(() => solve({ ...graph, faceAreaM2: 0 }, zero), /measures/);
  const first = [...graph.edges()][0];
  assert.throws(
    () =>
      solve(
        {
          ...graph,
          edges: function* () {
            yield first;
            yield first;
          },
        },
        zero,
      ),
    /duplicate/,
  );
  const clean = solve(graph, zero);
  assert.ok(clean.pressure.every((x) => x === 0));
  assert.equal(clean.edgeVisits, 0);
});
