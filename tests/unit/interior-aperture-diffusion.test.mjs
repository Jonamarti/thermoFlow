import assert from "node:assert/strict";
import { test } from "node:test";
import { scenarioBuildingKey } from "../../dist/packages/domain/src/index.js";
import {
  createFixedInteriorCellGraph,
  createFixedInteriorDoorTopology,
  createSealedMacGrid,
} from "../../dist/packages/mesh/src/index.js";
import {
  createSealedDiffusion,
  DRY_AIR_CV_J_KG_K,
  DRY_AIR_DENSITY_KG_M3,
} from "../../dist/packages/physics/src/index.js";
const alpha = 0.05,
  cv = DRY_AIR_CV_J_KG_K * DRY_AIR_DENSITY_KG_M3,
  conductivity = alpha * cv,
  tEnd = 1;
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
  };
}
const rms = (values) => Math.sqrt(values.reduce((s, v) => s + v * v, 0) / values.length);
// The graph stencil is a test reference only. CFL bound is the sum of
// each cell's nonnegative conductances divided by its heat capacity.
function checkStep(dt, bound) {
  if (!Number.isFinite(dt) || dt <= 0 || dt > bound)
    throw new RangeError("INVALID_DIFFUSION_TIMESTEP");
}
function run(n, dt, width, open, uniform = false) {
  const h = 1 / n,
    { graph, full } = geometries(n, width, open),
    N = graph.cellCount,
    volume = graph.cellVolumeM3,
    g = (conductivity * graph.faceAreaM2) / graph.centerDistanceM;
  const edges = Array.from(graph.edges()),
    degree = new Uint8Array(N);
  for (const { minusCell, plusCell } of edges) {
    degree[minusCell]++;
    degree[plusCell]++;
  }
  const stable = (cv * volume) / (g * Math.max(...degree));
  checkStep(dt, stable);
  const localToX = (i) => Math.floor(i / n ** 3) * n + (i % n);
  const amp = uniform ? 0 : 10,
    k = Math.PI / 2,
    z = (k * h) / 2;
  const exact = (x, t) =>
    300 + ((amp * Math.sin(z)) / z) * Math.cos(k * (x + 0.5) * h) * Math.exp(-alpha * k * k * t);
  const start = Float64Array.from({ length: N }, (_, i) => exact(localToX(i), 0));
  const whole = Float64Array.from({ length: N }, (_, i) => exact(i % (2 * n), 0));
  const roomSum = (q, r) =>
    q
      .slice((r * N) / 2, ((r + 1) * N) / 2)
      .reduce((sum, temp) => sum + (temp - 300) * cv * volume, 0);
  const op = width === 1 && open ? createSealedDiffusion(full, conductivity) : null;
  let q = start.slice(),
    a = whole.slice(),
    doorJ = 0,
    maxClosure = 0,
    min = Infinity,
    max = -Infinity;
  for (let j = 0; j < tEnd / dt; j++) {
    const change = new Float64Array(N);
    let transfer = 0;
    for (const { minusCell, plusCell, openingId } of edges) {
      const heat = dt * g * (q[minusCell] - q[plusCell]);
      change[minusCell] -= heat;
      change[plusCell] += heat;
      if (openingId !== null) transfer += heat;
    }
    const next = q.map((v, i) => v + change[i] / (cv * volume));
    if (op) a = op.step(a, dt).temperatureK;
    maxClosure = Math.max(
      maxClosure,
      Math.abs(roomSum(next, 0) - roomSum(q, 0) + transfer),
      Math.abs(roomSum(next, 1) - roomSum(q, 1) - transfer),
    );
    min = Math.min(min, ...next);
    max = Math.max(max, ...next);
    doorJ += transfer;
    q = next;
  }
  const wholeError = op
    ? Math.max(
        ...q.map((v, i) => {
          const r = Math.floor(i / n ** 3),
            local = i % n ** 3,
            x = local % n,
            yz = Math.floor(local / n);
          return Math.abs(v - a[yz * 2 * n + r * n + x]);
        }),
      )
    : null;
  const err = op ? rms(q.map((v, i) => v - exact(localToX(i), tEnd))) : null;
  const lambdaH = (-4 * alpha * Math.sin(z) ** 2) / (h * h);
  const expH = Math.exp(lambdaH * tEnd),
    eulerH = (1 + dt * lambdaH) ** (tEnd / dt);
  const eigenError = op
    ? Math.max(...q.map((v, i) => Math.abs(v - (300 + (start[i] - 300) * eulerH))))
    : null;
  const temporalError = op ? rms(q.map((v, i) => v - (300 + (start[i] - 300) * expH))) : null;
  assert.ok(maxClosure < 1e-8);
  assert.ok(min >= Math.min(...start) - 1e-12 && max <= Math.max(...start) + 1e-12);
  if (op) assert.ok(wholeError < 1e-9 && eigenError < 1e-9);
  if (!open || uniform) assert.equal(doorJ, 0);
  else assert(doorJ > 0);
  return {
    n,
    h,
    dt,
    width,
    open,
    uniform,
    N,
    stable,
    doorFaces: edges.filter((e) => e.openingId !== null).length,
    doorJ,
    maxClosure,
    wholeError,
    err,
    eigenError,
    temporalError,
  };
}

test("full doorway diffusion matches one box and the exact discrete cosine mode at fixed common time", (t) => {
  const reports = [],
    dt = [0.025, 0.0125, 0.00625];
  for (const n of [2, 4, 8]) {
    const rows = dt.map((s) => run(n, s, 1, true));
    assert.equal(rows[2].doorFaces, n * n);
    for (let i = 1; i < rows.length; i++) {
      const ratio = rows[i - 1].temporalError / rows[i].temporalError;
      assert.ok(ratio > 1.98 && ratio < 2.03);
    }
    reports.push(rows);
  }
  for (let i = 1; i < reports.length; i++)
    assert.ok(reports[i][2].err < reports[i - 1][2].err * 0.28);
  t.diagnostic(JSON.stringify(reports.flat()));
});
test("partial doorway diffusion conserves heat with no exchange for closed or uniform controls", (t) => {
  const reports = [];
  for (const n of [2, 4, 8]) {
    const dt = 0.00625,
      open = run(n, dt, 0.5, true),
      closed = run(n, dt, 0.5, false),
      uniform = run(n, dt, 0.5, true, true);
    assert.equal(open.doorFaces, (n * n) / 2);
    assert.equal(closed.doorFaces, 0);
    assert.equal(uniform.doorFaces, open.doorFaces);
    reports.push(open, closed, uniform);
  }
  t.diagnostic(JSON.stringify(reports));
});
test("diffusion bound rejects unstable, non-finite, zero and negative timesteps", () => {
  for (const bad of [0.5, Infinity, NaN, 0, -0.01])
    assert.throws(() => run(8, bad, 0.5, true), /INVALID_DIFFUSION_TIMESTEP/);
});
