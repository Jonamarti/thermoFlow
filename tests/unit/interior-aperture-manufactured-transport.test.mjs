import { test } from "node:test";
import assert from "node:assert/strict";
import { scenarioBuildingKey } from "../../dist/packages/domain/src/index.js";
import {
  createFixedInteriorCellGraph,
  createFixedInteriorDoorTopology,
} from "../../dist/packages/mesh/src/index.js";
import {
  advectClosedInteriorTemperatureReference,
  projectClosedInteriorFaceRatesReference,
} from "../../dist/packages/physics/src/index.js";
import { solveInteriorSparsePilot } from "../../scripts/qa/interior-sparse-pressure-pilot.mjs";

const rho = 1.2,
  amp = 120,
  speed = 9,
  T0 = 300;
const f = (x) => x * x * (2 - x) * (2 - x);
const fi = (x) => x ** 5 / 5 - x ** 4 + (4 * x ** 3) / 3;
const g = (z) => z * z * (1 - z) * (1 - z);
const gi = (z) => z ** 5 / 5 - z ** 4 / 2 + z ** 3 / 3;
const yi = (y) => 8 * gi(Math.min(1, 2 * y));
const inf = (a) => a.reduce((s, x) => Math.max(s, Math.abs(x)), 0);
function geometry(h, open) {
  const building = {
    schemaVersion: 1,
    id: "fixed-portal-analytic",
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
    time: { durationS: 1, maxStepS: 0.0625 },
  };
  return createFixedInteriorCellGraph(createFixedInteriorDoorTopology(building, scenario));
}
function analytic(h, open) {
  const graph = geometry(h, open),
    edges = [...graph.edges()],
    n = 1 / h;
  function coordinates(cell) {
    const local = cell % n ** 3,
      room = Math.floor(cell / n ** 3);
    return [
      room + h * (local % n),
      h * (Math.floor(local / n) % n),
      h * Math.floor(local / (n * n)),
      room,
    ];
  }
  const xf = (x, room) => (open ? f(x) : f(2 * (x - room)));
  const xfi = (x, room) => (open ? fi(x) : fi(2 * (x - room)) / 2);
  const q = Float64Array.from(edges, (e) => {
    const [x, y, z, room] = coordinates(e.minusCell),
      massY = yi(y + h) - yi(y);
    if (e.axis === "x") return speed * xf(x + h, room) * (g(z + h) - g(z)) * massY;
    if (e.axis === "z") return -speed * (xf(x + h, room) - xf(x, room)) * g(z + h) * massY;
    return 0;
  });
  const initial = Float64Array.from({ length: graph.cellCount }, (_, i) => {
    const [x, y, z, r] = coordinates(i);
    return (
      T0 +
      (amp * (xfi(x + h, r) - xfi(x, r)) * (yi(y + h) - yi(y)) * (gi(z + h) - gi(z))) /
        graph.cellVolumeM3
    );
  });
  function balance(rates) {
    const b = new Float64Array(graph.cellCount);
    edges.forEach(({ minusCell, plusCell }, i) => {
      b[minusCell] += rates[i];
      b[plusCell] -= rates[i];
    });
    return b;
  }
  assert.ok(inf(balance(q)) < 1e-14);
  const door = edges.map((e, i) => (e.openingId === null ? 0 : q[i])),
    netDoor = door.reduce((s, x) => s + x, 0),
    grossDoor = door.reduce((s, x) => s + Math.abs(x), 0);
  const expectedGross = open ? 2 * speed * f(1) * (g(0.5) - g(0)) * yi(0.5) : 0;
  assert.ok(Math.abs(netDoor) < 1e-14 && Math.abs(grossDoor - expectedGross) < 1e-14);
  return { graph, edges, q, initial, balance, netDoor, grossDoor };
}
// Test-only antisymmetric finite-volume scalar step. Constant reference cancels by local volume balance.
function transport(model, rates, dt, duration, maxCells = 256) {
  const { graph, edges, initial, balance } = model;
  const volume = graph.cellVolumeM3,
    N = graph.cellCount,
    steps = duration / dt;
  assert.ok(Number.isInteger(steps) && steps > 0 && steps <= 64 && N <= maxCells);
  assert.ok(inf(balance(rates)) < 1e-10);
  const out = new Float64Array(N);
  edges.forEach(({ minusCell, plusCell }, i) => {
    const q = rates[i];
    out[q >= 0 ? minusCell : plusCell] += Math.abs(q);
  });
  const cfl = (inf(out) * dt) / volume;
  assert.ok(cfl <= 1);
  let field = initial,
    dense = initial,
    maxDenseDifference = 0;
  for (let step = 0; step < steps; step++) {
    const diff = new Float64Array(N);
    edges.forEach(({ minusCell, plusCell }, i) => {
      const q = rates[i],
        donor = q >= 0 ? minusCell : plusCell;
      const transfer = ((q * dt) / volume) * (field[donor] - T0);
      diff[minusCell] -= transfer;
      diff[plusCell] += transfer;
    });
    field = field.map((t, i) => t + diff[i]);
    if (N <= 32) {
      dense = advectClosedInteriorTemperatureReference(graph, rates, dense, dt).temperatureK;
      maxDenseDifference = Math.max(maxDenseDifference, inf(dense.map((t, i) => t - field[i])));
    }
  }
  const energyChange = field.reduce((sum, t, i) => sum + (t - initial[i]) * volume, 0);
  const low = Math.min(...initial),
    high = Math.max(...initial);
  assert.ok(field.every((t) => Number.isFinite(t) && t >= low - 1e-10 && t <= high + 1e-10));
  assert.ok(Math.abs(energyChange) < 1e-10);
  if (N <= 32) assert.ok(maxDenseDifference < 1e-9);
  const rms = Math.sqrt(field.reduce((sum, t, i) => sum + (t - initial[i]) ** 2, 0) / N);
  const variationLoss = initial.reduce(
    (sum, t, i) => sum + ((t - T0) ** 2 - (field[i] - T0) ** 2) * volume,
    0,
  );
  return {
    rms,
    cfl,
    energyChange,
    maxDenseDifference: N <= 32 ? maxDenseDifference : null,
    variationLoss,
    steps,
    field,
  };
}
function evaluateProjected(h, open) {
  const model = analytic(h, open),
    { graph, edges, q, balance } = model,
    gdt = 0.0625;
  const conductance = ((gdt / rho) * graph.faceAreaM2) / graph.centerDistanceM;
  const pressure = (q) => Math.cos(q * 0.11) + q * 0.002;
  const provisional = q.map((r, i) => {
    const { minusCell, plusCell } = edges[i];
    return r - conductance * (pressure(minusCell) - pressure(plusCell));
  });
  const { pressure: solved, edgeVisits } = solveInteriorSparsePilot(
    graph,
    balance(provisional).map((q) => -q),
    gdt,
    rho,
  );
  const projected = provisional.map(
    (r, i) => r + conductance * (solved[edges[i].minusCell] - solved[edges[i].plusCell]),
  );
  const error = inf(projected.map((r, i) => r - q[i]));
  assert.ok(error < 1e-10);
  if (graph.cellCount <= 32) {
    const dense = projectClosedInteriorFaceRatesReference(
      graph,
      provisional,
      gdt,
      rho,
    ).correctedM3PerS;
    assert.ok(inf(dense.map((r, i) => r - projected[i])) < 1e-10);
  }
  const coarseTime = transport(model, projected, 0.0625, 1);
  const fineTime = transport(model, projected, 0.03125, 1);
  const unperturbed = transport(model, q, 0.03125, 1);
  assert.ok(Math.abs(fineTime.rms - unperturbed.rms) < 1e-9);
  const door = edges.map((e, i) => (e.openingId === null ? 0 : projected[i]));
  const projectedNetDoor = door.reduce((s, x) => s + x, 0),
    projectedGrossDoor = door.reduce((s, x) => s + Math.abs(x), 0);
  assert.ok(Math.abs(projectedNetDoor - model.netDoor) < 1e-10);
  assert.ok(Math.abs(projectedGrossDoor - model.grossDoor) < 1e-10);
  return {
    graph,
    initial: model.initial,
    coarseTime,
    fineTime,
    edgeVisits,
    projectedErrorM3PerS: error,
    maxCellVolumeResidual: inf(balance(projected)),
    projectedNetDoor,
    projectedGrossDoor,
  };
}

function restrict(fine) {
  const coarse = new Float64Array(16);
  fine.forEach((v, i) => {
    const room = Math.floor(i / 64),
      local = i % 64;
    const x = Math.floor((local % 4) / 2),
      y = Math.floor((Math.floor(local / 4) % 4) / 2),
      z = Math.floor(local / 32);
    coarse[room * 8 + x + 2 * y + 4 * z] += v / 8;
  });
  return coarse;
}
function rms(a, b) {
  return Math.sqrt(a.reduce((s, x, i) => s + (x - b[i]) ** 2, 0) / a.length);
}
const report = ({ field, ...values }) => values;
for (const open of [false, true])
  test(`manufactured fixed aperture ${open ? "open" : "closed"} at a matched time`, (t) => {
    const coarse = evaluateProjected(0.5, open),
      fine = evaluateProjected(0.25, open);
    const baseError = rms(coarse.initial, restrict(fine.initial));
    const coarseObserved = rms(coarse.fineTime.field, coarse.initial);
    const fineRestricted = rms(restrict(fine.fineTime.field), coarse.initial);
    assert.ok(baseError < 1e-12);
    assert.ok(coarse.maxCellVolumeResidual < 1e-12 && fine.maxCellVolumeResidual < 1e-12);
    assert.ok(Math.abs(coarse.projectedNetDoor) < 1e-12 && Math.abs(fine.projectedNetDoor) < 1e-12);
    const expectedGross = open ? 0.3 : 0;
    assert.ok(Math.abs(coarse.projectedGrossDoor - expectedGross) < 1e-12);
    assert.ok(Math.abs(fine.projectedGrossDoor - expectedGross) < 1e-12);
    if (open) {
      assert.ok(fineRestricted < coarseObserved * 0.75);
      // Do not mistake a common-coarse observation for native convergence.
      assert.ok(fine.fineTime.rms > coarse.fineTime.rms);
    } else {
      assert.ok(coarseObserved < 1e-12 && fineRestricted < 1e-12); // coarse averaging hides the internal circulation
      assert.ok(fine.fineTime.rms > 0.1);
    }
    t.diagnostic(
      JSON.stringify({
        open,
        coarse: report(coarse.fineTime),
        fine: report(fine.fineTime),
        sameCoarseObservation: { coarseObserved, fineRestricted },
        grossDoor: fine.projectedGrossDoor,
        finePressureResidual: fine.maxCellVolumeResidual,
        coarseDtDifference: coarse.coarseTime.rms - coarse.fineTime.rms,
        fineDtDifference: fine.coarseTime.rms - fine.fineTime.rms,
      }),
    );
  });
test("a finer thermal-only arm uses exact advective rates, not a larger pressure solve", (t) => {
  const fine = analytic(0.125, true);
  assert.equal(fine.graph.cellCount, 1024);
  const commonDt = transport(fine, fine.q, 0.03125, 1, 1024);
  const halfDt = transport(fine, fine.q, 0.015625, 1, 1024);
  assert.ok(commonDt.rms > 0 && halfDt.rms > 0 && Math.abs(commonDt.rms - halfDt.rms) < 0.005);
  assert.ok(inf(fine.balance(fine.q)) < 1e-14);
  assert.ok(Math.abs(fine.grossDoor - 0.3) < 1e-14);
  t.diagnostic(
    JSON.stringify({
      scope: "thermal only; no pressure projection",
      commonDt: report(commonDt),
      halfDt: report(halfDt),
    }),
  );
});
