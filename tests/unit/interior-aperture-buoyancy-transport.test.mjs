import { test } from "node:test";
import assert from "node:assert/strict";
import { scenarioBuildingKey } from "../../dist/packages/domain/src/index.js";
import {
  createFixedInteriorCellGraph,
  createFixedInteriorDoorTopology,
  createSealedMacGrid,
} from "../../dist/packages/mesh/src/index.js";
import {
  createSealedBuoyancy,
  createSealedMacOperators,
  advectClosedInteriorTemperatureReference,
  projectClosedInteriorMacVelocitiesReference,
} from "../../dist/packages/physics/src/index.js";
import { solveInteriorSparsePilot } from "../../scripts/qa/interior-sparse-pressure-pilot.mjs";

const rho = 1.2,
  ambient = 300,
  T = 1;
const inf = (a) => a.reduce((s, x) => Math.max(s, Math.abs(x)), 0);
function build(h, open) {
  const shell = {
    schemaVersion: 1,
    id: "partial-interior-door",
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
  const one = { ...shell, id: "only-room", rooms: shell.rooms.slice(0, 1), openings: [] };
  const scenario = (b, isOpen) => ({
    schemaVersion: 1,
    buildingId: b.id,
    buildingKey: scenarioBuildingKey(b),
    roomTemperatures: b.rooms.map((r) => ({ roomId: r.id, temperatureK: ambient })),
    exteriorTemperatureK: ambient,
    openingStates: b.openings.map((r) => ({
      openingId: r.id,
      mode: isOpen ? "hinged" : "closed",
      angleRad: isOpen ? Math.PI / 2 : 0,
      shutter: null,
    })),
    mesh: { cellSizeM: h },
    time: { durationS: T, maxStepS: 0.125 },
  });
  const top = createFixedInteriorDoorTopology(shell, scenario(shell, open));
  const room = createSealedMacGrid(one, scenario(one, false));
  return { top, room, graph: createFixedInteriorCellGraph(top) };
}
function run(h, dt, open, uniform, dense) {
  const { top, room, graph } = build(h, open);
  const mach = createSealedMacOperators(room);
  const force = createSealedBuoyancy(room, {
    referenceTemperatureK: ambient,
    densityKgM3: rho,
    thermalExpansionPerK: 1 / ambient,
    gravityMps2: 9.81,
  });
  const map = [...graph.edgesWithMacAddresses()];
  const N = graph.cellCount,
    volume = graph.cellVolumeM3,
    g = ((dt / rho) * graph.faceAreaM2) / graph.centerDistanceM;
  const sumRoom = (q, r) =>
    q.slice((r * N) / 2, ((r + 1) * N) / 2).reduce((s, x) => s + x * volume, 0);
  const start = Float64Array.from({ length: N }, (_, i) => (uniform ? 305 : i < N / 2 ? 310 : 290));
  let field = start.slice(),
    fields = graph.rooms.map(({ roomId }) => ({ roomId, velocitiesMps: mach.zeroFaceField() }));
  const byId = new Map(fields.map((r, i) => [r.roomId, i]));
  const sample = (values, id) => values[byId.get(id.roomId)].velocitiesMps[id.axis][id.index];
  const balance = (flows) => {
    const b = new Float64Array(N);
    map.forEach(({ edge: { minusCell, plusCell } }, i) => {
      b[minusCell] += flows[i];
      b[plusCell] -= flows[i];
    });
    return b;
  };
  let worstBalance = 0,
    grossVolume = 0,
    maxNet = 0,
    hotTransfer = 0,
    maxCFL = 0,
    iterations = 0,
    visits = 0,
    maxRoomClosure = 0,
    doorOwners = 0;
  for (let step = 0; step < T / dt; step++) {
    const prior = field;
    const predicted = fields.map(({ roomId, velocitiesMps }, i) => {
      const { offset, cellCount } = graph.rooms[i],
        src = force.acceleration(prior.slice(offset, offset + cellCount)).accelerationMps2;
      return {
        roomId,
        velocitiesMps: {
          x: velocitiesMps.x.slice(),
          y: velocitiesMps.y.slice(),
          z: velocitiesMps.z.map((q, j) => q + dt * src.z[j]),
        },
      };
    });
    let rates;
    if (dense) {
      const proj = projectClosedInteriorMacVelocitiesReference(top, predicted, dt, rho);
      rates = proj.correctedM3PerS;
      fields = proj.rooms;
    } else {
      const provisional = Float64Array.from(map, ({ aliases }) => {
        const v = sample(predicted, aliases[0]);
        assert.ok(aliases.every((x) => sample(predicted, x) === v));
        return graph.faceAreaM2 * v;
      });
      const solution = solveInteriorSparsePilot(
        graph,
        balance(provisional).map((q) => -q),
        dt,
        rho,
      );
      visits += solution.edgeVisits;
      iterations += solution.components.reduce((s, c) => s + c.iterations, 0);
      rates = provisional.map((q, i) => {
        const {
          edge: { minusCell, plusCell },
        } = map[i];
        return q + g * (solution.pressure[minusCell] - solution.pressure[plusCell]);
      });
      fields = graph.rooms.map(({ roomId }) => ({ roomId, velocitiesMps: mach.zeroFaceField() }));
      map.forEach(({ aliases }, i) => {
        for (const a of aliases)
          fields[byId.get(a.roomId)].velocitiesMps[a.axis][a.index] = rates[i] / graph.faceAreaM2;
      });
    }
    worstBalance = Math.max(worstBalance, inf(balance(rates)));
    let signed = 0,
      energy = 0;
    doorOwners = 0;
    const outgoing = new Float64Array(N),
      delta = outgoing.slice();
    map.forEach(({ edge: { minusCell, plusCell, openingId }, aliases }, i) => {
      const q = rates[i],
        source = q >= 0 ? minusCell : plusCell,
        shift = q * dt * (prior[source] - ambient);
      outgoing[source] += Math.abs(q);
      delta[minusCell] -= shift / volume;
      delta[plusCell] += shift / volume;
      if (openingId !== null) {
        assert.equal(aliases.length, 2);
        assert.equal(sample(fields, aliases[0]), sample(fields, aliases[1]));
        signed += q;
        grossVolume += Math.abs(q) * dt;
        energy += shift;
        doorOwners++;
      }
    });
    const cfl = (inf(outgoing) * dt) / volume;
    assert.ok(cfl <= 1);
    maxCFL = Math.max(maxCFL, cfl);
    field = dense
      ? advectClosedInteriorTemperatureReference(graph, rates, prior, dt).temperatureK
      : prior.map((t, i) => t + delta[i]);
    maxNet = Math.max(maxNet, Math.abs(signed));
    hotTransfer += energy;
    maxRoomClosure = Math.max(
      maxRoomClosure,
      Math.abs(sumRoom(field, 0) - sumRoom(prior, 0) + energy),
      Math.abs(sumRoom(field, 1) - sumRoom(prior, 1) - energy),
    );
    assert.ok(
      field.every(
        (t) =>
          Number.isFinite(t) && t >= Math.min(...start) - 1e-10 && t <= Math.max(...start) + 1e-10,
      ),
    );
    if (!open || uniform)
      assert.ok(inf(rates) < 1e-10 && inf(field.map((t, i) => t - start[i])) < 1e-10);
    assert.ok(worstBalance < 1e-10 && maxNet < 1e-10 && maxRoomClosure < 1e-10);
    assert.ok(
      Math.abs(sumRoom(start, 0) + sumRoom(start, 1) - sumRoom(field, 0) - sumRoom(field, 1)) <
        1e-10,
    );
  }
  if (open && !uniform) assert.ok(grossVolume > 0 && hotTransfer > 0);
  return {
    h,
    dt,
    open,
    uniform,
    dense,
    cells: N,
    doorOwners,
    worstBalance,
    grossVolume,
    maxNet,
    hotTransfer,
    maxCFL,
    iterations,
    visits,
    maxRoomClosure,
    field,
  };
}

for (const [open, uniform] of [
  [true, false],
  [false, false],
  [true, true],
])
  test(`matched partial doorway ${open ? (uniform ? "uniform" : "hot-cold") : "closed"} short transient`, (t) => {
    const reports = [];
    for (const h of [0.5, 0.25])
      for (const dt of [0.125, 0.0625, 0.03125]) {
        const trial = run(h, dt, open, uniform, false);
        if (h === 0.5) {
          const dense = run(h, dt, open, uniform, true);
          assert.ok(inf(trial.field.map((v, i) => v - dense.field[i])) < 1e-10);
          assert.ok(Math.abs(trial.grossVolume - dense.grossVolume) < 1e-10);
          assert.ok(Math.abs(trial.hotTransfer - dense.hotTransfer) < 1e-10);
        }
        assert.equal(trial.doorOwners, open ? (h === 0.5 ? 2 : 8) : 0);
        const { field, ...report } = trial;
        reports.push(report);
      }
    if (open && !uniform) {
      for (const key of ["grossVolume", "hotTransfer"]) {
        const coarse = reports.slice(0, 3).map((r) => r[key]),
          fine = reports.slice(3).map((r) => r[key]);
        // This time-refinement separation is not a mesh convergence test.
        for (const series of [coarse, fine]) {
          assert.ok(Math.abs(series[2] - series[1]) < Math.abs(series[1] - series[0]));
        }
        assert.ok(
          Math.abs(fine[2] - coarse[2]) >
            3 * Math.max(Math.abs(fine[2] - fine[1]), Math.abs(coarse[2] - coarse[1])),
        );
      }
    }
    t.diagnostic(JSON.stringify(reports));
  });
