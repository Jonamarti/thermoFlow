import { test } from "node:test";
import assert from "node:assert/strict";
import { scenarioBuildingKey } from "../../dist/packages/domain/src/index.js";
import {
  createFixedInteriorCellGraph,
  createFixedInteriorDoorTopology,
  createSealedMacGrid,
} from "../../dist/packages/mesh/src/index.js";
import {
  advectClosedInteriorTemperatureReference,
  createSealedBuoyancy,
  createSealedMacOperators,
  createSealedThermalAdvection,
  projectClosedInteriorMacVelocitiesReference,
  projectSealedVelocitySeparable,
} from "../../dist/packages/physics/src/index.js";

const dt = 0.0625,
  rho = 1.2,
  ambient = 300,
  axes = ["x", "y", "z"];
const options = {
  referenceTemperatureK: ambient,
  densityKgM3: rho,
  thermalExpansionPerK: 1 / ambient,
  gravityMps2: 9.81,
};
const rooms = ["a", "b", "c"];
const room = (id, xM, widthM = 1) => ({ id, xM, yM: 0, widthM, depthM: 1 });
const opening = (id, x) => ({
  id,
  wallId: `x:${1000 * x}:0:1000`,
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
const building = (id, rooms, openings = []) => ({
  id,
  rooms,
  openings,
  schemaVersion: 1,
  heightM: 1,
});
function scenario(b, bc) {
  return {
    schemaVersion: 1,
    buildingId: b.id,
    buildingKey: scenarioBuildingKey(b),
    roomTemperatures: b.rooms.map(({ id }) => ({ roomId: id, temperatureK: ambient })),
    openingStates: b.openings.map(({ id }) => ({
      openingId: id,
      mode: id === "ab" || bc ? "hinged" : "closed",
      angleRad: id === "ab" || bc ? Math.PI / 2 : 0,
      shutter: null,
    })),
    exteriorTemperatureK: ambient,
    mesh: { cellSizeM: 0.5 },
    time: { durationS: 1, maxStepS: dt },
  };
}
function box(id, x, w = 1) {
  const b = building("box-" + id, [room(id, x, w)]),
    grid = createSealedMacGrid(b, scenario(b, false));
  const mach = createSealedMacOperators(grid);
  return {
    grid,
    force: createSealedBuoyancy(grid, options),
    velocity: mach.zeroFaceField(),
    temperature: Float64Array.from({ length: grid.cellCount }, (_, i) =>
      grid.cellCenterM(i)[0] < 1 ? 310 : 290,
    ),
  };
}
function predict(box) {
  const accel = box.force.acceleration(box.temperature).accelerationMps2;
  return Object.fromEntries(
    axes.map((axis) => [axis, box.velocity[axis].map((v, i) => v + dt * accel[axis][i])]),
  );
}
const metric = (room, old) => room.reduce((sum, v, i) => sum + (v - old[i]) * 0.125, 0);
function trial(bc) {
  const b = building(
    "chain",
    rooms.map((id, i) => room(id, i)),
    [opening("ab", 1), opening("bc", 2)],
  );
  const top = createFixedInteriorDoorTopology(b, scenario(b, bc)),
    graph = createFixedInteriorCellGraph(top);
  const local = rooms.map((id, i) => box(id, i)),
    ref = bc ? [box("all", 0, 3)] : [box("joined", 0, 2), box("island", 2)];
  const edges = [...graph.edgesWithMacAddresses()];
  const worst = {
    temperatureK: 0,
    velocityMps: 0,
    localHeatKm3: 0,
    netM3S: 0,
    cellM3S: 0,
    wholeHeatKm3: 0,
  };
  const full = { ab: { heat: 0, gross: 0 }, bc: { heat: 0, gross: 0 } };
  const close = (k, a, b) => {
    worst[k] = Math.max(worst[k], Math.abs(a - b));
  };
  assert.equal(graph.cellCount, 24);
  assert.deepEqual(
    ["ab", "bc"].map((id) => edges.filter((x) => x.edge.openingId === id).length),
    [4, bc ? 4 : 0],
  );
  for (let n = 0; n < 16; n++) {
    const before = new Float64Array(graph.cellCount);
    for (const { roomId, offset } of graph.rooms)
      before.set(local.find((x) => x.grid.roomId === roomId).temperature, offset);
    const out = projectClosedInteriorMacVelocitiesReference(
      top,
      local.map((x) => ({ roomId: x.grid.roomId, velocitiesMps: predict(x) })),
      dt,
      rho,
    );
    const after = advectClosedInteriorTemperatureReference(
      graph,
      out.correctedM3PerS,
      before,
      dt,
    ).temperatureK;
    const heat = { ab: 0, bc: 0 },
      net = { ab: 0, bc: 0 },
      div = new Float64Array(24);
    edges.forEach(({ edge: { minusCell: m, plusCell: p, openingId: id }, aliases }, i) => {
      const q = out.correctedM3PerS[i];
      div[m] += q;
      div[p] -= q;
      if (id === null) return;
      assert.equal(aliases.length, 2);
      assert.equal(
        ...aliases.map(
          (a) => out.rooms.find((x) => x.roomId === a.roomId).velocitiesMps[a.axis][a.index],
        ),
      );
      net[id] += q;
      heat[id] += q * dt * (before[q >= 0 ? m : p] - ambient);
      full[id].gross += Math.abs(q) * dt;
    });
    for (const id of ["ab", "bc"]) {
      full[id].heat += heat[id];
      close("netM3S", net[id], 0);
    }
    for (const value of div) close("cellM3S", value, 0);
    close("wholeHeatKm3", metric(after, before), 0);
    // A cold donor on both sides of B/C and zero net volume mean zero initial heat.
    if (n === 0) assert.ok(Math.abs(heat.bc) < 1e-12);
    for (const x of ref) {
      x.velocity = projectSealedVelocitySeparable(x.grid, predict(x), dt, rho).velocity;
      x.temperature = createSealedThermalAdvection(x.grid, x.velocity).step(
        x.temperature,
        dt,
      ).temperatureK;
    }
    for (const [i, x] of local.entries()) {
      const {
        roomId: id,
        cellCount,
        originM: [xM],
      } = x.grid;
      const offset = graph.rooms.find((a) => a.roomId === id).offset;
      x.temperature = after.slice(offset, offset + cellCount);
      x.velocity = out.rooms.find((a) => a.roomId === id).velocitiesMps;
      const y = ref[!bc && i === 2 ? 1 : 0],
        shift = (xM - y.grid.originM[0]) * 2;
      close(
        "localHeatKm3",
        metric(x.temperature, before.slice(offset, offset + cellCount)),
        [-heat.ab, heat.ab - heat.bc, heat.bc][i],
      );
      x.temperature.forEach((v, j) => {
        const [a, b, c] = x.grid.cellCoordinates(j);
        close("temperatureK", v, y.temperature[y.grid.cellIndex(a + shift, b, c)]);
      });
      for (const axis of axes)
        x.velocity[axis].forEach((v, j) => {
          const [a, b, c] = x.grid.faceInfo(axis, j).coordinates;
          close("velocityMps", v, y.velocity[axis][y.grid.faceIndex(axis, a + shift, b, c)]);
        });
    }
  }
  assert.ok(full.ab.gross > 0 && full.ab.heat > 0);
  assert.ok(bc ? full.bc.gross > 0 && full.bc.heat > 0 : full.bc.gross === 0 && full.bc.heat === 0);
  // Absolute roundoff budgets: K, m/s, K m³ and m³/s respectively.
  for (const [quantity, value] of Object.entries(worst))
    assert.ok(value < 1e-10, `${quantity}: ${value}`);
  if (!bc) assert.ok(local[2].temperature.every((t) => Math.abs(t - 290) < 1e-10));
  return {
    bc,
    full,
    worst,
    finalRoomMeans: local.map((x) => x.temperature.reduce((a, b) => a + b) / x.temperature.length),
  };
}
test("fully open A-B-C matches a single sealed 3 m box at each coupled step", (t) => {
  t.diagnostic(JSON.stringify(trial(true)));
});
test("closing B-C isolates C and matches a sealed 2 m box plus an isolated 1 m box", (t) => {
  t.diagnostic(JSON.stringify(trial(false)));
});
