import test from "node:test";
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
  createSealedThermalAdvection,
  projectSealedVelocity,
  projectClosedInteriorFaceRatesReference,
  projectClosedInteriorMacVelocitiesReference,
  solveClosedInteriorCellPressure,
  MAX_PRESSURE_ITERATIONS,
  MAX_PRESSURE_FACE_VISITS,
} from "../../dist/packages/physics/src/index.js";

import { createFixedInteriorThermalReplayReference } from "../../dist/packages/simulation/src/index.js";

const axes = ["x", "y", "z"];
const rho = 1.2;
const dt = 0.1;

function box(widthM, depthM, heightM, cellSizeM) {
  const building = {
    schemaVersion: 1,
    id: "pressure-box",
    heightM,
    rooms: [{ id: "room", xM: 0, yM: 0, widthM, depthM }],
    openings: [],
  };
  const scenario = {
    schemaVersion: 1,
    buildingId: building.id,
    buildingKey: scenarioBuildingKey(building),
    roomTemperatures: [{ roomId: "room", temperatureK: 293.15 }],
    exteriorTemperatureK: 278.15,
    openingStates: [],
    mesh: { cellSizeM },
    time: { durationS: 1, maxStepS: 1 },
  };
  return createSealedMacGrid(building, scenario);
}

function near(a, b, tolerance = 1e-8) {
  assert.ok(Math.abs(a - b) <= tolerance, a + " != " + b);
}

function fieldNear(a, b, tolerance = 1e-8) {
  for (const axis of axes) a[axis].forEach((value, i) => near(value, b[axis][i], tolerance));
}

function norm(values) {
  return values.reduce((m, v) => Math.max(m, Math.abs(v)), 0);
}

function circulation(op) {
  const u = op.zeroFaceField();
  const g = op.grid;
  u.x[g.faceIndex("x", 1, 0, 0)] = 1;
  u.y[g.faceIndex("y", 1, 1, 0)] = 1;
  u.x[g.faceIndex("x", 1, 1, 0)] = -1;
  u.y[g.faceIndex("y", 0, 1, 0)] = -1;
  return u;
}

function nonuniform(op) {
  const u = op.zeroFaceField();
  for (const axis of axes) {
    for (let i = 0; i < u[axis].length; i++) {
      if (op.grid.faceInfo(axis, i).boundary === "interior") {
        u[axis][i] = (((i * 13 + axis.charCodeAt(0)) % 23) - 11) / 7;
      }
    }
  }
  return u;
}

function checkProjection(op, input, result) {
  const d = result.diagnostics;
  const before = op.divergence(input);
  const after = op.divergence(result.velocity);
  const aq = op.negativeLaplacian(result.correctionPotentialM2S);
  const residual = before.map((v, i) => -v - aq[i]);
  near(norm(after), d.finalMaxDivergencePerS, 1e-12);
  near(norm(residual), d.maxTrueResidualPerS, 1e-12);
  after.forEach((v, i) => near(v, -residual[i], 1e-9));
  assert.ok(norm(after) <= d.tolerancePerS);
  assert.ok(norm(residual) <= d.tolerancePerS);
  near(d.pressureMeanPa, 0);
  near(d.volumeImbalanceM3S, 0, 1e-9);
  assert.ok(d.finalKineticEnergyJ <= d.initialKineticEnergyJ * (1 + 1e-10));
  for (const axis of axes) {
    for (let i = 0; i < result.velocity[axis].length; i++) {
      if (op.grid.faceInfo(axis, i).boundary === "sealed") {
        assert.equal(result.velocity[axis][i], 0);
      }
    }
  }
}

test("zero and already solenoidal fields need no pressure correction, including one cell", () => {
  for (const grid of [box(2, 2, 1, 1), box(2, 2, 1, 10)]) {
    const op = createSealedMacOperators(grid);
    const zero = op.zeroFaceField();
    const result = projectSealedVelocity(grid, zero, dt, rho);
    assert.deepEqual(result.velocity, zero);
    assert.deepEqual(result.pressurePa, new Float64Array(grid.cellCount));
    assert.equal(result.diagnostics.iterations, 0);
    assert.equal(result.diagnostics.finalMaxDivergencePerS, 0);
    assert.notEqual(result.velocity.x, zero.x);
  }
  const grid = box(2, 2, 1, 1);
  const op = createSealedMacOperators(grid);
  const u = circulation(op);
  const result = projectSealedVelocity(grid, u, dt, rho);
  assert.deepEqual(result.velocity, u);
  assert.equal(result.diagnostics.iterations, 0);
  assert.equal(result.diagnostics.initialKineticEnergyJ, result.diagnostics.finalKineticEnergyJ);
  checkProjection(op, u, result);
});

test("two-cell analytic predictor is removed with the correct pressure sign and scale", () => {
  const grid = box(1, 0.3, 0.4, 0.5);
  const op = createSealedMacOperators(grid);
  const u = op.zeroFaceField();
  u.x[grid.faceIndex("x", 1, 0, 0)] = 0.8;
  const result = projectSealedVelocity(grid, u, dt, rho);
  near(result.correctionPotentialM2S[0], -0.2);
  near(result.correctionPotentialM2S[1], 0.2);
  near(result.pressurePa[0], -2.4);
  near(result.pressurePa[1], 2.4);
  fieldNear(result.velocity, op.zeroFaceField());
  assert.equal(result.diagnostics.iterations, 1);
  checkProjection(op, u, result);
});

test("anisotropic three-dimensional manufactured pressure is recovered", (t) => {
  const grid = box(4, 3, 2.6, 0.7);
  const op = createSealedMacOperators(grid);
  const q = Float64Array.from({ length: grid.cellCount }, (_, index) => {
    const [i, j, k] = grid.cellCoordinates(index);
    const [nx, ny, nz] = grid.shape;
    return (
      Math.cos((Math.PI * (i + 0.5)) / nx) *
      Math.cos((Math.PI * (j + 0.5)) / ny) *
      Math.cos((Math.PI * (k + 0.5)) / nz)
    );
  });
  const u = op.gradient(q);
  const result = projectSealedVelocity(grid, u, dt, rho);
  result.pressurePa.forEach((v, i) => near(v, (rho / dt) * q[i]));
  fieldNear(result.velocity, op.zeroFaceField());
  checkProjection(op, u, result);
  t.diagnostic(JSON.stringify({ kind: "pressure-manufactured-3d", ...result.diagnostics }));
});

test("projection preserves circulation and removes only the gradient component", () => {
  const grid = box(3, 3, 1, 1);
  const op = createSealedMacOperators(grid);
  const v = circulation(op);
  const q = Float64Array.from({ length: grid.cellCount }, (_, i) => ((i * 7) % 9) - 4);
  const gradient = op.gradient(q);
  const u = op.zeroFaceField();
  for (const axis of axes) {
    for (let i = 0; i < u[axis].length; i++) u[axis][i] = v[axis][i] + gradient[axis][i];
  }
  const result = projectSealedVelocity(grid, u, dt, rho);
  fieldNear(result.velocity, v);
  result.correctionPotentialM2S.forEach((value, i) => near(value, q[i]));
  checkProjection(op, u, result);
});

test("nonuniform 3D projection verifies balance, residual, orthogonality and replay", (t) => {
  const grid = box(4, 3, 2.6, 0.7);
  const op = createSealedMacOperators(grid);
  const u = nonuniform(op);
  const original = Object.fromEntries(axes.map((axis) => [axis, new Float64Array(u[axis])]));
  const result = projectSealedVelocity(grid, u, dt, rho);
  const repeated = projectSealedVelocity(grid, u, dt, rho);
  assert.deepEqual(repeated, result);
  assert.deepEqual(u, original);
  checkProjection(op, u, result);
  const grad = op.gradient(result.correctionPotentialM2S);
  let inner = 0;
  for (const axis of axes) {
    for (let i = 0; i < grad[axis].length; i++) {
      inner += grid.cellVolumeM3 * result.velocity[axis][i] * grad[axis][i];
    }
  }
  near(inner, 0, 1e-9);
  const again = projectSealedVelocity(grid, result.velocity, dt, rho);
  fieldNear(again.velocity, result.velocity);
  checkProjection(op, result.velocity, again);
  assert.ok(
    Math.abs(again.diagnostics.rhsMeanCorrectionPerS) <=
      again.diagnostics.rhsCompatibilityTolerancePerS,
  );
  t.diagnostic(JSON.stringify({ kind: "pressure-reprojection", ...again.diagnostics }));
  t.diagnostic(JSON.stringify({ kind: "pressure-nonuniform-3d", ...result.diagnostics }));
});

test("time and density scale pressure but not the corrected velocity", () => {
  const grid = box(3, 2, 1, 0.5);
  const op = createSealedMacOperators(grid);
  const u = nonuniform(op);
  const a = projectSealedVelocity(grid, u, 0.1, 1);
  const b = projectSealedVelocity(grid, u, 0.2, 4);
  assert.deepEqual(a.velocity, b.velocity);
  assert.deepEqual(a.correctionPotentialM2S, b.correctionPotentialM2S);
  a.pressurePa.forEach((v, i) => near(b.pressurePa[i], 2 * v));
});

test("independent continuous predictor shows second-order pressure convergence", (t) => {
  const errors = [];
  for (const n of [8, 16, 32]) {
    const grid = box(1, 0.01, 0.01, 1 / n);
    const op = createSealedMacOperators(grid);
    const u = op.zeroFaceField();
    for (let j = 1; j < n; j++) u.x[j] = -Math.PI * Math.sin((Math.PI * j) / n);
    const result = projectSealedVelocity(grid, u, dt, rho);
    const factor = Math.PI / (2 * n * Math.sin(Math.PI / (2 * n)));
    let error = 0;
    result.correctionPotentialM2S.forEach((value, i) => {
      const exact = Math.cos((Math.PI * (i + 0.5)) / n);
      near(value, factor * exact);
      error += (value - exact) ** 2;
    });
    errors.push(Math.sqrt(error / n));
    checkProjection(op, u, result);
  }
  const ratios = [errors[0] / errors[1], errors[1] / errors[2]];
  t.diagnostic(JSON.stringify({ kind: "pressure-spatial", n: [8, 16, 32], errors, ratios }));
  for (const ratio of ratios) assert.ok(ratio >= 3.5 && ratio <= 4.5);
});

test("invalid inputs, leaks, nonconvergence and work exhaustion fail without mutation", () => {
  const grid = box(4, 3, 2.6, 0.7);
  const op = createSealedMacOperators(grid);
  const u = nonuniform(op);
  const original = Object.fromEntries(axes.map((axis) => [axis, new Float64Array(u[axis])]));
  for (const invalid of [0, -1, NaN, Infinity, Number.MIN_VALUE]) {
    assert.throws(() => projectSealedVelocity(grid, u, invalid, rho));
    assert.throws(() => projectSealedVelocity(grid, u, dt, invalid));
  }
  for (const options of [
    { maxIterations: 0 },
    { maxIterations: MAX_PRESSURE_ITERATIONS + 1 },
    { maxFaceVisits: MAX_PRESSURE_FACE_VISITS + 1 },
    { maxFaceVisits: NaN },
  ]) {
    assert.throws(() => projectSealedVelocity(grid, u, dt, rho, options));
  }
  assert.throws(
    () => projectSealedVelocity(grid, u, dt, rho, { maxIterations: 1 }),
    /did not converge/,
  );
  assert.throws(() => projectSealedVelocity(grid, u, dt, rho, { maxFaceVisits: 1 }), /budget/);
  assert.deepEqual(u, original);
  const leak = op.zeroFaceField();
  leak.x[0] = 0.01;
  assert.throws(() => projectSealedVelocity(grid, leak, dt, rho), /sealed boundary/);
  leak.x[0] = 0;
  leak.x[1] = NaN;
  assert.throws(() => projectSealedVelocity(grid, leak, dt, rho), /Nonfinite/);
});

test("result arrays are independent, with frozen records", () => {
  const grid = box(2, 2, 1, 1);
  const op = createSealedMacOperators(grid);
  const u = nonuniform(op);
  const a = projectSealedVelocity(grid, u, dt, rho);
  const expected = projectSealedVelocity(grid, u, dt, rho);
  assert.ok(Object.isFrozen(a) && Object.isFrozen(a.velocity) && Object.isFrozen(a.diagnostics));
  a.velocity.x.fill(999);
  a.pressurePa.fill(999);
  a.correctionPotentialM2S.fill(999);
  assert.deepEqual(projectSealedVelocity(grid, u, dt, rho), expected);
});

test("the sealed MAC box preserves cross-room circulation only for a fully open partition", () => {
  const mesh = box(2, 1, 1, 0.5),
    op = createSealedMacOperators(mesh);
  const building = {
    schemaVersion: 1,
    id: "two-room-equivalent",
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
        widthM: 1,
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
    openingStates: [{ openingId: "ab", mode: "hinged", angleRad: Math.PI / 2, shutter: null }],
    mesh: { cellSizeM: 0.5 },
    time: { durationS: 1, maxStepS: 0.1 },
  };
  const topology = createFixedInteriorDoorTopology(building, scenario);
  const graph = createFixedInteriorCellGraph(topology);
  // Room-major graph IDs versus one-box IDs: split the x index in halves.
  const xyz = (i) => [(i % 2) + 2 * Math.floor(i / 8), (i >> 1) % 2, (i >> 2) % 2];
  const macCell = (i) => mesh.cellIndex(...xyz(i));
  const mapFace = ({ axis, plusCell }) => mesh.faceIndex(axis, ...xyz(plusCell));

  // Add circulation on a 2-by-2 loop spanning the removed wall.
  const cycle = op.zeroFaceField();
  cycle.x[mesh.faceIndex("x", 2, 0, 0)] = 1;
  cycle.y[mesh.faceIndex("y", 2, 1, 0)] = 1;
  cycle.x[mesh.faceIndex("x", 2, 1, 0)] = -1;
  cycle.y[mesh.faceIndex("y", 1, 1, 0)] = -1;
  assert.ok(op.divergence(cycle).every((x) => x === 0));
  // The alternating mode on this four-cell loop satisfies A'=-4 A:
  // each cell has one incoming opposite perturbation, and q/V = 2 s^-1.
  const loopRates = Float64Array.from(
    graph.edges(),
    (e) => cycle[e.axis][mapFace(e)] * graph.faceAreaM2,
  );
  const onLoop = (i) => {
    const [x, y, z] = xyz(i);
    return z === 0 && (x === 1 || x === 2) && (y === 0 || y === 1);
  };
  const loopInitial = Float64Array.from({ length: graph.cellCount }, (_, i) => {
    const [x, y] = xyz(i);
    return onLoop(i) ? 300 + 20 * ((x + y) % 2 ? 1 : -1) : 300;
  });
  const errors = [];
  for (const steps of [8, 16, 32]) {
    const replay = createFixedInteriorThermalReplayReference(topology, 0.5 / steps, loopRates);
    let s = replay.start(loopInitial);
    for (let i = 0; i < steps; i++) s = replay.advance(s).snapshot;
    const final = loopInitial.map((t) => 300 + (t - 300) * Math.exp(-2));
    errors.push(Math.max(...s.temperatureK.map((t, i) => Math.abs(t - final[i]))));
    for (let i = 0; i < loopInitial.length; i++)
      if (!onLoop(i)) assert.equal(s.temperatureK[i], 300);
  }
  assert.ok(errors[0] / errors[1] > 1.9 && errors[0] / errors[1] < 2.2);
  assert.ok(errors[1] / errors[2] > 1.9 && errors[1] / errors[2] < 2.2);
  console.log(
    JSON.stringify({ kind: "thermal-replay-loop-temporal", steps: [8, 16, 32], errorsK: errors }),
  );
  const potential = Float64Array.from({ length: graph.cellCount }, (_, i) => ((i * 3) % 17) / 10);
  const gradient = op.gradient(potential);
  const predictor = op.zeroFaceField();
  for (const axis of axes) predictor[axis].set(cycle[axis].map((x, i) => x + gradient[axis][i]));
  const div = op.divergence(predictor);
  const rhs = Float64Array.from(
    { length: graph.cellCount },
    (_, i) => -div[macCell(i)] * graph.cellVolumeM3,
  );
  const reference = solveClosedInteriorCellPressure(graph, rhs, dt, rho);
  const mac = projectSealedVelocity(mesh, predictor, dt, rho);
  fieldNear(mac.velocity, cycle, 1e-8);
  for (const [i, p] of reference.pressurePa.entries())
    near(p, mac.pressurePa[macCell(i)] - mac.pressurePa[macCell(0)], 1e-7);
  for (const edge of graph.edges()) {
    const { axis, minusCell, plusCell } = edge;
    const i = mapFace(edge);
    const correction =
      ((dt / rho) * (reference.pressurePa[minusCell] - reference.pressurePa[plusCell])) /
      graph.centerDistanceM;
    near(predictor[axis][i] + correction, mac.velocity[axis][i], 1e-8);
  }
  assert.ok(mac.diagnostics.finalKineticEnergyJ > 0);

  const closedTopology = createFixedInteriorDoorTopology(building, {
    ...scenario,
    openingStates: [{ openingId: "ab", mode: "closed", angleRad: 0, shutter: null }],
  });
  const closed = createFixedInteriorCellGraph(closedTopology);
  const partitionFaces = [...graph.edges()].filter((e) => e.openingId === "ab").map(mapFace);
  assert.equal(partitionFaces.length, 4);
  const sealedPartitionInput = { x: cycle.x.slice(), y: cycle.y.slice(), z: cycle.z.slice() };
  for (const i of partitionFaces) sealedPartitionInput.x[i] = 0;
  const closedDiv = op.divergence(sealedPartitionInput);
  const closedRhs = Float64Array.from(
    { length: closed.cellCount },
    (_, i) => -closedDiv[macCell(i)] * closed.cellVolumeM3,
  );
  assert.ok(norm(closedRhs) > 0);
  const closedReference = solveClosedInteriorCellPressure(closed, closedRhs, dt, rho);
  assert.deepEqual(
    closedReference.components.map((e) => [e.referenceCell, e.cellCount]),
    [
      [0, 8],
      [8, 8],
    ],
  );
  const sealedPartitionResult = {
    x: sealedPartitionInput.x.slice(),
    y: sealedPartitionInput.y.slice(),
    z: sealedPartitionInput.z.slice(),
  };
  for (const edge of closed.edges()) {
    assert.equal(edge.openingId, null);
    sealedPartitionResult[edge.axis][mapFace(edge)] +=
      ((dt / rho) *
        (closedReference.pressurePa[edge.minusCell] - closedReference.pressurePa[edge.plusCell])) /
      closed.centerDistanceM;
  }
  assert.ok(norm(op.divergence(sealedPartitionResult)) < 1e-10);
  assert.ok(partitionFaces.every((i) => sealedPartitionResult.x[i] === 0));
  for (const [top, first, expected] of [
    [graph, predictor, mac.velocity],
    [closed, sealedPartitionInput, sealedPartitionResult],
  ]) {
    const rates = Float64Array.from(top.edges(), (e) => first[e.axis][mapFace(e)] * top.faceAreaM2);
    const original = rates.slice();
    const projected = projectClosedInteriorFaceRatesReference(top, rates, dt, rho);
    assert.deepEqual(rates, original);
    assert.ok(norm(projected.correctedOutwardM3PerS) < 1e-10);
    for (const [i, e] of [...top.edges()].entries())
      near(projected.correctedM3PerS[i] / top.faceAreaM2, expected[e.axis][mapFace(e)], 1e-8);
  }
  assert.throws(
    () =>
      projectClosedInteriorFaceRatesReference(
        closed,
        new Float64Array([...graph.edges()].length),
        dt,
        rho,
      ),
    /real oriented edge/,
  );
  // Preserve the shared door-normal velocity from the previous projection.
  // Buoyancy only adds an acceleration to interior vertical room faces.
  const buoyancy = {
    referenceTemperatureK: 300,
    densityKgM3: rho,
    thermalExpansionPerK: 1 / 300,
    gravityMps2: 9.81,
  };
  const fixedRoomMesh = box(1, 1, 1, 0.5),
    force = createSealedBuoyancy(fixedRoomMesh, buoyancy);
  const mach = createSealedMacOperators(fixedRoomMesh),
    wholeBuoyancy = createSealedBuoyancy(mesh, buoyancy);
  const changes = [];
  for (const [grid, geo, isOpen, uniform] of [
    [graph, topology, true, false],
    [closed, closedTopology, false, false],
    [graph, topology, true, true],
  ]) {
    const stepDt = 0.125,
      steps = 8,
      addresses = [...grid.edgesWithMacAddresses()];
    const warmCold = Float64Array.from({ length: graph.cellCount }, (_, i) =>
      uniform ? 305 : i < 8 ? 310 : 290,
    );
    let next = warmCold,
      wholeT = new Float64Array(graph.cellCount),
      wholeU = op.zeroFaceField();
    warmCold.forEach((t, i) => {
      wholeT[macCell(i)] = t;
    });
    let fields = grid.rooms.map(({ roomId }) => ({ roomId, velocitiesMps: mach.zeroFaceField() }));
    let doorAbsolute = 0,
      netDoorMax = 0,
      maxCFL = 0,
      independentDifferenceK = 0;
    for (let i = 0; i < steps; i++) {
      const temperatureBefore = next;
      const predicted = fields.map(({ roomId, velocitiesMps }, j) => {
        const { offset, cellCount } = grid.rooms[j];
        const src = force.acceleration(
          temperatureBefore.slice(offset, offset + cellCount),
        ).accelerationMps2;
        return {
          roomId,
          velocitiesMps: {
            x: velocitiesMps.x.slice(),
            y: velocitiesMps.y.slice(),
            z: velocitiesMps.z.map((u, k) => u + stepDt * src.z[k]),
          },
        };
      });
      const proj = projectClosedInteriorMacVelocitiesReference(geo, predicted, stepDt, rho);
      fields = proj.rooms;
      const rates = proj.correctedM3PerS;
      const result = advectClosedInteriorTemperatureReference(
        grid,
        rates,
        temperatureBefore,
        stepDt,
      );
      next = result.temperatureK;
      maxCFL = Math.max(maxCFL, result.maxCourant);
      let netDoor = 0,
        energy = 0;
      const divergence = new Float64Array(grid.cellCount);
      for (const [j, { edge: e, aliases }] of addresses.entries()) {
        const q = rates[j];
        divergence[e.minusCell] += q;
        divergence[e.plusCell] -= q;
        if (e.openingId === null) continue;
        const values = aliases.map(
          ({ roomId, axis, index }) =>
            fields.find((f) => f.roomId === roomId).velocitiesMps[axis][index],
        );
        assert.equal(values[0], values[1]);
        near(values[0] * grid.faceAreaM2, q, 1e-14);
        doorAbsolute += Math.abs(q) * stepDt;
        netDoor += q;
        energy += q * temperatureBefore[q >= 0 ? e.minusCell : e.plusCell] * stepDt;
      }
      assert.ok(divergence.every((q) => Math.abs(q) < 1e-12));
      near(netDoor, 0, 1e-12);
      netDoorMax = Math.max(netDoorMax, Math.abs(netDoor));
      const hotChange =
        next.slice(0, 8).reduce((a, b, j) => a + b - temperatureBefore[j], 0) * grid.cellVolumeM3;
      near(hotChange, -energy, 1e-10);
      near(
        next.reduce((a, b) => a + b, 0),
        warmCold.reduce((a, b) => a + b, 0),
        1e-10,
      );
      if (isOpen) {
        const wholeForce = wholeBuoyancy.step(wholeU, wholeT, stepDt);
        wholeU = projectSealedVelocity(mesh, wholeForce.velocity, stepDt, rho).velocity;
        wholeT = createSealedThermalAdvection(mesh, wholeU).step(wholeT, stepDt).temperatureK;
        for (const [j, { edge: e }] of addresses.entries())
          near(rates[j] / grid.faceAreaM2, wholeU[e.axis][mapFace(e)], 1e-10);
        next.forEach((t, j) => {
          independentDifferenceK = Math.max(
            independentDifferenceK,
            Math.abs(t - wholeT[macCell(j)]),
          );
          near(t, wholeT[macCell(j)], 1e-10);
        });
      }
      if (!isOpen || uniform) {
        assert.ok(rates.every((q) => Math.abs(q) < 1e-12));
        next.forEach((t, j) => near(t, warmCold[j], 1e-12));
      }
    }
    const hotLoss =
      next.slice(0, 8).reduce((a, b, i) => a + warmCold[i] - b, 0) * grid.cellVolumeM3;
    if (isOpen && !uniform) {
      assert.ok(doorAbsolute > 0.005);
      assert.ok(hotLoss > 0.02);
    } else {
      near(doorAbsolute, 0, 1e-12);
      near(hotLoss, 0, 1e-12);
    }
    changes.push({
      isOpen,
      uniform,
      steps,
      doorVolumeM3: doorAbsolute,
      netDoorMaxM3S: netDoorMax,
      hotLossKTimesM3: hotLoss,
      maxCFL,
      independentDifferenceK,
    });
  }
  console.log(JSON.stringify({ kind: "interior-buoyancy-chain", changes }));
  // Thermal bridge: transport one donor sample per corrected physical edge,
  // then compare against the established single-box MAC donor-cell step.
  // The cut box is an independent advection oracle only because its four
  // interface face velocities are exactly zero after the graph projection.
  const temperature = Float64Array.from({ length: graph.cellCount }, (_, i) => (i < 8 ? 320 : 280));
  const wideTemperature = new Float64Array(graph.cellCount);
  for (const [i, t] of temperature.entries()) wideTemperature[macCell(i)] = t;
  const thermalDt = 0.125;
  for (const [top, geom, seedField, faceField, open] of [
    [graph, topology, predictor, mac.velocity, true],
    [closed, closedTopology, sealedPartitionInput, sealedPartitionResult, false],
  ]) {
    const roomFields = new Map(
      geom.rooms.map(({ id }) => [
        id,
        { x: new Float64Array(12), y: new Float64Array(12), z: new Float64Array(12) },
      ]),
    );
    const addresses = [...top.edgesWithMacAddresses()];
    for (const { edge, aliases } of addresses)
      for (const { roomId, axis, index } of aliases)
        roomFields.get(roomId)[axis][index] = seedField[axis][mapFace(edge)];
    const flow = projectClosedInteriorMacVelocitiesReference(
      geom,
      Array.from(roomFields, ([roomId, velocitiesMps]) => ({ roomId, velocitiesMps })),
      dt,
      rho,
    );
    const original = temperature.slice(),
      beforeRates = flow.correctedM3PerS.slice();
    const update = advectClosedInteriorTemperatureReference(
      top,
      flow.correctedM3PerS,
      temperature,
      thermalDt,
    );
    const next = update.temperatureK;
    assert.deepEqual(temperature, original);
    assert.deepEqual(flow.correctedM3PerS, beforeRates);
    assert.ok(update.maxCourant <= 0.25 + 1e-12);
    assert.deepEqual(
      advectClosedInteriorTemperatureReference(top, flow.correctedM3PerS, temperature, 0)
        .temperatureK,
      original,
    );
    let doorNetKTimesM3 = 0;
    for (const [i, { edge: e }] of addresses.entries()) {
      const q = flow.correctedM3PerS[i];
      const donor = q >= 0 ? e.minusCell : e.plusCell;
      const deltaKTimesM3 = q * temperature[donor] * thermalDt;
      if (e.openingId !== null) doorNetKTimesM3 += deltaKTimesM3;
    }
    const reference = createSealedThermalAdvection(mesh, faceField).step(
      wideTemperature,
      thermalDt,
    );
    for (const [i, t] of next.entries()) near(t, reference.temperatureK[macCell(i)], 1e-8);
    near(
      (next.slice(0, 8).reduce((a, b) => a + b, 0) - 8 * 320) * top.cellVolumeM3,
      -doorNetKTimesM3,
      1e-8,
    );
    near(
      (next.slice(8).reduce((a, b) => a + b, 0) - 8 * 280) * top.cellVolumeM3,
      doorNetKTimesM3,
      1e-8,
    );
    near(doorNetKTimesM3, open ? 1.25 : 0, 1e-8); // (320-280)*0.25*.125
    // Four successive states with fixed carrier; replay a mid-run JSON checkpoint.
    const replay = createFixedInteriorThermalReplayReference(geom, thermalDt, flow.correctedM3PerS);
    const start = replay.start(temperature);
    let cursor = start,
      wide = wideTemperature;
    const steps = [];
    for (let i = 0; i < 4; i++) {
      const row = replay.advance(cursor);
      cursor = row.snapshot;
      steps.push(row);
      wide = createSealedThermalAdvection(mesh, faceField).step(wide, thermalDt).temperatureK;
      near(row.elapsedS, thermalDt * (i + 1), 1e-14);
      for (const [j, t] of cursor.temperatureK.entries()) near(t, wide[macCell(j)], 1e-8);
      near(
        row.rooms.reduce((sum, room) => sum + room.advectedIntoJ, 0),
        0,
        1e-9,
      );
      assert.ok(row.rooms.every((room) => Math.abs(room.defectJ) < 1e-8));
    }
    const restored = replay.restore(JSON.parse(JSON.stringify(steps[1].snapshot)));
    assert.deepEqual(replay.advance(restored), steps[2]);
    assert.deepEqual(replay.advance(replay.advance(restored).snapshot), steps[3]);
    assert.deepEqual(start.temperatureK, Array.from(temperature));
    const steady = createFixedInteriorThermalReplayReference(
      geom,
      thermalDt,
      new Float64Array(addresses.length),
    );
    const restRow = steady.advance(steady.start(temperature));
    assert.deepEqual(restRow.snapshot.temperatureK, start.temperatureK);
    assert.ok(restRow.rooms.every((r) => r.advectedIntoJ === 0 && r.defectJ === 0));
    assert.throws(() => replay.restore({ ...start, step: 0.5 }), /replay step/);
    assert.throws(() => replay.restore({ ...start, schema: 2 }), /does not match/);
    const broken = [...start.temperatureK];
    broken[0] = Number.NaN;
    assert.throws(() => replay.restore({ ...start, temperatureK: broken }), /temperature field/i);
    assert.throws(
      () => replay.start(new Float64Array(graph.cellCount).fill(Number.MAX_VALUE)),
      /thermal energy/i,
    );
    assert.throws(() => replay.advance({ ...start, step: Number.MAX_SAFE_INTEGER }), /replay step/);
    const otherTime = createFixedInteriorThermalReplayReference(
      geom,
      thermalDt / 2,
      flow.correctedM3PerS,
    );
    assert.throws(() => otherTime.restore(start), /does not match/);

    if (open) {
      assert.throws(() => steady.restore(start), /does not match/);
      assert.throws(
        () => createFixedInteriorThermalReplayReference(geom, 0.75, flow.correctedM3PerS),
        /CFL/,
      );
      assert.ok(steps[0].rooms[0].advectedIntoJ < 0);
    } else {
      assert.ok(steps.every((row) => row.rooms.every((r) => r.advectedIntoJ === 0)));
    }
    if (open) {
      assert.throws(
        () =>
          advectClosedInteriorTemperatureReference(top, flow.correctedM3PerS, temperature, 0.75),
        /CFL/,
      );
      const unbalanced = new Float64Array(addresses.length);
      unbalanced[addresses.findIndex(({ edge }) => edge.openingId !== null)] = 0.25;
      assert.throws(
        () => advectClosedInteriorTemperatureReference(top, unbalanced, temperature, thermalDt),
        /balanced carrier/,
      );
      assert.throws(
        () =>
          advectClosedInteriorTemperatureReference(
            top,
            unbalanced.slice(1),
            temperature,
            thermalDt,
          ),
        /actual edge/,
      );
    }
    for (const t of next) assert.ok(t >= 280 - 1e-8 && t <= 320 + 1e-8);
  }

  const wrongGeometry = projectSealedVelocity(mesh, sealedPartitionInput, dt, rho);
  assert.ok(Math.max(...partitionFaces.map((i) => Math.abs(wrongGeometry.velocity.x[i]))) > 0.1);
});
