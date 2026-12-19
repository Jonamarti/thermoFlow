import test from "node:test";
import assert from "node:assert/strict";
import { scenarioBuildingKey } from "../../dist/packages/domain/src/index.js";
import { createSealedMacGrid } from "../../dist/packages/mesh/src/index.js";
import {
  createSealedMacOperators,
  createSealedViscosity,
  projectSealedVelocityFastSeparable,
} from "../../dist/packages/physics/src/index.js";

const axes = ["x", "y", "z"];
const nu = 0.01;
const rho = 1.2;
const endTime = 1 / 32;
const f = (s) => (s * (1 - s)) ** 4;
const fpp = (s) => 12 * (s * (1 - s)) ** 2 * (1 - 2 * s) ** 2 - 8 * (s * (1 - s)) ** 3;
const gPrime = (s) => 2 * s - 6 * s ** 2 + 4 * s ** 3;
const gInt = (s) => s ** 3 / 3 - s ** 4 / 2 + s ** 5 / 5;
const maxAbs = (x) => x.reduce((m, v) => Math.max(m, Math.abs(v)), 0);

function probe(n, dt, closure) {
  const h = 1 / n;
  const scale = (nu * dt) / h ** 2;
  const mass = rho * h ** 3;
  const building = {
    schemaVersion: 1,
    id: "transient-wall-control",
    heightM: 1,
    rooms: [{ id: "cube", xM: 0, yM: 0, widthM: 1, depthM: 1 }],
    openings: [],
  };
  const grid = createSealedMacGrid(building, {
    schemaVersion: 1,
    buildingId: building.id,
    buildingKey: scenarioBuildingKey(building),
    roomTemperatures: [{ roomId: "cube", temperatureK: 293.15 }],
    exteriorTemperatureK: 278.15,
    openingStates: [],
    mesh: { cellSizeM: h },
    time: { durationS: endTime, maxStepS: dt },
  });
  const mac = createSealedMacOperators(grid);
  const viscosity = createSealedViscosity(grid, nu, rho);
  const initial = mac.zeroFaceField();
  const forcing = mac.zeroFaceField();
  const cells = {};
  const mean = (fn, j) => (fn((j + 1) * h) - fn(j * h)) / h;
  for (const [normal, axis] of axes.entries()) {
    cells[axis] = [];
    for (let i = 0; i < initial[axis].length; i++) {
      const face = grid.faceInfo(axis, i);
      if (face.boundary === "sealed") continue;
      const coords = face.coordinates;
      const normalWalls = Number(coords[normal] === 1) + Number(coords[normal] === n - 1);
      const nearWalls = [];
      for (let offset = 0; offset < 3; offset++) {
        if (offset === normal || (coords[offset] !== 0 && coords[offset] !== n - 1)) continue;
        const neighbor = [...coords];
        neighbor[offset] += coords[offset] === 0 ? 1 : -1;
        nearWalls.push(grid.faceIndex(axis, ...neighbor));
      }
      cells[axis].push({
        i,
        normalWalls,
        nearWalls,
        yWall: normal !== 1 && (coords[1] === 0 || coords[1] === n - 1),
      });
      if (axis === "y") continue;
      // Curl of (0, -f(x)g(y)f(z), 0). Exact face-area integrals preserve MAC divergence.
      const tangential = coords[axis === "x" ? 2 : 0];
      const y = coords[1];
      const x = coords[normal] * h;
      const common = axis === "x" ? 512 : -512;
      initial[axis][i] = common * f(x) * mean(f, tangential) * mean(gInt, y);
      const viscous =
        common *
        nu *
        (fpp(x) * mean(f, tangential) * mean(gInt, y) +
          f(x) * mean(fpp, tangential) * mean(gInt, y) +
          f(x) * mean(f, tangential) * mean(gPrime, y));
      // u(t)=exp(-t) u(0); force = -u - nu Delta u, with zero exact pressure.
      forcing[axis][i] = -initial[axis][i] - viscous;
    }
  }
  assert.ok(maxAbs(mac.divergence(initial)) < 5e-11);
  assert.ok(maxAbs(mac.divergence(forcing)) < 5e-11);
  const energy = (u) =>
    (axes.reduce((v, a) => v + u[a].reduce((s, x) => s + x ** 2, 0), 0) * mass) / 2;
  let u = initial;
  let maxProjectedDivergence = 0;
  let maxPredictedDivergence = 0;
  let maxResidual = 0;
  let maxImpulseError = 0;
  for (let step = 0; step < endTime / dt; step++) {
    const predictor = viscosity.step(u, dt).velocity;
    for (const axis of axes) {
      let cellDelta = 0;
      let wallImpulse = 0;
      for (const { i, normalWalls, nearWalls } of cells[axis]) {
        const old = u[axis][i];
        let wallRate = -normalWalls * old;
        for (const j of nearWalls) {
          if (closure === "quadratic-means") {
            predictor[axis][i] += scale * (-1.5 * old + 0.5 * u[axis][j]);
            wallRate += -3.5 * old + 0.5 * u[axis][j];
          } else {
            wallRate += -2 * old;
          }
        }
        wallImpulse += mass * scale * wallRate;
        cellDelta += mass * (predictor[axis][i] - old);
      }
      maxImpulseError = Math.max(maxImpulseError, Math.abs(cellDelta - wallImpulse));
    }
    assert.ok(energy(predictor) <= energy(u) + 1e-14);
    for (const axis of axes)
      for (const { i } of cells[axis]) {
        predictor[axis][i] += dt * Math.exp(-step * dt) * forcing[axis][i];
      }
    const p = projectSealedVelocityFastSeparable(grid, predictor, dt, rho, {
      absoluteToleranceCapPerS: 5e-11,
    });
    maxPredictedDivergence = Math.max(maxPredictedDivergence, maxAbs(mac.divergence(predictor)));
    maxProjectedDivergence = Math.max(maxProjectedDivergence, p.diagnostics.finalMaxDivergencePerS);
    maxResidual = Math.max(maxResidual, p.diagnostics.maxTrueResidualPerS);
    assert.ok(energy(p.velocity) <= energy(predictor) + 1e-14);
    for (const axis of axes)
      for (let i = 0; i < p.velocity[axis].length; i++) {
        if (grid.faceInfo(axis, i).boundary === "sealed") assert.equal(p.velocity[axis][i], 0);
      }
    u = p.velocity;
  }
  let squaredError = 0;
  let maxError = 0;
  let wallSquares = 0;
  let wallCount = 0;
  let count = 0;
  for (const axis of axes)
    for (const { i, yWall } of cells[axis]) {
      const error = u[axis][i] - Math.exp(-endTime) * initial[axis][i];
      assert.ok(Number.isFinite(error));
      squaredError += error ** 2;
      maxError = Math.max(maxError, Math.abs(error));
      count++;
      if (yWall) {
        wallCount++;
        wallSquares += error ** 2;
      }
    }
  assert.ok(maxProjectedDivergence < 5e-11);
  assert.ok(maxResidual < 5e-11);
  assert.ok(maxImpulseError < 1e-13);
  return {
    n,
    dt,
    closure,
    rms: Math.sqrt(squaredError / count),
    maxError,
    yWallRms: Math.sqrt(wallSquares / wallCount),
    maxPredictedDivergence,
    maxProjectedDivergence,
    maxResidual,
    maxImpulseError,
  };
}

test("forced sealed MAC transient separates wall closure, spatial and temporal effects", (t) => {
  const results = [];
  for (const closure of ["odd-ghost", "quadratic-means"]) {
    for (const n of [4, 8, 16]) results.push(probe(n, 1 / 512, closure));
    results.push(probe(16, 1 / 1024, closure));
  }
  const at = (closure, n, dt) =>
    results.find((r) => r.closure === closure && r.n === n && r.dt === dt);
  const old = at("odd-ghost", 16, 1 / 512);
  const next = at("quadratic-means", 16, 1 / 512);
  assert.ok(next.yWallRms < old.yWallRms && next.rms < old.rms);
  // Refine space and time independently. These bounds describe this
  // manufactured case only, not a physical model or a convergence order.
  for (const closure of ["odd-ghost", "quadratic-means"]) {
    const coarse = at(closure, 8, 1 / 512);
    const fine = at(closure, 16, 1 / 512);
    const halfStep = at(closure, 16, 1 / 1024);
    assert.ok(fine.rms < coarse.rms);
    assert.ok(Math.abs(halfStep.rms - fine.rms) < coarse.rms - fine.rms);
  }
  assert.ok(at("quadratic-means", 4, 1 / 512).rms > at("odd-ghost", 4, 1 / 512).rms);
  t.diagnostic(
    JSON.stringify({
      kind: "manufactured-transient-wall-viscosity",
      acceptance: "diagnostic-only",
      endTime,
      results,
    }),
  );
});
