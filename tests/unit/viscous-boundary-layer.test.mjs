import test from "node:test";
import assert from "node:assert/strict";
import { scenarioBuildingKey } from "../../dist/packages/domain/src/index.js";
import { createSealedMacGrid } from "../../dist/packages/mesh/src/index.js";
import {
  createSealedMacOperators,
  createSealedViscosity,
} from "../../dist/packages/physics/src/index.js";

const nu = 0.01;
const rho = 1.2;
const durationS = 0.125;
const lengthX = 0.25;
const lengthZ = 0.25;

function fixture(n) {
  const building = {
    schemaVersion: 1,
    id: "viscous-wall-layer",
    heightM: lengthZ,
    rooms: [{ id: "room", xM: 0, yM: 0, widthM: lengthX, depthM: 1 }],
    openings: [],
  };
  const scenario = {
    schemaVersion: 1,
    buildingId: building.id,
    buildingKey: scenarioBuildingKey(building),
    roomTemperatures: [{ roomId: "room", temperatureK: 293.15 }],
    exteriorTemperatureK: 293.15,
    openingStates: [],
    mesh: { cellSizeM: 1 / n },
    time: { durationS, maxStepS: 1 / 1024 },
  };
  const grid = createSealedMacGrid(building, scenario);
  assert.deepEqual(grid.shape, [n / 4, n, n / 4]);
  return grid;
}

function transverseShape(x, z) {
  return Math.sin((Math.PI * x) / lengthX) * Math.sin((Math.PI * z) / lengthZ);
}

function continuumProfile(y) {
  let sum = 0;
  for (let m = 1; m <= 201; m += 2) {
    const lambda = nu * Math.PI ** 2 * (1 / lengthX ** 2 + m ** 2 + 1 / lengthZ ** 2);
    sum += ((4 * Math.sin(m * Math.PI * y)) / (m * Math.PI)) * Math.exp(-lambda * durationS);
  }
  return sum;
}

function modalProfiles(n, steps) {
  const dt = durationS / steps;
  const h = 1 / n;
  const normal = (8 * nu * Math.sin(Math.PI / (2 * (n / 4))) ** 2) / h ** 2;
  const euler = new Float64Array(n);
  const exponential = new Float64Array(n);
  for (let m = 1; m <= n; m++) {
    const basis = Float64Array.from({ length: n }, (_, j) =>
      Math.sin((m * Math.PI * (j + 0.5)) / n),
    );
    let dot = 0;
    let norm = 0;
    for (const value of basis) {
      dot += value;
      norm += value ** 2;
    }
    const coefficient = dot / norm;
    const lambda = normal + (4 * nu * Math.sin((m * Math.PI) / (2 * n)) ** 2) / h ** 2;
    const stepFactor = (1 - dt * lambda) ** steps;
    const exactFactor = Math.exp(-lambda * durationS);
    for (let j = 0; j < n; j++) {
      euler[j] += coefficient * basis[j] * stepFactor;
      exponential[j] += coefficient * basis[j] * exactFactor;
    }
  }
  return { euler, exponential };
}

function run(n, steps) {
  const grid = fixture(n);
  const initial = createSealedMacOperators(grid).zeroFaceField();
  for (let i = 0; i < initial.x.length; i++) {
    const face = grid.faceInfo("x", i);
    if (face.boundary !== "sealed") {
      const [x, , z] = face.centerM;
      initial.x[i] = transverseShape(x, z);
    }
  }
  const op = createSealedViscosity(grid, nu, rho);
  const dt = durationS / steps;
  assert.ok(dt <= op.maxStableStepS);
  let field = initial;
  for (let i = 0; i < steps; i++) {
    const next = op.step(field, dt);
    assert.ok(
      next.diagnostics.finalKineticEnergyJ <= next.diagnostics.initialKineticEnergyJ * (1 + 1e-10),
    );
    field = next.velocity;
  }
  const { euler, exponential } = modalProfiles(n, steps);
  const continuum = Array.from({ length: n }, (_, j) => continuumProfile((j + 0.5) / n));
  let count = 0;
  let wallCount = 0;
  let continuumSquares = 0;
  let wallSquares = 0;
  let temporalSquares = 0;
  let maximumContinuumErrorMps = 0;
  let maximumModalErrorMps = 0;
  for (let i = 0; i < field.x.length; i++) {
    const face = grid.faceInfo("x", i);
    if (face.boundary === "sealed") {
      assert.equal(field.x[i], 0);
      continue;
    }
    const [x, , z] = face.centerM;
    const j = face.coordinates[1];
    const factor = transverseShape(x, z);
    const value = field.x[i];
    assert.ok(Number.isFinite(value));
    const error = value - factor * continuum[j];
    continuumSquares += error ** 2;
    temporalSquares += (value - factor * exponential[j]) ** 2;
    maximumContinuumErrorMps = Math.max(maximumContinuumErrorMps, Math.abs(error));
    maximumModalErrorMps = Math.max(maximumModalErrorMps, Math.abs(value - factor * euler[j]));
    if (j === 0 || j === n - 1) {
      wallSquares += error ** 2;
      wallCount++;
    }
    count++;
  }
  assert.ok(field.y.every((value) => value === 0));
  assert.ok(field.z.every((value) => value === 0));
  assert.ok(maximumModalErrorMps <= 1e-10, "Discrete modal reference mismatch");
  return {
    n,
    steps,
    continuumRmsMps: Math.sqrt(continuumSquares / count),
    wallRmsMps: Math.sqrt(wallSquares / wallCount),
    temporalRmsMps: Math.sqrt(temporalSquares / count),
    maximumContinuumErrorMps,
    maximumModalErrorMps,
  };
}

test(
  "developing viscous wall layer matches independent modes and improves with resolution",
  { timeout: 90000 },
  (t) => {
    const spatial = [8, 16, 32, 64].map((n) => run(n, 128));
    const coarseTime = run(64, 64);
    const fineTime = spatial.at(-1);
    const temporalRatio = coarseTime.temporalRmsMps / fineTime.temporalRmsMps;
    t.diagnostic(
      JSON.stringify({ kind: "viscous-wall-layer", spatial, coarseTime, temporalRatio }),
    );
    for (let i = 1; i < spatial.length; i++) {
      assert.ok(spatial[i].continuumRmsMps < spatial[i - 1].continuumRmsMps);
      assert.ok(spatial[i].wallRmsMps < spatial[i - 1].wallRmsMps);
    }
    assert.ok(temporalRatio >= 1.8 && temporalRatio <= 2.2);
  },
);
