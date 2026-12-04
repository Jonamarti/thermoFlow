import test from "node:test";
import assert from "node:assert/strict";
import { scenarioBuildingKey } from "../../dist/packages/domain/src/index.js";
import { createSealedMacGrid } from "../../dist/packages/mesh/src/index.js";
import {
  createSealedBuoyancy,
  createSealedMacOperators,
  MAX_PRESSURE_FFT_WORK_UNITS,
  projectSealedVelocityFastSeparable,
  projectSealedVelocitySeparable,
} from "../../dist/packages/physics/src/index.js";

const axes = ["x", "y", "z"];
const rho = 1.2;
const dt = 1 / 512;

function box(widthM, depthM, heightM, cellSizeM) {
  const building = {
    schemaVersion: 1,
    id: "fast-pressure-box",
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
    time: { durationS: 1, maxStepS: dt },
  };
  return createSealedMacGrid(building, scenario);
}

function near(a, b, tolerance = 1e-8) {
  assert.ok(Math.abs(a - b) <= tolerance, a + " != " + b);
}

function norm(field) {
  let maximum = 0;
  for (const value of field) maximum = Math.max(maximum, Math.abs(value));
  return maximum;
}

function verify(grid, input, result) {
  const op = createSealedMacOperators(grid);
  const before = op.divergence(input);
  const after = op.divergence(result.velocity);
  const aq = op.negativeLaplacian(result.correctionPotentialM2S);
  const residual = before.map((value, i) => -value - aq[i]);
  const d = result.diagnostics;
  near(norm(after), d.finalMaxDivergencePerS, 1e-12);
  near(norm(residual), d.maxTrueResidualPerS, 1e-12);
  assert.ok(norm(after) <= d.tolerancePerS);
  assert.ok(norm(residual) <= d.tolerancePerS / 2);
  assert.ok(d.finalKineticEnergyJ <= d.initialKineticEnergyJ * (1 + 1e-10));
  near(d.pressureMeanPa, 0);
  near(d.volumeImbalanceM3S, 0, 1e-9);
  assert.equal(d.iterations, 0);
}

test("fast cosine projection agrees with dense reference on anisotropic rectangular grids", () => {
  for (const grid of [box(3.9, 1.8, 0.3, 0.5), box(2, 1, 2, 1), box(1, 1, 1, 1 / 16)]) {
    const op = createSealedMacOperators(grid);
    const u = op.zeroFaceField();
    for (const axis of axes) {
      for (let i = 0; i < u[axis].length; i++) {
        if (grid.faceInfo(axis, i).boundary === "interior") {
          u[axis][i] = (((i * 13 + axis.charCodeAt(0)) % 23) - 11) / 70;
        }
      }
    }
    const original = Object.fromEntries(axes.map((axis) => [axis, new Float64Array(u[axis])]));
    const ref = projectSealedVelocitySeparable(grid, u, dt, rho);
    const fast = projectSealedVelocityFastSeparable(grid, u, dt, rho);
    verify(grid, u, fast);
    fast.correctionPotentialM2S.forEach((value, i) => near(value, ref.correctionPotentialM2S[i]));
    for (const axis of axes) {
      fast.velocity[axis].forEach((value, i) => near(value, ref.velocity[axis][i]));
    }
    assert.deepEqual(u, original);
    assert.deepEqual(projectSealedVelocityFastSeparable(grid, u, dt, rho), fast);
    assert.equal(ref.fftWorkUnits, undefined);
  }
});

test("fast projection recovers a mixed low and high discrete cosine mode independently", () => {
  const grid = box(1, 1, 1, 1 / 8);
  const op = createSealedMacOperators(grid);
  const q = Float64Array.from({ length: grid.cellCount }, (_, index) => {
    const [i, j, k] = grid.cellCoordinates(index);
    return (
      0.01 * Math.cos((Math.PI * (i + 0.5)) / 8) +
      0.001 *
        Math.cos((7 * Math.PI * (i + 0.5)) / 8) *
        Math.cos((6 * Math.PI * (j + 0.5)) / 8) *
        Math.cos((3 * Math.PI * (k + 0.5)) / 8)
    );
  });
  const input = op.gradient(q);
  const result = projectSealedVelocityFastSeparable(grid, input, dt, rho, {
    absoluteToleranceCapPerS: 5e-11,
  });
  verify(grid, input, result);
  result.correctionPotentialM2S.forEach((value, i) => near(value, q[i], 1e-12));
  for (const axis of axes) assert.ok(norm(result.velocity[axis]) < 1e-12);
});

test("n64 actual buoyancy pressure predictor fits independent FFT work budget", (t) => {
  const n = 64;
  const grid = box(1, 1, 1, 1 / n);
  const op = createSealedMacOperators(grid);
  const mean = 293.15;
  const angle = Math.PI / (2 * n);
  const amplitude = (5 * Math.sin(angle)) / angle;
  const temperature = Float64Array.from(
    { length: grid.cellCount },
    (_, i) => mean + amplitude * Math.cos((Math.PI * ((i % n) + 0.5)) / n),
  );
  const force = createSealedBuoyancy(grid, {
    referenceTemperatureK: mean,
    thermalExpansionPerK: 1 / mean,
    gravityMps2: 9.81,
    densityKgM3: rho,
  });
  const input = force.step(op.zeroFaceField(), temperature, dt).velocity;
  const result = projectSealedVelocityFastSeparable(grid, input, dt, rho, {
    absoluteToleranceCapPerS: 5e-11,
  });
  verify(grid, input, result);
  assert.equal(result.fftWorkUnits, 19_137_472);
  assert.equal(result.diagnostics.matrixFaceVisits, 2 * grid.totalFaceCount);
  let warmRise = 0;
  let coldDescent = 0;
  for (let i = 0; i < result.velocity.z.length; i++) {
    const face = grid.faceInfo("z", i);
    const value = result.velocity.z[i];
    if (face.centerM[0] < 0.5) warmRise = Math.max(warmRise, value);
    else coldDescent = Math.min(coldDescent, value);
  }
  assert.ok(warmRise > 0 && coldDescent < 0);
  t.diagnostic(
    JSON.stringify({
      kind: "fast-separable-pressure-n64",
      fftWorkUnits: result.fftWorkUnits,
      warmRise,
      coldDescent,
      ...result.diagnostics,
    }),
  );
});

test("fast projection rejects unsupported shapes and bounded work, including no-work shortcut", () => {
  const unsupported = box(3, 2, 1, 1);
  assert.throws(
    () =>
      projectSealedVelocityFastSeparable(
        unsupported,
        createSealedMacOperators(unsupported).zeroFaceField(),
        dt,
        rho,
      ),
    /power-of-two/,
  );
  const grid = box(2, 2, 1, 1);
  const op = createSealedMacOperators(grid);
  const input = op.zeroFaceField();
  input.x[grid.faceIndex("x", 1, 0, 0)] = 1;
  const before = new Float64Array(input.x);
  for (const maxFftWorkUnits of [0, NaN, MAX_PRESSURE_FFT_WORK_UNITS + 1]) {
    assert.throws(() =>
      projectSealedVelocityFastSeparable(grid, input, dt, rho, { maxFftWorkUnits }),
    );
  }
  assert.throws(
    () => projectSealedVelocityFastSeparable(grid, input, dt, rho, { maxFftWorkUnits: 1 }),
    /FFT work budget/,
  );
  assert.throws(
    () => projectSealedVelocityFastSeparable(grid, input, dt, rho, { maxFaceVisits: 1 }),
    /matrix work budget/,
  );
  assert.deepEqual(input.x, before);
  const zero = op.zeroFaceField();
  const idle = projectSealedVelocityFastSeparable(grid, zero, dt, rho, { maxFftWorkUnits: 1 });
  assert.equal(idle.fftWorkUnits, 0);
  assert.deepEqual(idle.velocity, zero);
  zero.x[0] = 1;
  assert.throws(() => projectSealedVelocityFastSeparable(grid, zero, dt, rho), /sealed boundary/);
  zero.x[0] = 0;
  zero.x[1] = NaN;
  assert.throws(() => projectSealedVelocityFastSeparable(grid, zero, dt, rho), /Nonfinite/);
});
