import test from "node:test";
import assert from "node:assert/strict";
import { scenarioBuildingKey } from "../../dist/packages/domain/src/index.js";
import { createSealedMacGrid } from "../../dist/packages/mesh/src/index.js";
import {
  createSealedBuoyancy,
  createSealedMacOperators,
  MAX_PRESSURE_TRANSFORM_TERMS,
  projectSealedVelocity,
  projectSealedVelocitySeparable,
} from "../../dist/packages/physics/src/index.js";

const axes = ["x", "y", "z"];
const rho = 1.2;
const dt = 1 / 256;

function box(widthM, depthM, heightM, cellSizeM) {
  const building = {
    schemaVersion: 1,
    id: "separable-pressure-box",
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
  return field.reduce((m, value) => Math.max(m, Math.abs(value)), 0);
}

function verify(op, input, result) {
  const d = result.diagnostics;
  const div = op.divergence(result.velocity);
  const old = op.divergence(input);
  const aq = op.negativeLaplacian(result.correctionPotentialM2S);
  const residual = old.map((v, i) => -v - aq[i]);
  near(norm(residual), d.maxTrueResidualPerS, 1e-12);
  near(norm(div), d.finalMaxDivergencePerS, 1e-12);
  assert.ok(norm(residual) <= d.tolerancePerS / 2);
  assert.ok(norm(div) <= d.tolerancePerS);
  near(d.pressureMeanPa, 0);
  near(d.volumeImbalanceM3S, 0, 1e-9);
  assert.ok(d.finalKineticEnergyJ <= d.initialKineticEnergyJ * (1 + 1e-10));
  assert.equal(d.iterations, 0);
  for (const axis of axes) {
    for (let i = 0; i < result.velocity[axis].length; i++) {
      if (op.grid.faceInfo(axis, i).boundary === "sealed") {
        assert.equal(result.velocity[axis][i], 0);
      }
    }
  }
}

test("separable pressure matches analytical two-cell pressure and CG on anisotropic input", () => {
  const grid = box(1, 0.3, 0.4, 0.5);
  const op = createSealedMacOperators(grid);
  const u = op.zeroFaceField();
  u.x[grid.faceIndex("x", 1, 0, 0)] = 0.8;
  const result = projectSealedVelocitySeparable(grid, u, dt, rho);
  near(result.correctionPotentialM2S[0], -0.2);
  near(result.correctionPotentialM2S[1], 0.2);
  near(result.pressurePa[0], (-0.2 * rho) / dt);
  verify(op, u, result);

  const g = box(4, 3, 2.6, 0.7);
  const ops = createSealedMacOperators(g);
  const v = ops.zeroFaceField();
  for (const axis of axes) {
    for (let i = 0; i < v[axis].length; i++) {
      if (g.faceInfo(axis, i).boundary === "interior") {
        v[axis][i] = (((i * 13 + axis.charCodeAt(0)) % 23) - 11) / 7;
      }
    }
  }
  const original = Object.fromEntries(axes.map((axis) => [axis, new Float64Array(v[axis])]));
  const cg = projectSealedVelocity(g, v, dt, rho);
  const direct = projectSealedVelocitySeparable(g, v, dt, rho);
  verify(ops, v, direct);
  for (const axis of axes) {
    direct.velocity[axis].forEach((value, i) => near(value, cg.velocity[axis][i]));
  }
  direct.correctionPotentialM2S.forEach((value, i) => near(value, cg.correctionPotentialM2S[i]));
  assert.deepEqual(v, original);
  assert.deepEqual(projectSealedVelocitySeparable(g, v, dt, rho), direct);
  assert.equal(cg.transformTerms, undefined);
  const expected = projectSealedVelocitySeparable(g, v, dt, rho);
  direct.velocity.x.fill(999);
  direct.pressurePa.fill(999);
  direct.correctionPotentialM2S.fill(999);
  assert.deepEqual(projectSealedVelocitySeparable(g, v, dt, rho), expected);
});

test("separable pressure removes a gradient without removing circulation", () => {
  const grid = box(3, 3, 1, 1);
  const op = createSealedMacOperators(grid);
  const v = op.zeroFaceField();
  v.x[grid.faceIndex("x", 1, 0, 0)] = 1;
  v.y[grid.faceIndex("y", 1, 1, 0)] = 1;
  v.x[grid.faceIndex("x", 1, 1, 0)] = -1;
  v.y[grid.faceIndex("y", 0, 1, 0)] = -1;
  const q = Float64Array.from({ length: grid.cellCount }, (_, i) => ((i * 7) % 9) - 4);
  const gradient = op.gradient(q);
  const u = op.zeroFaceField();
  for (const axis of axes) {
    u[axis].set(v[axis].map((value, i) => value + gradient[axis][i]));
  }
  const result = projectSealedVelocitySeparable(grid, u, dt, rho);
  verify(op, u, result);
  result.correctionPotentialM2S.forEach((value, i) => near(value, q[i]));
  for (const axis of axes) {
    result.velocity[axis].forEach((value, i) => near(value, v[axis][i]));
  }
});

test("direct n32 buoyancy projection fits a separate work cap at coupled tolerance", (t) => {
  const n = 32;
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
  const predictor = force.step(op.zeroFaceField(), temperature, dt).velocity;
  const result = projectSealedVelocitySeparable(grid, predictor, dt, rho, {
    absoluteToleranceCapPerS: 5e-11,
  });
  verify(op, predictor, result);
  assert.equal(result.transformTerms, 6_327_392);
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
      kind: "separable-pressure-n32",
      transformTerms: result.transformTerms,
      warmRise,
      coldDescent,
      ...result.diagnostics,
    }),
  );
});

test("direct pressure rejects exhausted work and invalid inputs without mutation", () => {
  const grid = box(2, 2, 1, 1);
  const op = createSealedMacOperators(grid);
  const u = op.zeroFaceField();
  u.x[grid.faceIndex("x", 1, 0, 0)] = 1;
  const original = new Float64Array(u.x);
  for (const maxTransformTerms of [0, NaN, MAX_PRESSURE_TRANSFORM_TERMS + 1]) {
    assert.throws(() => projectSealedVelocitySeparable(grid, u, dt, rho, { maxTransformTerms }));
  }
  assert.throws(
    () => projectSealedVelocitySeparable(grid, u, dt, rho, { maxTransformTerms: 1 }),
    /transform work budget/,
  );
  assert.throws(
    () => projectSealedVelocitySeparable(grid, u, dt, rho, { maxFaceVisits: 1 }),
    /matrix work budget/,
  );
  assert.deepEqual(u.x, original);
  const zero = op.zeroFaceField();
  const idle = projectSealedVelocitySeparable(grid, zero, dt, rho, { maxTransformTerms: 1 });
  assert.equal(idle.transformTerms, 0);
  assert.deepEqual(idle.velocity, zero);
  zero.x[0] = 1;
  assert.throws(() => projectSealedVelocitySeparable(grid, zero, dt, rho), /sealed boundary/);
  zero.x[0] = 0;
  zero.x[1] = NaN;
  assert.throws(() => projectSealedVelocitySeparable(grid, zero, dt, rho), /Nonfinite/);
  const single = box(1, 1, 1, 2);
  const one = projectSealedVelocitySeparable(
    single,
    createSealedMacOperators(single).zeroFaceField(),
    dt,
    rho,
  );
  assert.equal(one.transformTerms, 0);
  assert.deepEqual(one.pressurePa, new Float64Array(1));
});
