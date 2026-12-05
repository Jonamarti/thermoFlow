import test from "node:test";
import assert from "node:assert/strict";
import { scenarioBuildingKey } from "../../dist/packages/domain/src/index.js";
import { createFixedApertureMacGrid } from "../../dist/packages/mesh/src/index.js";
import {
  createFixedApertureMacOperators,
  MAX_PRESSURE_FACE_VISITS,
  MAX_PRESSURE_ITERATIONS,
  projectFixedApertureVelocity,
} from "../../dist/packages/physics/src/index.js";

const axes = ["x", "y", "z"];
const density = 1.2;
const dt = 0.25;

function near(actual, expected, tolerance = 1e-9) {
  assert.ok(Math.abs(actual - expected) <= tolerance, actual + " != " + expected);
}

function grid(axis, sign, lengths, h, partial = false) {
  const [widthM, depthM, heightM] = lengths;
  const normal = axis === "x" ? 0 : 1;
  const tangent = 1 - normal;
  const mm = (value) => Math.round(value * 1000);
  const wallId = [axis, sign === -1 ? 0 : mm(lengths[normal]), 0, mm(lengths[tangent])].join(":");
  const building = {
    schemaVersion: 1,
    id: "open-projection",
    heightM,
    rooms: [{ id: "room", xM: 0, yM: 0, widthM, depthM }],
    openings: [
      {
        id: "window",
        wallId,
        kind: "window",
        offsetM: 0,
        widthM: partial ? lengths[tangent] / 2 : lengths[tangent],
        sillM: partial ? 0.5 : 0,
        heightM: partial ? 1 : heightM,
        operation: "casement",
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
    roomTemperatures: [{ roomId: "room", temperatureK: 293.15 }],
    exteriorTemperatureK: 283.15,
    openingStates: [
      { openingId: "window", mode: "casement", angleRad: Math.PI / 2, shutter: null },
    ],
    mesh: { cellSizeM: h },
    time: { durationS: 1, maxStepS: 0.01 },
  };
  return createFixedApertureMacGrid(building, scenario);
}

function checkDiagnostics(g, predictor, result) {
  const op = createFixedApertureMacOperators(g);
  const d = result.diagnostics;
  const divergence = op.divergence(result.velocity);
  const initial = op.divergence(predictor);
  const aq = op.negativeLaplacian(result.correctionPotentialM2S);
  const residual = initial.map((value, i) => -value - aq[i]);
  near(d.finalMaxDivergencePerS, Math.max(...divergence.map(Math.abs)), 1e-15);
  near(d.maxTrueResidualPerS, Math.max(...residual.map(Math.abs)), 1e-15);
  assert.ok(d.finalMaxDivergencePerS <= d.tolerancePerS);
  assert.ok(d.maxTrueResidualPerS <= d.tolerancePerS);
  assert.ok(Math.abs(d.finalVolumeFlow.netOutwardM3S) <= d.maxNetVolumeImbalanceM3S);
  assert.ok(Math.abs(d.volumeBalanceErrorM3S) <= d.volumeRoundoffToleranceM3S);
  for (let i = 0; i < g.cellCount; i++) near(divergence[i], -residual[i]);
  for (const axis of axes) {
    for (let i = 0; i < g.faceCounts[axis]; i++) {
      if (g.faceInfo(axis, i).boundary === "solid") assert.equal(result.velocity[axis][i], 0);
    }
  }
}

function independentEnergy(g, field, rho) {
  let sum = 0;
  for (const axis of axes) {
    for (let i = 0; i < g.faceCounts[axis]; i++) {
      const face = g.faceInfo(axis, i);
      const volume =
        face.boundary === "solid" ? 0 : g.cellVolumeM3 * (face.boundary === "aperture" ? 0.5 : 1);
      sum += (rho * volume * field[axis][i] ** 2) / 2;
    }
  }
  return sum;
}

test("single aperture cell projects a nonzero mean RHS without removing its gauge", () => {
  for (const axis of ["x", "y"]) {
    for (const sign of [-1, 1]) {
      const g = grid(axis, sign, [2, 3, 4], 5);
      const op = createFixedApertureMacOperators(g);
      const predictor = op.zeroFaceField();
      const face = sign === -1 ? 0 : 1;
      const distance = g.spacingM[axis === "x" ? 0 : 1];
      predictor[axis][face] = sign * 2;
      const result = projectFixedApertureVelocity(g, predictor, dt, density);
      const d = result.diagnostics;
      near(result.correctionPotentialM2S[0], -distance);
      near(result.pressurePa[0], (-distance * density) / dt);
      near(d.rhsMeanPerS, -2 / distance);
      near(d.pressureMeanPa, result.pressurePa[0]);
      near(result.velocity[axis][face], 0);
      assert.equal(d.iterations, 1);
      assert.equal(d.matrixFaceVisits, 4 * g.totalFaceCount);
      near(d.initialVolumeFlow.outflowM3S, 2 * g.faceAreasM2[axis]);
      near(d.finalVolumeFlow.netOutwardM3S, 0);
      near(d.initialKineticEnergyJ, 28.8);
      near(d.correctionKineticEnergyJ, 28.8);
      near(d.finalKineticEnergyJ, 0);
      near(d.energyIdentityErrorJ, 0);
      assert.equal(predictor[axis][face], sign * 2);
      checkDiagnostics(g, predictor, result);
    }
  }
});

test("two-cell analytic projection removes incompatible open predictor flux", () => {
  const g = grid("x", 1, [2, 1, 1], 1);
  const predictor = createFixedApertureMacOperators(g).zeroFaceField();
  predictor.x.set([0, 2, 1]);
  // A=[[1,-1],[-1,3]], b=[-2,1], solution [-2.5,-0.5].
  const result = projectFixedApertureVelocity(g, predictor, dt, density);
  near(result.correctionPotentialM2S[0], -2.5);
  near(result.correctionPotentialM2S[1], -0.5);
  near(result.diagnostics.rhsMeanPerS, -0.5);
  near(result.velocity.x[1], 0);
  near(result.velocity.x[2], 0);
  near(result.diagnostics.initialVolumeFlow.outflowM3S, 1);
  near(result.diagnostics.finalVolumeFlow.outflowM3S, 0);
  near(result.diagnostics.initialKineticEnergyJ, 2.7);
  checkDiagnostics(g, predictor, result);
});

test("rest and exact bidirectional exchange need no pressure correction", () => {
  for (const axis of ["x", "y"]) {
    for (const sign of [-1, 1]) {
      const g = grid(axis, sign, [1, 1, 2], 1);
      const op = createFixedApertureMacOperators(g);
      const field = op.zeroFaceField();
      const resting = projectFixedApertureVelocity(g, field, dt, density);
      assert.equal(resting.diagnostics.iterations, 0);
      assert.equal(resting.diagnostics.matrixFaceVisits, 0);
      assert.equal(resting.diagnostics.finalKineticEnergyJ, 0);
      const low = [0, 0, 0];
      low[axis === "x" ? 0 : 1] = sign === -1 ? 0 : 1;
      const high = [...low];
      high[2] = 1;
      field[axis][g.faceIndex(axis, ...low)] = -sign * 0.5;
      field[axis][g.faceIndex(axis, ...high)] = sign * 0.5;
      field.z[g.faceIndex("z", 0, 0, 1)] = 0.5;
      const result = projectFixedApertureVelocity(g, field, dt, density);
      assert.equal(result.diagnostics.iterations, 0);
      assert.equal(result.diagnostics.matrixFaceVisits, 0);
      assert.deepEqual(result.velocity, field);
      assert.notEqual(result.velocity[axis], field[axis]);
      assert.deepEqual(result.diagnostics.finalVolumeFlow, {
        inflowM3S: 0.5,
        outflowM3S: 0.5,
        netOutwardM3S: 0,
      });
      near(result.diagnostics.finalKineticEnergyJ, 0.3);
      assert.ok(result.pressurePa.every((value) => value === 0));
      checkDiagnostics(g, field, result);
    }
  }
});

test("manufactured anisotropic partial aperture recovers pressure and conservative exchange", (t) => {
  const reports = [];
  for (const axis of ["x", "y"]) {
    for (const sign of [-1, 1]) {
      const g = grid(axis, sign, [2, 1.2, 1.5], 0.6, true);
      const op = createFixedApertureMacOperators(g);
      assert.deepEqual(g.shape, [4, 2, 3]);
      const normal = axis === "x" ? 0 : 1;
      const tangent = 1 - normal;
      const plane = sign === -1 ? 0 : g.shape[normal];
      const inside = sign === -1 ? 0 : g.shape[normal] - 1;
      const circulation = op.zeroFaceField();
      const low = [0, 0, 1];
      low[normal] = plane;
      const high = [...low];
      high[2] = 2;
      const flow = 0.03;
      circulation[axis][g.faceIndex(axis, ...low)] = (-sign * flow) / g.faceAreasM2[axis];
      circulation[axis][g.faceIndex(axis, ...high)] = (sign * flow) / g.faceAreasM2[axis];
      const zFace = [0, 0, 2];
      zFace[normal] = inside;
      circulation.z[g.faceIndex("z", ...zFace)] = flow / g.faceAreasM2.z;
      const expectedQ = Float64Array.from(
        { length: g.cellCount },
        (_, i) => 0.4 + 0.3 * Math.sin(i * 0.79),
      );
      const predictor = op.zeroFaceField();
      // Independent gradient construction, including the half-distance exterior condition.
      for (const [a, component] of axes.entries()) {
        for (let i = 0; i < g.faceCounts[component]; i++) {
          const face = g.faceInfo(component, i);
          const c = face.coordinates;
          const m = face.minusCell;
          const p = face.plusCell;
          let gradient = 0;
          if (m !== null && p !== null) {
            gradient = (expectedQ[p] - expectedQ[m]) / g.spacingM[a];
          } else if (
            a === normal &&
            c[normal] === plane &&
            c[tangent] < g.shape[tangent] / 2 &&
            c[2] >= 1
          ) {
            gradient = (-sign * expectedQ[m ?? p]) / (g.spacingM[a] / 2);
          }
          predictor[component][i] = circulation[component][i] + gradient;
        }
      }
      const before = Object.fromEntries(axes.map((a) => [a, predictor[a].slice()]));
      const result = projectFixedApertureVelocity(g, predictor, dt, density, {
        absoluteToleranceCapPerS: 5e-11,
      });
      const d = result.diagnostics;
      for (let i = 0; i < g.cellCount; i++) {
        near(result.correctionPotentialM2S[i], expectedQ[i]);
        near(result.pressurePa[i], (density / dt) * expectedQ[i]);
      }
      for (const a of axes) {
        for (let i = 0; i < g.faceCounts[a]; i++) {
          near(result.velocity[a][i], circulation[a][i]);
        }
      }
      assert.deepEqual(predictor, before);
      near(d.finalVolumeFlow.inflowM3S, flow);
      near(d.finalVolumeFlow.outflowM3S, flow);
      near(d.finalVolumeFlow.netOutwardM3S, 0);
      near(d.initialKineticEnergyJ, independentEnergy(g, predictor, density));
      near(d.finalKineticEnergyJ, independentEnergy(g, circulation, density));
      near(d.energyIdentityErrorJ, 0);
      assert.equal(d.tolerancePerS, 5e-11);
      checkDiagnostics(g, predictor, result);
      const scaled = projectFixedApertureVelocity(g, predictor, dt / 2, density * 2, {
        absoluteToleranceCapPerS: 5e-11,
      });
      assert.deepEqual(scaled.correctionPotentialM2S, result.correctionPotentialM2S);
      assert.deepEqual(scaled.velocity, result.velocity);
      for (let i = 0; i < g.cellCount; i++) near(scaled.pressurePa[i], 4 * result.pressurePa[i]);
      reports.push({
        axis,
        sign,
        iterations: d.iterations,
        residual: d.maxTrueResidualPerS,
        divergence: d.finalMaxDivergencePerS,
        volumeError: d.volumeBalanceErrorM3S,
        energyError: d.energyIdentityErrorJ,
      });
    }
  }
  t.diagnostic(JSON.stringify(reports));
});

test("mixed one-dimensional projection recovers continuum pressure at second order", (t) => {
  const errors = [];
  const k = Math.PI / 2;
  for (const n of [8, 16, 32, 64]) {
    const g = grid("x", 1, [1, 0.01, 0.01], 1 / n);
    const predictor = createFixedApertureMacOperators(g).zeroFaceField();
    for (let j = 1; j <= n; j++) predictor.x[j] = -k * Math.sin((k * j) / n);
    const result = projectFixedApertureVelocity(g, predictor, dt, density);
    const factor = k / (2 * n * Math.sin(k / (2 * n)));
    let sum = 0;
    for (let i = 0; i < n; i++) {
      const exact = Math.cos((k * (i + 0.5)) / n);
      near(result.correctionPotentialM2S[i], factor * exact);
      sum += (result.correctionPotentialM2S[i] - exact) ** 2;
    }
    for (const value of result.velocity.x) near(value, 0);
    checkDiagnostics(g, predictor, result);
    errors.push(Math.sqrt(sum / n));
  }
  const ratios = errors.slice(1).map((error, i) => errors[i] / error);
  for (const ratio of ratios) assert.ok(ratio >= 3.5 && ratio <= 4.5);
  t.diagnostic(JSON.stringify({ errors, ratios }));
});

test("pressure projection rejects invalid data, work exhaustion and returns independent fields", () => {
  const g = grid("x", 1, [2, 1, 1], 1);
  const predictor = createFixedApertureMacOperators(g).zeroFaceField();
  predictor.x.set([0, 2, 1]);
  const before = predictor.x.slice();
  assert.throws(() =>
    projectFixedApertureVelocity(g, predictor, dt, density, { maxIterations: 1 }),
  );
  assert.throws(() =>
    projectFixedApertureVelocity(g, predictor, dt, density, { maxFaceVisits: 1 }),
  );
  for (const options of [
    { maxIterations: MAX_PRESSURE_ITERATIONS + 1 },
    { maxFaceVisits: MAX_PRESSURE_FACE_VISITS + 1 },
    { absoluteToleranceCapPerS: 1e-8 },
    { absoluteToleranceCapPerS: 0 },
    { maxIterations: 0 },
  ]) {
    assert.throws(() => projectFixedApertureVelocity(g, predictor, dt, density, options));
  }
  for (const invalid of [0, -1, NaN, Infinity]) {
    assert.throws(() => projectFixedApertureVelocity(g, predictor, invalid, density));
    assert.throws(() => projectFixedApertureVelocity(g, predictor, dt, invalid));
  }
  assert.deepEqual(predictor.x, before);
  const a = projectFixedApertureVelocity(g, predictor, dt, density);
  const b = projectFixedApertureVelocity(g, predictor, dt, density);
  assert.deepEqual(a, b);
  assert.ok(Object.isFrozen(a));
  assert.ok(Object.isFrozen(a.diagnostics));
  a.pressurePa[0] = 100;
  a.velocity.x[1] = 100;
  assert.notEqual(b.pressurePa[0], 100);
  assert.notEqual(a.correctionPotentialM2S[0], 100);
  assert.deepEqual(predictor.x, before);
  predictor.x[0] = 1;
  assert.throws(() => projectFixedApertureVelocity(g, predictor, dt, density), /solid boundary/);
  predictor.x[0] = 0;
  predictor.x[1] = Infinity;
  assert.throws(() => projectFixedApertureVelocity(g, predictor, dt, density), /Nonfinite/);
  assert.throws(() =>
    projectFixedApertureVelocity(g, { ...predictor, x: new Float32Array(3) }, dt, density),
  );
});
