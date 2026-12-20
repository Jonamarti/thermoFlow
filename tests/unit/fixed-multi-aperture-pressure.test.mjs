import test from "node:test";
import assert from "node:assert/strict";
import { scenarioBuildingKey } from "../../dist/packages/domain/src/index.js";
import {
  createFixedApertureMacGrid,
  createFixedMultiApertureMacGrid,
} from "../../dist/packages/mesh/src/index.js";
import {
  createFixedApertureMacOperators,
  createFixedMultiApertureMacOperators,
  projectFixedApertureVelocity,
  projectFixedMultiApertureVelocity,
} from "../../dist/packages/physics/src/index.js";

const axes = ["x", "y", "z"];
const dt = 0.25;
const rho = 1.2;

function near(actual, expected, tolerance = 1e-9) {
  assert.ok(Math.abs(actual - expected) <= tolerance, actual + " != " + expected);
}

function fixture(lengths, h, plans, active = plans.map((p) => p[0])) {
  const [widthM, depthM, heightM] = lengths;
  const building = {
    schemaVersion: 1,
    id: "multi-pressure",
    heightM,
    rooms: [{ id: "room", xM: 0, yM: 0, widthM, depthM }],
    openings: plans.map(([id, wallId, offsetM, widthM, sillM, heightM]) => ({
      id,
      wallId,
      kind: "window",
      offsetM,
      widthM,
      sillM,
      heightM,
      operation: "casement",
      hinge: "start",
      swing: "positive",
      shutter: false,
    })),
  };
  const scenario = {
    schemaVersion: 1,
    buildingId: building.id,
    buildingKey: scenarioBuildingKey(building),
    roomTemperatures: [{ roomId: "room", temperatureK: 305 }],
    exteriorTemperatureK: 300,
    openingStates: plans.map(([id]) => ({
      openingId: id,
      mode: active.includes(id) ? "casement" : "closed",
      angleRad: active.includes(id) ? Math.PI / 2 : 0,
      shutter: null,
    })),
    mesh: { cellSizeM: h },
    time: { durationS: 1, maxStepS: 0.01 },
  };
  return { building, scenario };
}

function opposite(n, active = ["left", "right"]) {
  const { building, scenario } = fixture(
    [n, 1, 1],
    1,
    [
      ["right", "x:" + n * 1000 + ":0:1000", 0, 1, 0, 1],
      ["left", "x:0:0:1000", 0, 1, 0, 1],
    ],
    active,
  );
  return { building, scenario, g: createFixedMultiApertureMacGrid(building, scenario) };
}

function flow(id, inflowM3S, outflowM3S, netOutwardM3S) {
  return { openingId: id, inflowM3S, outflowM3S, netOutwardM3S };
}

test("opposite one-cell apertures project globally, not separately", () => {
  const { g } = opposite(1);
  const op = createFixedMultiApertureMacOperators(g);
  assert.deepEqual([...op.gradient(new Float64Array([3])).x], [6, -6]);
  assert.deepEqual([...op.negativeLaplacian(new Float64Array([3]))], [12]);
  assert.equal(op.faceDualVolumeM3("x", 0), 0.5);
  assert.equal(op.faceDualVolumeM3("x", 1), 0.5);
  const predictor = op.zeroFaceField();
  predictor.x.set([2, 0]);
  const result = projectFixedMultiApertureVelocity(g, predictor, dt, rho);
  const d = result.diagnostics;
  near(result.correctionPotentialM2S[0], 0.5);
  near(result.pressurePa[0], 2.4);
  assert.deepEqual([...result.velocity.x], [1, 1]);
  assert.deepEqual([...predictor.x], [2, 0]);
  assert.deepEqual(d.initialVolumeFlowByOpening, [flow("left", 2, 0, -2), flow("right", 0, 0, 0)]);
  assert.deepEqual(d.finalVolumeFlowByOpening, [flow("left", 1, 0, -1), flow("right", 0, 1, 1)]);
  assert.deepEqual(d.finalVolumeFlow, { inflowM3S: 1, outflowM3S: 1, netOutwardM3S: 0 });
  assert.equal(d.rhsMeanPerS, 2);
  assert.equal(d.iterations, 1);
  assert.equal(d.matrixFaceVisits, 2 * g.totalFaceCount);
  assert.throws(() =>
    projectFixedMultiApertureVelocity(g, predictor, dt, rho, {
      maxFaceVisits: 2 * g.totalFaceCount - 1,
    }),
  );
  const exactBudget = projectFixedMultiApertureVelocity(g, predictor, dt, rho, {
    maxFaceVisits: 2 * g.totalFaceCount,
  });
  assert.deepEqual(exactBudget, result);
  near(d.initialKineticEnergyJ, 1.2);
  near(d.finalKineticEnergyJ, 0.6);
  near(d.correctionKineticEnergyJ, 0.6);
  near(d.energyIdentityErrorJ, 0);
  assert.ok(Object.isFrozen(d.finalVolumeFlowByOpening));
  assert.ok(d.finalVolumeFlowByOpening.every(Object.isFrozen));
});

test("two-cell opposite openings recover analytic SPD pressure and weighted throughflow", () => {
  const { g } = opposite(2);
  const op = createFixedMultiApertureMacOperators(g);
  const predictor = op.zeroFaceField();
  predictor.x.set([1, 2, 4]);
  const result = projectFixedMultiApertureVelocity(g, predictor, dt, rho);
  // A=[[3,-1],[-1,3]], b=[-1,-2]; q=[-5/8,-7/8].
  near(result.correctionPotentialM2S[0], -0.625);
  near(result.correctionPotentialM2S[1], -0.875);
  for (const speed of result.velocity.x) near(speed, 2.25);
  for (const value of op.divergence(result.velocity)) near(value, 0);
  const d = result.diagnostics;
  near(d.finalVolumeFlowByOpening[0].netOutwardM3S, -2.25);
  near(d.finalVolumeFlowByOpening[1].netOutwardM3S, 2.25);
  near(d.finalVolumeFlow.netOutwardM3S, 0);
  assert.ok(d.maxTrueResidualPerS <= d.tolerancePerS);
  near(d.energyIdentityErrorJ, 0);
  assert.throws(() =>
    projectFixedMultiApertureVelocity(g, predictor, dt, rho, { maxIterations: 1 }),
  );
  assert.throws(() =>
    projectFixedMultiApertureVelocity(g, predictor, dt, rho, { maxFaceVisits: 1 }),
  );
  assert.deepEqual([...predictor.x], [1, 2, 4]);
});

test("same-wall touching windows retain distinct signed flows and bidirectional exchange", () => {
  const { building, scenario } = fixture([1, 1, 2], 1, [
    ["c-upper", "x:1000:0:1000", 0, 1, 1, 1],
    ["a-left", "x:0:0:1000", 0, 1, 0, 2],
    ["b-lower", "x:1000:0:1000", 0, 1, 0, 1],
  ]);
  const g = createFixedMultiApertureMacGrid(building, scenario);
  const op = createFixedMultiApertureMacOperators(g);
  for (const sign of [-1, 1]) {
    const field = op.zeroFaceField();
    field.x.set([sign, sign, -0.5 * sign, -0.5 * sign]);
    const d = projectFixedMultiApertureVelocity(g, field, dt, rho).diagnostics;
    assert.equal(d.iterations, 0);
    assert.deepEqual(d.finalVolumeFlow, { inflowM3S: 1.5, outflowM3S: 1.5, netOutwardM3S: 0 });
    assert.deepEqual(
      d.finalVolumeFlowByOpening,
      sign === 1
        ? [flow("a-left", 1, 0.5, -0.5), flow("b-lower", 0, 1, 1), flow("c-upper", 0.5, 0, -0.5)]
        : [flow("a-left", 0.5, 1, 0.5), flow("b-lower", 1, 0, -1), flow("c-upper", 0, 0.5, 0.5)],
    );
    field.y[0] = 1;
    assert.throws(() => op.boundaryVolumeFlowByOpening(field), /solid boundary/);
  }
  const resting = projectFixedMultiApertureVelocity(g, op.zeroFaceField(), dt, rho);
  assert.ok(resting.pressurePa.every((p) => p === 0));
  assert.equal(resting.diagnostics.matrixFaceVisits, 0);
});

test("four-wall anisotropic mixed matrix agrees with independent cell stencil and manufactured solve", () => {
  const { building, scenario } = fixture([2, 1.2, 1.5], 0.6, [
    ["a", "x:0:0:1200", 0, 0.6, 0.5, 1],
    ["b", "x:2000:0:1200", 0, 0.6, 0.5, 1],
    ["c", "y:0:0:2000", 0, 1, 0.5, 1],
    ["d", "y:1200:0:2000", 0, 1, 0.5, 1],
  ]);
  const g = createFixedMultiApertureMacGrid(building, scenario);
  assert.deepEqual(g.shape, [4, 2, 3]);
  const op = createFixedMultiApertureMacOperators(g);
  const n = g.cellCount;
  const matrix = Array.from({ length: n }, () => new Float64Array(n));
  const open = (a, c) => c[2] >= 1 && ((a === 0 && c[1] === 0) || (a === 1 && c[0] < 2));
  for (let i = 0; i < n; i++) {
    const c = g.cellCoordinates(i);
    for (let a = 0; a < 3; a++) {
      const coeff = 1 / g.spacingM[a] ** 2;
      for (const sign of [-1, 1]) {
        const neighbor = [...c];
        neighbor[a] += sign;
        if (neighbor[a] >= 0 && neighbor[a] < g.shape[a]) {
          matrix[i][i] += coeff;
          matrix[i][g.cellIndex(...neighbor)] -= coeff;
        } else if (open(a, c)) {
          matrix[i][i] += 2 * coeff;
        }
      }
    }
  }
  for (let col = 0; col < n; col++) {
    const basis = new Float64Array(n);
    basis[col] = 1;
    const actual = op.negativeLaplacian(basis);
    for (let row = 0; row < n; row++) {
      near(actual[row], matrix[row][col]);
      near(matrix[row][col], matrix[col][row]);
    }
  }
  const lower = Array.from({ length: n }, () => new Float64Array(n));
  for (let i = 0; i < n; i++) {
    for (let j = 0; j <= i; j++) {
      let value = matrix[i][j];
      for (let k = 0; k < j; k++) value -= lower[i][k] * lower[j][k];
      if (i === j) {
        assert.ok(value > 0);
        lower[i][j] = Math.sqrt(value);
      } else {
        lower[i][j] = value / lower[j][j];
      }
    }
  }
  const q = Float64Array.from({ length: n }, (_, i) => 0.4 + 0.2 * Math.sin(i * 0.7));
  const predictor = op.zeroFaceField();
  const exact = op.zeroFaceField();
  // Throughflow in two complete x rows, including both open ends.
  for (let k = 1; k < 3; k++) {
    for (let i = 0; i <= 4; i++) exact.x[g.faceIndex("x", i, 0, k)] = 0.2;
  }
  for (const [a, axis] of axes.entries()) {
    for (let i = 0; i < g.faceCounts[axis]; i++) {
      const f = g.faceInfo(axis, i);
      const m = f.minusCell;
      const p = f.plusCell;
      let gradient = 0;
      if (m !== null && p !== null) {
        gradient = (q[p] - q[m]) / g.spacingM[a];
      } else if (open(a, g.cellCoordinates(m ?? p))) {
        gradient = ((m === null ? 1 : -1) * q[m ?? p]) / (g.spacingM[a] / 2);
      }
      predictor[axis][i] = exact[axis][i] + gradient;
    }
  }
  const result = projectFixedMultiApertureVelocity(g, predictor, dt, rho, {
    absoluteToleranceCapPerS: 5e-11,
  });
  for (let i = 0; i < n; i++) near(result.correctionPotentialM2S[i], q[i]);
  for (const axis of axes) {
    for (let i = 0; i < g.faceCounts[axis]; i++) near(result.velocity[axis][i], exact[axis][i]);
  }
  const d = result.diagnostics;
  near(d.finalVolumeFlowByOpening[0].netOutwardM3S, -0.12);
  near(d.finalVolumeFlowByOpening[1].netOutwardM3S, 0.12);
  near(d.finalVolumeFlowByOpening[2].netOutwardM3S, 0);
  near(d.finalVolumeFlowByOpening[3].netOutwardM3S, 0);
  near(d.energyIdentityErrorJ, 0);
  assert.ok(d.finalMaxDivergencePerS <= d.tolerancePerS);
});

test("plural one-window path has exact singular numerical parity and retains validation", () => {
  for (const id of ["left", "right"]) {
    const { building, scenario, g } = opposite(2, [id]);
    const single = createFixedApertureMacGrid(building, scenario);
    const op = createFixedMultiApertureMacOperators(g);
    const old = createFixedApertureMacOperators(single);
    const q = new Float64Array([0.4, -0.2]);
    assert.deepEqual(op.gradient(q), old.gradient(q));
    assert.deepEqual(op.negativeLaplacian(q), old.negativeLaplacian(q));
    const predictor = op.gradient(q);
    const result = projectFixedMultiApertureVelocity(g, predictor, dt, rho);
    const baseline = projectFixedApertureVelocity(single, predictor, dt, rho);
    const { initialVolumeFlowByOpening, finalVolumeFlowByOpening, ...shared } = result.diagnostics;
    assert.deepEqual(shared, baseline.diagnostics);
    assert.deepEqual(result.velocity, baseline.velocity);
    assert.deepEqual(result.pressurePa, baseline.pressurePa);
    assert.deepEqual(result.correctionPotentialM2S, baseline.correctionPotentialM2S);
    assert.deepEqual(initialVolumeFlowByOpening, [{ openingId: id, ...shared.initialVolumeFlow }]);
    assert.deepEqual(finalVolumeFlowByOpening, [{ openingId: id, ...shared.finalVolumeFlow }]);
    assert.throws(() => createFixedApertureMacOperators(g), /validated fixed-aperture/);
    assert.throws(
      () => createFixedMultiApertureMacOperators(single),
      /validated fixed multi-aperture/,
    );
    predictor.x[0] = Number.NaN;
    assert.throws(() => op.boundaryVolumeFlowByOpening(predictor), /Nonfinite/);
  }
});

test("fused mixed Laplacian is bitwise identical to separate gradient and divergence", () => {
  const { building, scenario } = fixture([2, 1.2, 1.5], 0.6, [
    ["a", "x:0:0:1200", 0, 0.6, 0.5, 1],
    ["b", "x:2000:0:1200", 0, 0.6, 0.5, 1],
    ["c", "y:0:0:2000", 0, 1, 0.5, 1],
    ["d", "y:1200:0:2000", 0, 1, 0.5, 1],
  ]);
  const plural = createFixedMultiApertureMacOperators(
    createFixedMultiApertureMacGrid(building, scenario),
  );
  const singleCase = opposite(3, ["left"]);
  const single = createFixedApertureMacOperators(
    createFixedApertureMacGrid(singleCase.building, singleCase.scenario),
  );
  for (const op of [single, plural]) {
    const n = op.grid.cellCount;
    for (const scalar of [
      new Float64Array(n),
      new Float64Array(n).fill(0.13),
      Float64Array.from({ length: n }, (_, i) => Math.sin(i * 0.71) * 0.123),
      Float64Array.from({ length: n }, (_, i) => (-1) ** i * 10 ** ((i % 13) - 6)),
    ]) {
      const before = scalar.slice();
      const reference = op.divergence(op.gradient(scalar)).map((v) => (v === 0 ? 0 : -v));
      assert.deepEqual(op.negativeLaplacian(scalar), reference);
      assert.deepEqual(scalar, before);
    }
    for (const scalar of [
      new Float32Array(n),
      new Float64Array(n - 1),
      new Float64Array(n).fill(NaN),
      new Float64Array(n).fill(Number.MAX_VALUE),
    ]) {
      assert.throws(() => op.negativeLaplacian(scalar));
      assert.throws(() => op.divergence(op.gradient(scalar)));
    }
  }
});

test("pressure recovers equal translated throughflow at the floor, middle and ceiling", () => {
  // Same imposed-area transport and independent pressure stencil. Translating
  // the opening does not require either a different area or a different flux.
  // This is a linear projection control, not a no-slip momentum solution.
  const extent = 1.5;
  const openingHeight = 0.5;
  const speed = 0.2;
  for (const h of [0.5, 0.25]) {
    for (const sill of [0, 0.5, 1]) {
      const { building, scenario } = fixture([1, 1, extent], h, [
        ["left", "x:0:0:1000", 0, 1, sill, openingHeight],
        ["right", "x:1000:0:1000", 0, 1, sill, openingHeight],
      ]);
      const g = createFixedMultiApertureMacGrid(building, scenario);
      const op = createFixedMultiApertureMacOperators(g);
      const q = Float64Array.from({ length: g.cellCount }, (_, index) => {
        const [i, j, k] = g.cellCoordinates(index);
        return (i + 1) * 0.0625 + (j + 1) * 0.03125 - (k + 1) * 0.015625;
      });
      const inBand = (k) => (k + 0.5) * h >= sill && (k + 0.5) * h < sill + openingHeight;
      const predictor = op.zeroFaceField();
      const exact = op.zeroFaceField();
      for (let k = 0; k < g.shape[2]; k++) {
        if (!inBand(k)) continue;
        for (let j = 0; j < g.shape[1]; j++) {
          for (let i = 0; i <= g.shape[0]; i++) {
            exact.x[g.faceIndex("x", i, j, k)] = speed;
          }
        }
      }
      for (const axis of axes) {
        for (let i = 0; i < g.faceCounts[axis]; i++) {
          const { minusCell: m, plusCell: p } = g.faceInfo(axis, i);
          let gradient = 0;
          if (m !== null && p !== null) {
            gradient = (q[p] - q[m]) / h;
          } else if (axis === "x" && inBand(g.cellCoordinates(m ?? p)[2])) {
            gradient = ((m === null ? 1 : -1) * q[m ?? p]) / (h / 2);
          }
          predictor[axis][i] = exact[axis][i] + gradient;
        }
      }
      const result = projectFixedMultiApertureVelocity(g, predictor, dt, rho, {
        absoluteToleranceCapPerS: 5e-11,
      });
      for (const [i, potential] of result.correctionPotentialM2S.entries()) near(potential, q[i]);
      for (const axis of axes) {
        for (const [i, velocity] of result.velocity[axis].entries()) near(velocity, exact[axis][i]);
      }
      const d = result.diagnostics;
      near(d.finalVolumeFlowByOpening[0].netOutwardM3S, -speed * openingHeight);
      near(d.finalVolumeFlowByOpening[1].netOutwardM3S, speed * openingHeight);
      near(d.finalVolumeFlow.netOutwardM3S, 0);
      near(d.energyIdentityErrorJ, 0);
      assert.ok(d.finalMaxDivergencePerS <= d.tolerancePerS);
    }
  }
});

test("fixed mixed-height openings: dt and density scale pressure and energy, not projected flow", () => {
  // The predictor is byte-identical across arms. This is projection QA,
  // not a time-step-convergence claim about a coupled transient simulation.
  const { building, scenario } = fixture([2, 1.2, 1.5], 0.5, [
    ["low-x", "x:0:0:1200", 0, 0.4, 0, 0.5],
    ["high-x", "x:2000:0:1200", 0.4, 0.4, 1, 0.5],
    ["side-y", "y:1200:0:2000", 0.5, 0.5, 0.5, 0.5],
  ]);
  const g = createFixedMultiApertureMacGrid(building, scenario);
  assert.deepEqual(g.shape, [4, 3, 3]);
  const op = createFixedMultiApertureMacOperators(g);
  const u = op.zeroFaceField();
  for (const [a, axis] of axes.entries())
    for (let i = 0; i < g.faceCounts[axis]; i++) {
      const f = g.faceInfo(axis, i);
      if ((f.minusCell !== null && f.plusCell !== null) || g.apertureForFace(axis, i) !== null)
        u[axis][i] = 0.1 * Math.sin((a + 1) * 0.7 + i * 0.49) + 0.03 * Math.cos(i * 0.37);
    }
  const exactInput = structuredClone(u),
    opt = { absoluteToleranceCapPerS: 5e-11 };
  const base = projectFixedMultiApertureVelocity(g, u, dt, rho, opt);
  assert.ok(base.pressurePa.some((x) => Math.abs(x) > 1e-3));
  assert.ok(base.diagnostics.finalVolumeFlow.inflowM3S > 0);
  assert.ok(base.diagnostics.initialMaxDivergencePerS > 1e-3);
  assert.ok(base.diagnostics.finalKineticEnergyJ > 0);
  const energyFields = ["initialKineticEnergyJ", "finalKineticEnergyJ", "correctionKineticEnergyJ"];
  for (const [dtFactor, rhoFactor] of [
    [0.25, 1],
    [2, 1],
    [1, 0.5],
    [1, 2],
    [2, 2],
    [0.7, 1.3],
  ]) {
    const x = projectFixedMultiApertureVelocity(g, u, dt * dtFactor, rho * rhoFactor, opt);
    assert.deepEqual(x.velocity, base.velocity);
    assert.deepEqual(x.correctionPotentialM2S, base.correctionPotentialM2S);
    assert.deepEqual(
      x.diagnostics.finalVolumeFlowByOpening,
      base.diagnostics.finalVolumeFlowByOpening,
    );
    assert.deepEqual(
      x.diagnostics.initialVolumeFlowByOpening,
      base.diagnostics.initialVolumeFlowByOpening,
    );
    assert.equal(x.diagnostics.finalMaxDivergencePerS, base.diagnostics.finalMaxDivergencePerS);
    let pError = 0,
      eError = 0;
    for (const [i, p] of x.pressurePa.entries())
      pError = Math.max(pError, Math.abs(p - (base.pressurePa[i] * rhoFactor) / dtFactor));
    for (const field of energyFields)
      eError = Math.max(
        eError,
        Math.abs(x.diagnostics[field] - base.diagnostics[field] * rhoFactor),
      );
    assert.ok(pError < 1e-12 && eError < 1e-12, JSON.stringify({ pError, eError }));
    near(x.diagnostics.finalVolumeFlow.netOutwardM3S, 0, 1e-11);
    assert.ok(x.diagnostics.finalMaxDivergencePerS <= x.diagnostics.tolerancePerS);
    assert.deepEqual(u, exactInput);
  }
});
