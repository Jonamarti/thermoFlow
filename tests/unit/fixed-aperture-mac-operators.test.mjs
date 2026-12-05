import test from "node:test";
import assert from "node:assert/strict";
import { scenarioBuildingKey } from "../../dist/packages/domain/src/index.js";
import {
  createFixedApertureMacGrid,
  createSealedMacGrid,
} from "../../dist/packages/mesh/src/index.js";
import { createFixedApertureMacOperators } from "../../dist/packages/physics/src/index.js";

const axes = ["x", "y", "z"];

function near(actual, expected, tolerance = 1e-10) {
  assert.ok(Math.abs(actual - expected) <= tolerance, actual + " != " + expected);
}

function fixture(axis, sign, lengths, h, full = false) {
  const [widthM, depthM, heightM] = lengths;
  const normal = axis === "x" ? 0 : 1;
  const tangent = 1 - normal;
  const mm = (value) => Math.round(value * 1000);
  const wallId = [axis, sign === -1 ? 0 : mm(lengths[normal]), 0, mm(lengths[tangent])].join(
    ":",
  );
  const building = {
    schemaVersion: 1,
    id: "open-operators",
    heightM,
    rooms: [{ id: "room", xM: 0, yM: 0, widthM, depthM }],
    openings: [
      {
        id: "window",
        wallId,
        kind: "window",
        offsetM: 0,
        widthM: full ? lengths[tangent] : lengths[tangent] / 2,
        sillM: full ? 0 : 0.5,
        heightM: full ? heightM : 0.5,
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
  return { building, scenario };
}

function operators(axis = "x", sign = 1, lengths = [2, 1.2, 1.5], h = 0.6, full = false) {
  const { building, scenario } = fixture(axis, sign, lengths, h, full);
  return createFixedApertureMacOperators(createFixedApertureMacGrid(building, scenario));
}

function dot(a, b) {
  return a.reduce((sum, value, i) => sum + value * b[i], 0);
}

test("single aperture cell has half-distance gradient, signed divergence and no constant gauge", () => {
  for (const axis of ["x", "y"]) {
    for (const sign of [-1, 1]) {
      const op = operators(axis, sign, [2, 3, 4], 5, true);
      const g = op.grid;
      const d = g.spacingM[axis === "x" ? 0 : 1];
      const index = sign === -1 ? 0 : 1;
      const pressure = new Float64Array([3]);
      const gradient = op.gradient(pressure);
      near(gradient[axis][index], -sign * 6 / d);
      for (const a of axes) {
        for (let i = 0; i < g.faceCounts[a]; i++) {
          const open = a === axis && i === index;
          if (!open) assert.equal(gradient[a][i], 0);
          assert.equal(op.faceDualVolumeM3(a, i), open ? 12 : 0);
        }
      }
      near(op.negativeLaplacian(pressure)[0], 6 / d ** 2);
      const velocity = op.zeroFaceField();
      velocity[axis][index] = sign * 2;
      near(op.divergence(velocity)[0], 2 / d);
      const flow = op.boundaryVolumeFlow(velocity);
      assert.equal(flow.inflowM3S, 0);
      near(flow.outflowM3S, 2 * g.faceAreasM2[axis]);
      assert.equal(flow.netOutwardM3S, flow.outflowM3S);
      velocity[axis][index] *= -1;
      near(op.divergence(velocity)[0], -2 / d);
      const reversed = op.boundaryVolumeFlow(velocity);
      assert.equal(reversed.outflowM3S, 0);
      assert.equal(reversed.inflowM3S, flow.outflowM3S);
      assert.equal(reversed.netOutwardM3S, -flow.outflowM3S);
    }
  }
});

test("two stacked cells sustain independently constructed balanced aperture exchange", () => {
  for (const axis of ["x", "y"]) {
    for (const sign of [-1, 1]) {
      const op = operators(axis, sign, [1, 1, 2], 1, true);
      const g = op.grid;
      const normal = axis === "x" ? 0 : 1;
      const low = [0, 0, 0];
      low[normal] = sign === -1 ? 0 : 1;
      const high = [...low];
      high[2] = 1;
      const field = op.zeroFaceField();
      field[axis][g.faceIndex(axis, ...low)] = -sign * 0.5;
      field[axis][g.faceIndex(axis, ...high)] = sign * 0.5;
      field.z[g.faceIndex("z", 0, 0, 1)] = 0.5;
      assert.deepEqual([...op.divergence(field)], [0, 0]);
      assert.deepEqual(op.boundaryVolumeFlow(field), {
        inflowM3S: 0.5,
        outflowM3S: 0.5,
        netOutwardM3S: 0,
      });
      assert.equal(op.faceDualVolumeM3("z", g.faceIndex("z", 0, 0, 1)), 1);
    }
  }
});

test("mixed operator matches independently assembled symmetric positive definite matrix", () => {
  for (const axis of ["x", "y"]) {
    for (const sign of [-1, 1]) {
      const op = operators(axis, sign);
      const g = op.grid;
      assert.deepEqual(g.shape, [4, 2, 3]);
      const normal = axis === "x" ? 0 : 1;
      const tangent = 1 - normal;
      const n = g.cellCount;
      const matrix = Array.from({ length: n }, () => new Float64Array(n));
      // Independent cell-neighbor construction: no calls to faceInfo or D/G.
      for (let i = 0; i < n; i++) {
        const c = g.cellCoordinates(i);
        for (let a = 0; a < 3; a++) {
          const coeff = 1 / g.spacingM[a] ** 2;
          for (const direction of [-1, 1]) {
            const neighbor = [...c];
            neighbor[a] += direction;
            if (neighbor[a] >= 0 && neighbor[a] < g.shape[a]) {
              matrix[i][i] += coeff;
              matrix[i][g.cellIndex(...neighbor)] -= coeff;
            } else if (
              a === normal &&
              direction === sign &&
              c[tangent] < g.shape[tangent] / 2 &&
              c[2] === 1
            ) {
              matrix[i][i] += 2 * coeff;
            }
          }
        }
      }
      for (let column = 0; column < n; column++) {
        const basis = new Float64Array(n);
        basis[column] = 1;
        const actual = op.negativeLaplacian(basis);
        for (let row = 0; row < n; row++) {
          near(actual[row], matrix[row][column]);
          near(matrix[row][column], matrix[column][row]);
        }
      }
      // Independently check all Cholesky pivots, not just sampled quadratic forms.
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
      const constant = new Float64Array(n).fill(1);
      const result = op.negativeLaplacian(constant);
      assert.ok(dot(constant, result) > 0);
    }
  }
});

test("mixed summation by parts, quadratic form and integrated divergence hold on all walls", () => {
  for (const axis of ["x", "y"]) {
    for (const sign of [-1, 1]) {
      const op = operators(axis, sign);
      const g = op.grid;
      for (let k = 1; k <= 8; k++) {
        const q = Float64Array.from({ length: g.cellCount }, (_, i) =>
          Math.sin(k * 1.7 + i * 0.89) + 0.23 * Math.cos(i * 0.37 + k),
        );
        const field = op.zeroFaceField();
        for (const a of axes) {
          for (let i = 0; i < field[a].length; i++) {
            if (g.faceInfo(a, i).boundary !== "solid") {
              field[a][i] = Math.sin(i * 1.79 + k * 0.65 + axes.indexOf(a));
            }
          }
        }
        const before = field.x.slice();
        const qBefore = q.slice();
        const gradient = op.gradient(q);
        const div = op.divergence(field);
        const aq = op.negativeLaplacian(q);
        const composed = op.divergence(gradient);
        let adjoint = 0;
        let quadratic = 0;
        let net = 0;
        let grossIn = 0;
        let grossOut = 0;
        for (const a of axes) {
          for (let i = 0; i < field[a].length; i++) {
            const f = g.faceInfo(a, i);
            const weight =
              f.boundary === "solid"
                ? 0
                : g.cellVolumeM3 * (f.boundary === "aperture" ? 0.5 : 1);
            assert.equal(op.faceDualVolumeM3(a, i), weight);
            adjoint += weight * gradient[a][i] * field[a][i];
            quadratic += weight * gradient[a][i] ** 2;
            if (f.boundary === "aperture") {
              const outward = sign * f.areaM2 * field[a][i];
              net += outward;
              grossIn += Math.max(-outward, 0);
              grossOut += Math.max(outward, 0);
            }
          }
        }
        near(g.cellVolumeM3 * dot(q, div) + adjoint, 0);
        near(g.cellVolumeM3 * dot(q, aq), quadratic);
        assert.ok(quadratic > 0);
        for (let i = 0; i < g.cellCount; i++) assert.equal(aq[i], -composed[i] || 0);
        near(g.cellVolumeM3 * div.reduce((sum, value) => sum + value, 0), net);
        const flow = op.boundaryVolumeFlow(field);
        near(flow.netOutwardM3S, net);
        near(flow.inflowM3S, grossIn);
        near(flow.outflowM3S, grossOut);
        assert.deepEqual(q, qBefore);
        assert.deepEqual(field.x, before);
      }
    }
  }
});

test("mixed Neumann/Dirichlet full-face eigenmode has second-order spatial refinement", (t) => {
  const errors = [];
  for (const n of [8, 16, 32, 64]) {
    const op = operators("x", 1, [1, 0.01, 0.01], 1 / n, true);
    assert.deepEqual(op.grid.shape, [n, 1, 1]);
    const q = Float64Array.from({ length: n }, (_, i) =>
      Math.cos((Math.PI * (i + 0.5)) / (2 * n)),
    );
    const lambda = 4 * n ** 2 * Math.sin(Math.PI / (4 * n)) ** 2;
    const exact = (Math.PI / 2) ** 2;
    const result = op.negativeLaplacian(q);
    let sum = 0;
    for (let i = 0; i < n; i++) {
      near(result[i], lambda * q[i]);
      sum += (result[i] - exact * q[i]) ** 2;
    }
    errors.push(Math.sqrt(sum / n));
    const mirror = operators("x", -1, [1, 0.01, 0.01], 1 / n, true);
    const reverse = mirror.negativeLaplacian(q.slice().reverse());
    for (let i = 0; i < n; i++) near(result[i], reverse[n - 1 - i]);
  }
  const ratios = errors.slice(1).map((error, i) => errors[i] / error);
  for (const ratio of ratios) assert.ok(ratio >= 3.5 && ratio <= 4.5);
  t.diagnostic(JSON.stringify({ errors, ratios }));
});

test("open spatial operators reject solid leakage, bad fields, overflow and sealed grid", () => {
  const op = operators();
  const g = op.grid;
  const f = op.zeroFaceField();
  const another = op.zeroFaceField();
  assert.ok(Object.isFrozen(op));
  assert.ok(Object.isFrozen(f));
  f.x[0] = 1;
  assert.equal(another.x[0], 0);
  assert.throws(() => op.divergence(f), /solid boundary/);
  assert.throws(() => op.boundaryVolumeFlow(f), /solid boundary/);
  assert.equal(f.x[0], 1);
  const bad = [
    null,
    { x: another.x, y: another.y },
    { ...another, w: 0 },
    { ...another, x: new Float32Array(g.faceCounts.x) },
    { ...another, z: new Float64Array(0) },
  ];
  for (const field of bad) {
    assert.throws(() => op.divergence(field));
    assert.throws(() => op.boundaryVolumeFlow(field));
  }
  for (const value of [NaN, Infinity, -Infinity]) {
    another.x[0] = value;
    assert.throws(() => op.divergence(another), /Nonfinite/);
    assert.throws(() => op.boundaryVolumeFlow(another), /Nonfinite/);
  }
  for (const scalar of [
    new Float32Array(g.cellCount),
    new Float64Array(1),
    new Float64Array(g.cellCount).fill(NaN),
    new Float64Array(g.cellCount).fill(Number.MAX_VALUE),
  ]) {
    assert.throws(() => op.gradient(scalar));
    assert.throws(() => op.negativeLaplacian(scalar));
  }
  const overflowing = op.zeroFaceField();
  overflowing.x[g.faceIndex("x", 1, 0, 0)] = Number.MAX_VALUE;
  assert.throws(() => op.divergence(overflowing), /Nonfinite/);
  assert.throws(() => op.faceDualVolumeM3("x", -1));
  assert.throws(() => op.faceDualVolumeM3("invalid", 0));
  const { building, scenario } = fixture("x", 1, [2, 1.2, 1.5], 0.6);
  const sealed = createSealedMacGrid(building, {
    ...scenario,
    openingStates: [{ ...scenario.openingStates[0], mode: "closed", angleRad: 0 }],
  });
  assert.throws(() => createFixedApertureMacOperators(sealed), /validated fixed-aperture/);
});
