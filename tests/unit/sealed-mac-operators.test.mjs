import test from "node:test";
import assert from "node:assert/strict";
import { scenarioBuildingKey } from "../../dist/packages/domain/src/index.js";
import { createSealedMacGrid } from "../../dist/packages/mesh/src/index.js";
import { createSealedMacOperators } from "../../dist/packages/physics/src/index.js";

const axes = ["x", "y", "z"];

function box(widthM, depthM, heightM, cellSizeM) {
  const building = {
    schemaVersion: 1,
    id: "mac-operator-box",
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

function near(a, b, tolerance = 1e-10) {
  assert.ok(Math.abs(a - b) <= tolerance, a + " != " + b);
}

function dot(a, b) {
  let total = 0;
  for (let i = 0; i < a.length; i++) total += a[i] * b[i];
  return total;
}

function rms(a, b) {
  let total = 0;
  for (let i = 0; i < a.length; i++) total += (a[i] - b[i]) ** 2;
  return Math.sqrt(total / a.length);
}

function scalar(grid, fn) {
  return Float64Array.from({ length: grid.cellCount }, (_, i) => fn(i));
}

function interiorField(ops) {
  const field = ops.zeroFaceField();
  for (const axis of axes) {
    for (let i = 0; i < field[axis].length; i++) {
      if (ops.grid.faceInfo(axis, i).boundary === "interior") {
        field[axis][i] = (((i * 13 + axis.charCodeAt(0)) % 23) - 11) / 7;
      }
    }
  }
  return field;
}

test("constant scalar and zero velocity are exact null fields including a one-cell box", () => {
  for (const grid of [box(4, 3, 2.6, 0.7), box(4, 3, 2.6, 10)]) {
    const op = createSealedMacOperators(grid);
    const input = new Float64Array(grid.cellCount).fill(-7);
    const zero = op.zeroFaceField();
    assert.deepEqual(op.gradient(input), zero);
    assert.deepEqual(op.divergence(zero), new Float64Array(grid.cellCount));
    assert.deepEqual(op.negativeLaplacian(input), new Float64Array(grid.cellCount));
    assert.ok(Object.isFrozen(op) && Object.isFrozen(zero));
    const another = op.zeroFaceField();
    assert.notEqual(another.x, zero.x);
  }
});

test("one interior face has opposite conservative divergence contributions", () => {
  const grid = box(1, 0.3, 0.4, 0.5);
  assert.deepEqual(grid.shape, [2, 1, 1]);
  const op = createSealedMacOperators(grid);
  const field = op.zeroFaceField();
  field.x[grid.faceIndex("x", 1, 0, 0)] = 0.4;
  const divergence = op.divergence(field);
  near(divergence[0], 0.8);
  near(divergence[1], -0.8);
  near(divergence[0] * grid.cellVolumeM3, 0.4 * 0.3 * 0.4);
  near((divergence[0] + divergence[1]) * grid.cellVolumeM3, 0);
});

test("anisotropic grid gives exact interior linear gradient and zero boundary gradient", () => {
  const grid = box(4, 3, 2.6, 0.7);
  const op = createSealedMacOperators(grid);
  const input = scalar(grid, (i) => {
    const [x, y, z] = grid.cellCenterM(i);
    return 2 * x - 3 * y + 4 * z + 10;
  });
  const result = op.gradient(input);
  for (const [a, axis] of axes.entries()) {
    for (let i = 0; i < result[axis].length; i++) {
      const face = grid.faceInfo(axis, i);
      if (face.boundary === "sealed") assert.equal(result[axis][i], 0);
      else near(result[axis][i], [2, -3, 4][a]);
    }
  }
});

test("closed finite-volume divergence and gradient obey conservation and discrete adjunction", () => {
  const grid = box(4, 3, 2.6, 0.7);
  const op = createSealedMacOperators(grid);
  const s = scalar(grid, (i) => ((i * 19) % 31) - 15);
  const u = interiorField(op);
  const d = op.divergence(u);
  const g = op.gradient(s);
  near(d.reduce((a, b) => a + b, 0) * grid.cellVolumeM3, 0, 1e-9);
  let faceInner = 0;
  for (const [a, axis] of axes.entries()) {
    faceInner += dot(g[axis], u[axis]) * grid.faceAreasM2[axis] * grid.spacingM[a];
  }
  near(dot(s, d) * grid.cellVolumeM3, -faceInner, 1e-9);
});

test("negative Laplacian is symmetric, positive semidefinite and gauge invariant", () => {
  const grid = box(4, 3, 2.6, 0.7);
  const op = createSealedMacOperators(grid);
  const a = scalar(grid, (i) => ((i * 19) % 31) - 15);
  const b = scalar(grid, (i) => Math.sin(i / 7));
  const aa = op.negativeLaplacian(a);
  const ab = op.negativeLaplacian(b);
  const gauge = op.negativeLaplacian(a.map((x) => x + 23));
  const direct = op.divergence(op.gradient(a));
  for (let i = 0; i < aa.length; i++) {
    near(aa[i], gauge[i]);
    near(aa[i], -direct[i]);
  }
  const vol = grid.cellVolumeM3;
  near(dot(a, ab) * vol, dot(aa, b) * vol, 1e-9);
  const grad = op.gradient(a);
  let quadratic = 0;
  for (const axis of axes) quadratic += dot(grad[axis], grad[axis]) * vol;
  near(dot(a, aa) * vol, quadratic, 1e-9);
  assert.ok(quadratic > 0);
});

test("independent Neumann cosine eigenmode verifies second-order spatial convergence", (t) => {
  const errors = [];
  for (const n of [8, 16, 32]) {
    const grid = box(1, 0.01, 0.01, 1 / n);
    assert.deepEqual(grid.shape, [n, 1, 1]);
    const op = createSealedMacOperators(grid);
    const mode = scalar(grid, (i) => Math.cos((Math.PI * (i + 0.5)) / n));
    const actual = op.negativeLaplacian(mode);
    const discreteLambda = 4 * n ** 2 * Math.sin(Math.PI / (2 * n)) ** 2;
    actual.forEach((v, i) => near(v, discreteLambda * mode[i]));
    errors.push(
      rms(
        actual,
        mode.map((v) => Math.PI ** 2 * v),
      ),
    );
  }
  const ratios = [errors[0] / errors[1], errors[1] / errors[2]];
  t.diagnostic(JSON.stringify({ kind: "mac-laplacian", n: [8, 16, 32], errors, ratios }));
  for (const ratio of ratios) assert.ok(ratio >= 3.5 && ratio <= 4.5);
});

test("anisotropic three-dimensional cosine eigenmode matches independent eigenvalue", () => {
  const grid = box(4, 3, 2.6, 0.7);
  const op = createSealedMacOperators(grid);
  const [nx, ny, nz] = grid.shape;
  const mode = scalar(grid, (index) => {
    const [i, j, k] = grid.cellCoordinates(index);
    return (
      Math.cos((Math.PI * (i + 0.5)) / nx) *
      Math.cos((Math.PI * (j + 0.5)) / ny) *
      Math.cos((Math.PI * (k + 0.5)) / nz)
    );
  });
  const lambda = grid.shape.reduce(
    (sum, n, a) => sum + (4 * Math.sin(Math.PI / (2 * n)) ** 2) / grid.spacingM[a] ** 2,
    0,
  );
  op.negativeLaplacian(mode).forEach((v, i) => near(v, lambda * mode[i]));
});

test("closed 2x2 circulating face field is exactly divergence free", () => {
  const grid = box(2, 2, 1, 1);
  const op = createSealedMacOperators(grid);
  const u = op.zeroFaceField();
  u.x[grid.faceIndex("x", 1, 0, 0)] = 1;
  u.y[grid.faceIndex("y", 1, 1, 0)] = 1;
  u.x[grid.faceIndex("x", 1, 1, 0)] = -1;
  u.y[grid.faceIndex("y", 0, 1, 0)] = -1;
  assert.deepEqual(op.divergence(u), new Float64Array(4));
});

test("operators do not mutate inputs or share writable outputs", () => {
  const grid = box(4, 3, 2.6, 0.7);
  const op = createSealedMacOperators(grid);
  const input = scalar(grid, (i) => i / 3);
  const copy = new Float64Array(input);
  const g = op.gradient(input);
  const expected = new Float64Array(g.x);
  const d = op.divergence(g);
  assert.deepEqual(g.x, expected);
  d.fill(999);
  g.x.fill(888);
  assert.deepEqual(input, copy);
  assert.deepEqual(op.gradient(input).x, expected);
  assert.notEqual(op.negativeLaplacian(input), input);
});

test("malformed fields, open boundary fluxes and nonfinite calculations fail", () => {
  const grid = box(1, 0.3, 0.4, 0.5);
  const op = createSealedMacOperators(grid);
  const zero = op.zeroFaceField();
  for (const invalid of [
    null,
    { x: zero.x, y: zero.y },
    { ...zero, extra: 0 },
    { ...zero, x: new Float32Array(zero.x.length) },
    { ...zero, x: new Float64Array(1) },
  ]) {
    assert.throws(() => op.divergence(invalid));
  }
  for (const invalid of [
    new Float32Array(2),
    new Float64Array(1),
    new Float64Array([NaN, 0]),
    new Float64Array([Infinity, 0]),
    new Float64Array([-Number.MAX_VALUE, Number.MAX_VALUE]),
  ]) {
    assert.throws(() => op.gradient(invalid));
    assert.throws(() => op.negativeLaplacian(invalid));
  }
  zero.x[0] = 0.001;
  assert.throws(() => op.divergence(zero), /sealed boundary/);
  zero.x[0] = 0;
  zero.x[1] = NaN;
  assert.throws(() => op.divergence(zero), /Nonfinite/);
  zero.x[1] = Number.MAX_VALUE;
  assert.throws(() => op.divergence(zero), /Nonfinite/);
});

function composedLaplacian(op, field) {
  return op.divergence(op.gradient(field)).map((value) => (value === 0 ? 0 : -value));
}

test("fused negative Laplacian is bit-identical to composed MAC operators", () => {
  const grids = [
    box(4, 3, 2.6, 0.7),
    box(2, 0.3, 0.4, 0.5),
    box(0.3, 2, 0.4, 0.5),
    box(0.3, 0.4, 2, 0.5),
    box(1, 1, 1, 2),
    box(1, 1, 1, 1 / 16),
  ];
  for (const grid of grids) {
    const op = createSealedMacOperators(grid);
    for (const field of [
      scalar(grid, () => -0),
      scalar(grid, () => 3.125),
      scalar(grid, (i) => (((i * 19) % 31) - 15) / 7),
      scalar(grid, (i) => Math.sin(i / 7) * 1e100),
      scalar(grid, (i) => Math.cos(i / 11) * 1e-100),
    ]) {
      const input = new Float64Array(field);
      const expected = composedLaplacian(op, field);
      const actual = op.negativeLaplacian(field);
      assert.deepEqual(actual, expected);
      actual.fill(999);
      assert.deepEqual(op.negativeLaplacian(field), expected);
      assert.deepEqual(field, input);
      assert.deepEqual(createSealedMacOperators(grid).negativeLaplacian(field), expected);
    }
  }
});

test("fused negative Laplacian retains finite arithmetic checks after topology reuse", () => {
  const op = createSealedMacOperators(box(1, 0.3, 0.4, 0.5));
  assert.deepEqual(op.negativeLaplacian(new Float64Array([1, 1])), new Float64Array(2));
  for (const field of [
    new Float64Array([NaN, 0]),
    new Float64Array([0, Infinity]),
    new Float64Array([-Number.MAX_VALUE, Number.MAX_VALUE]),
    new Float64Array([0, Number.MAX_VALUE / 2]),
  ]) {
    assert.throws(() => composedLaplacian(op, field), RangeError);
    assert.throws(() => op.negativeLaplacian(field), RangeError);
  }
  assert.deepEqual(op.negativeLaplacian(new Float64Array([1, 1])), new Float64Array(2));
});

test("fused pressure matrix microbenchmark records performance without a timing gate", (t) => {
  const grid = box(1, 1, 1, 1 / 16);
  const op = createSealedMacOperators(grid);
  const field = scalar(grid, (i) => Math.sin(i / 7) + Math.cos(i / 31));
  const start = performance.now();
  const first = op.negativeLaplacian(field);
  const coldMs = performance.now() - start;
  assert.deepEqual(first, composedLaplacian(op, field));
  for (let i = 0; i < 8; i++) {
    op.negativeLaplacian(field);
    composedLaplacian(op, field);
  }
  let fusedMs = 0;
  let composedMs = 0;
  const repeats = 32;
  for (let i = 0; i < repeats; i++) {
    if (i % 2 === 0) {
      const before = performance.now();
      op.negativeLaplacian(field);
      fusedMs += performance.now() - before;
      const middle = performance.now();
      composedLaplacian(op, field);
      composedMs += performance.now() - middle;
    } else {
      const before = performance.now();
      composedLaplacian(op, field);
      composedMs += performance.now() - before;
      const middle = performance.now();
      op.negativeLaplacian(field);
      fusedMs += performance.now() - middle;
    }
  }
  t.diagnostic(
    JSON.stringify({
      kind: "mac-laplacian-performance",
      cells: grid.cellCount,
      repeats,
      coldMs,
      fusedMs,
      composedMs,
    }),
  );
});
