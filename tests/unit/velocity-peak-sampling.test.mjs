import test from "node:test";
import assert from "node:assert/strict";
import { scenarioBuildingKey } from "../../dist/packages/domain/src/index.js";
import { createSealedMacGrid } from "../../dist/packages/mesh/src/index.js";
import { createSealedMacOperators } from "../../dist/packages/physics/src/index.js";
import { diagnoseVelocityPeakSampling } from "../../dist/packages/experiments/src/index.js";

function fixture() {
  const building = {
    schemaVersion: 1,
    id: "velocity-peak",
    heightM: 1,
    rooms: [{ id: "room", xM: 0, yM: 0, widthM: 1, depthM: 1 }],
    openings: [],
  };
  const scenario = {
    schemaVersion: 1,
    buildingId: building.id,
    buildingKey: scenarioBuildingKey(building),
    roomTemperatures: [{ roomId: "room", temperatureK: 300 }],
    exteriorTemperatureK: 280,
    openingStates: [],
    mesh: { cellSizeM: 0.25 },
    time: { durationS: 1, maxStepS: 0.125 },
  };
  const grid = createSealedMacGrid(building, scenario);
  return { grid, velocity: createSealedMacOperators(grid).zeroFaceField() };
}

test("native maximum is preserved and local quadratic fit recovers exact off-node vertex", () => {
  const { grid, velocity } = fixture();
  for (let j = 0; j < 4; j++) {
    const index = grid.faceIndex("x", 2, j, 1);
    const y = grid.faceInfo("x", index).centerM[1];
    velocity.x[index] = 2 - 16 * (y - 0.4375) ** 2;
  }
  const d = diagnoseVelocityPeakSampling(grid, velocity);
  assert.equal(d.x.native.valueMps, 1.9375);
  assert.deepEqual(d.x.native.positionM, [0.5, 0.375, 0.375]);
  assert.equal(d.x.bestLineValueMps, 2);
  const fit = d.x.lineFits.find((line) => line.direction === "y");
  assert.equal(fit.offsetCells, 0.25);
  assert.deepEqual(fit.positionM, [0.5, 0.4375, 0.375]);
  assert.equal(d.y.native.faceIndex, null);
  assert.equal(d.y.bestLineValueMps, 0);
  assert.ok(Object.isFrozen(d.x.lineFits));
  assert.ok(Object.isFrozen(fit.positionM));
  velocity.x.fill(0);
  assert.equal(d.x.bestLineValueMps, 2);
});

test("boundary-adjacent peaks do not extrapolate; first native tie is deterministic", () => {
  const { grid, velocity } = fixture();
  const first = grid.faceIndex("x", 1, 0, 0);
  const second = grid.faceIndex("x", 2, 0, 0);
  velocity.x[first] = 1;
  velocity.x[second] = 1;
  const d = diagnoseVelocityPeakSampling(grid, velocity);
  assert.equal(d.x.native.faceIndex, first);
  assert.deepEqual(
    d.x.lineFits.map((fit) => fit.direction),
    ["x"],
  );
  assert.equal(d.x.lineFits[0].offsetCells, 0.5);
  velocity.x[grid.faceIndex("x", 3, 0, 0)] = 1;
  velocity.x[first] = 0;
  velocity.x[second] = 2;
  velocity.x[grid.faceIndex("x", 3, 0, 0)] = 2;
  const tied = diagnoseVelocityPeakSampling(grid, velocity);
  assert.equal(tied.x.native.faceIndex, second);
});

test("zero and nonpositive fields report no peak; invalid fields fail explicitly", () => {
  const { grid, velocity } = fixture();
  velocity.x[grid.faceIndex("x", 1, 1, 1)] = -1;
  const d = diagnoseVelocityPeakSampling(grid, velocity);
  assert.deepEqual(d.x.native, { valueMps: 0, faceIndex: null, positionM: null });
  assert.deepEqual(d.x.lineFits, []);
  assert.throws(() => diagnoseVelocityPeakSampling(grid, { ...velocity, x: new Float64Array(1) }));
  velocity.x[grid.faceIndex("x", 1, 1, 1)] = Infinity;
  assert.throws(() => diagnoseVelocityPeakSampling(grid, velocity), /Nonfinite/);
  velocity.x[grid.faceIndex("x", 1, 1, 1)] = 0;
  velocity.x[grid.faceIndex("x", 0, 0, 0)] = 1;
  assert.throws(() => diagnoseVelocityPeakSampling(grid, velocity), /sealed velocity/);
});

function gridFor(xM, yM) {
  const b = {
    schemaVersion: 1,
    id: "peak-axis-test",
    heightM: 1,
    rooms: [{ id: "room", xM, yM, widthM: 1, depthM: 1 }],
    openings: [],
  };
  return createSealedMacGrid(b, {
    schemaVersion: 1,
    buildingId: b.id,
    buildingKey: scenarioBuildingKey(b),
    roomTemperatures: [{ roomId: "room", temperatureK: 300 }],
    exteriorTemperatureK: 280,
    openingStates: [],
    mesh: { cellSizeM: 0.25 },
    time: { durationS: 1, maxStepS: 0.125 },
  });
}
function run(x0, y0) {
  const grid = gridFor(x0, y0),
    v = createSealedMacOperators(grid).zeroFaceField();
  // y faces: normal index 2 (interior). Tangential parabola maxima at
  // x offset -1/4 cell and z offset +1/4, with differing curvatures.
  for (let i = 0; i < 4; i++)
    for (let k = 0; k < 4; k++) {
      const ix = grid.faceIndex("y", i, 2, k);
      v.y[ix] = 4 - (i - 1 + 0.25) ** 2 - 2 * (k - 1 - 0.25) ** 2;
    }
  // z faces: fixed interior level, opposite offsets in x and y.
  for (let i = 0; i < 4; i++)
    for (let j = 0; j < 4; j++) {
      const ix = grid.faceIndex("z", i, j, 2);
      v.z[ix] = 3 - 1.5 * (i - 1 - 0.25) ** 2 - (j - 1 + 0.25) ** 2;
    }
  return diagnoseVelocityPeakSampling(grid, v);
}
const near = (x, y) => assert.ok(Math.abs(x - y) < 1e-12, [x, y]);
test("signed off-node peaks in Y and Z retain physical coordinates under translation", () => {
  const a = run(0, 0),
    b = run(2, 3);
  for (const axis of ["y", "z"]) {
    assert.equal(a[axis].native.faceIndex, b[axis].native.faceIndex);
    assert.equal(a[axis].native.valueMps, b[axis].native.valueMps);
    assert.deepEqual(
      b[axis].native.positionM,
      a[axis].native.positionM.map((n, i) => n + [2, 3, 0][i]),
    );
    assert.equal(b[axis].lineFits.length, a[axis].lineFits.length);
    for (const [i, f] of a[axis].lineFits.entries()) {
      const other = b[axis].lineFits[i];
      assert.equal(other.direction, f.direction);
      near(other.offsetCells, f.offsetCells);
      assert.deepEqual(
        other.positionM,
        f.positionM.map((n, i) => n + [2, 3, 0][i]),
      );
    }
  }
  assert.deepEqual(
    a.y.lineFits.filter((f) => f.direction !== "y").map((f) => [f.direction, f.offsetCells]),
    [
      ["x", -0.25],
      ["z", 0.25],
    ],
  );
  assert.deepEqual(
    a.z.lineFits.filter((f) => f.direction !== "z").map((f) => [f.direction, f.offsetCells]),
    [
      ["x", 0.25],
      ["y", -0.25],
    ],
  );
});
test("best line estimate is not the sum of axis uplifts or the manufactured full-plane maximum", () => {
  const a = run(0, 0);
  for (const [axis, maximum] of [
    ["y", 4],
    ["z", 3],
  ]) {
    const { native, lineFits, bestLineValueMps } = a[axis];
    const tangential = lineFits.filter((f) => f.direction !== axis);
    assert.ok(bestLineValueMps > native.valueMps);
    assert.equal(bestLineValueMps, Math.max(native.valueMps, ...lineFits.map((f) => f.valueMps)));
    assert.ok(bestLineValueMps < maximum);
    near(
      native.valueMps + tangential.reduce((s, f) => s + f.valueMps - native.valueMps, 0),
      maximum,
    );
  }
});
