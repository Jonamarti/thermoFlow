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
