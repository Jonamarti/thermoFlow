import test from "node:test";
import assert from "node:assert/strict";
import { scenarioBuildingKey } from "../../dist/packages/domain/src/index.js";
import { createFixedApertureMacGrid } from "../../dist/packages/mesh/src/index.js";
import {
  createFixedApertureDualCarrier,
  createFixedApertureMacOperators,
} from "../../dist/packages/physics/src/index.js";

const axes = ["x", "y", "z"];

function near(actual, expected, tolerance = 1e-12) {
  assert.ok(Math.abs(actual - expected) <= tolerance, actual + " != " + expected);
}

function fixture(axis, sign, lengths = [1, 1, 2], h = 1, partial = false) {
  const [widthM, depthM, heightM] = lengths;
  const normal = axis === "x" ? 0 : 1;
  const tangent = 1 - normal;
  const mm = (value) => Math.round(value * 1000);
  const wallId = [axis, sign === -1 ? 0 : mm(lengths[normal]), 0, mm(lengths[tangent])].join(":");
  const building = {
    schemaVersion: 1,
    id: "open-thermal",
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
    roomTemperatures: [{ roomId: "room", temperatureK: 300 }],
    exteriorTemperatureK: 280,
    openingStates: [
      { openingId: "window", mode: "casement", angleRad: Math.PI / 2, shutter: null },
    ],
    mesh: { cellSizeM: h },
    time: { durationS: 1, maxStepS: 0.01 },
  };
  return createFixedApertureMacGrid(building, scenario);
}

function exchange(grid, signedFlow) {
  const axis = grid.aperture.axis;
  const sign = grid.aperture.outwardSign;
  const normal = axis === "x" ? 0 : 1;
  const low = [0, 0, 0];
  low[normal] = sign === -1 ? 0 : grid.shape[normal];
  const high = [...low];
  high[2]++;
  const velocity = createFixedApertureMacOperators(grid).zeroFaceField();
  velocity[axis][grid.faceIndex(axis, ...low)] = (-sign * signedFlow) / grid.faceAreasM2[axis];
  velocity[axis][grid.faceIndex(axis, ...high)] = (sign * signedFlow) / grid.faceAreasM2[axis];
  velocity.z[grid.faceIndex("z", 0, 0, 1)] = signedFlow / grid.faceAreasM2.z;
  return { velocity, low, high };
}

test("single aperture half-volume retains its full physical face and a constraint midplane", () => {
  for (const axis of ["x", "y"]) {
    for (const sign of [-1, 1]) {
      const grid = fixture(axis, sign, [1, 1, 1]);
      const velocity = createFixedApertureMacOperators(grid).zeroFaceField();
      const index = sign === -1 ? 0 : 1;
      velocity[axis][index] = sign * 0.4;
      const op = createFixedApertureDualCarrier(grid, velocity);
      const cell = op.dualCell(axis, index);
      near(cell.volumeM3, 0.5);
      near(cell.divergencePerS, 0.4);
      near(cell.expectedDivergencePerS, 0.4);
      near(cell.divergenceIdentityErrorPerS, 0);
      near(cell.outgoingRatePerS, 0.8);
      const opening = cell.interfaces.find((face) => face.kind === "aperture");
      assert.deepEqual(opening, {
        axis,
        side: sign,
        kind: "aperture",
        neighborIndex: null,
        primalFaceIndex: index,
        areaM2: 1,
        outwardVolumeFlowM3S: 0.4,
      });
      const constraint = cell.interfaces.find((face) => face.kind === "constraint");
      near(constraint.areaM2, 1);
      near(constraint.outwardVolumeFlowM3S, -0.2);
      assert.equal(constraint.neighborIndex, 1 - index);
      const solid = cell.interfaces.filter((face) => face.kind === "solid");
      assert.equal(solid.length, 4);
      for (const face of solid) {
        near(face.areaM2, 0.5);
        assert.equal(face.outwardVolumeFlowM3S, 0);
      }
    }
  }
});

test("balanced exchange splits opposite physical aperture subfaces before upwinding", () => {
  for (const axis of ["x", "y"]) {
    for (const sign of [-1, 1]) {
      for (const signedFlow of [-0.5, 0.5]) {
        const grid = fixture(axis, sign);
        const { velocity, low, high } = exchange(grid, signedFlow);
        const op = createFixedApertureDualCarrier(grid, velocity);
        const lower = op.dualCell(axis, grid.faceIndex(axis, ...low));
        const upper = op.dualCell(axis, grid.faceIndex(axis, ...high));
        near(lower.volumeM3, 0.5);
        near(upper.volumeM3, 0.5);
        near(lower.divergencePerS, 0);
        near(upper.divergencePerS, 0);
        near(lower.outgoingRatePerS, 1);
        near(upper.outgoingRatePerS, 1);
        const z = op.dualCell("z", grid.faceIndex("z", 0, 0, 1));
        assert.equal(z.volumeM3, 1);
        const aperture = z.interfaces.filter((face) => face.kind === "aperture");
        assert.equal(aperture.length, 2);
        for (const face of aperture) {
          assert.equal(face.axis, axis);
          assert.equal(face.side, sign);
          near(face.areaM2, 0.5);
        }
        assert.equal(aperture[0].primalFaceIndex, grid.faceIndex(axis, ...low));
        assert.equal(aperture[1].primalFaceIndex, grid.faceIndex(axis, ...high));
        near(aperture[0].outwardVolumeFlowM3S, -signedFlow / 2);
        near(aperture[1].outwardVolumeFlowM3S, signedFlow / 2);
        near(z.divergencePerS, 0);
        near(z.outgoingRatePerS, 0.5);
      }
    }
  }
});

function independentPrimalDivergence(grid, velocity, index) {
  const cell = grid.cellCoordinates(index);
  let result = 0;
  for (const [direction, axis] of axes.entries()) {
    const upper = [...cell];
    upper[direction]++;
    const minus = velocity[axis][grid.faceIndex(axis, ...cell)];
    const plus = velocity[axis][grid.faceIndex(axis, ...upper)];
    result += (plus - minus) / grid.spacingM[direction];
  }
  return result;
}

test("all active anisotropic dual volumes satisfy independent divergence and face reciprocity", (t) => {
  let checked = 0;
  let maxError = 0;
  let mixedPhysicalSides = 0;
  let constraintCount = 0;
  for (const axis of ["x", "y"]) {
    for (const sign of [-1, 1]) {
      const grid = fixture(axis, sign, [2, 1.2, 1.5], 0.6, true);
      assert.deepEqual(grid.shape, [4, 2, 3]);
      const mac = createFixedApertureMacOperators(grid);
      for (let k = 1; k <= 4; k++) {
        const velocity = mac.zeroFaceField();
        for (const component of axes) {
          for (let i = 0; i < velocity[component].length; i++) {
            if (grid.faceInfo(component, i).boundary !== "solid") {
              velocity[component][i] = Math.sin(i * 1.37 + k * 0.61 + axes.indexOf(component));
            }
          }
        }
        const op = createFixedApertureDualCarrier(grid, velocity);
        let maxPrimal = 0;
        for (let i = 0; i < grid.cellCount; i++) {
          maxPrimal = Math.max(maxPrimal, Math.abs(independentPrimalDivergence(grid, velocity, i)));
        }
        near(op.maxPrimalDivergencePerS, maxPrimal);
        for (const component of axes) {
          for (let i = 0; i < velocity[component].length; i++) {
            const node = grid.faceInfo(component, i);
            if (node.boundary === "solid") continue;
            const cell = op.dualCell(component, i);
            const adjacent = [node.minusCell, node.plusCell].filter((j) => j !== null);
            const expected = adjacent.reduce(
              (sum, j) => sum + independentPrimalDivergence(grid, velocity, j) / adjacent.length,
              0,
            );
            near(cell.volumeM3, (grid.cellVolumeM3 * adjacent.length) / 2);
            near(cell.divergencePerS, expected);
            near(cell.expectedDivergencePerS, expected);
            maxError = Math.max(maxError, Math.abs(cell.divergencePerS - expected));
            checked++;
            let outgoing = 0;
            for (const face of cell.interfaces) {
              outgoing += Math.max(face.outwardVolumeFlowM3S, 0);
              if (face.kind === "internal") {
                const other = op.dualCell(component, face.neighborIndex);
                const reverse = other.interfaces.find(
                  (f) => f.axis === face.axis && f.side === -face.side && f.neighborIndex === i,
                );
                assert.equal(reverse.kind, "internal");
                assert.equal(reverse.areaM2, face.areaM2);
                near(reverse.outwardVolumeFlowM3S, -face.outwardVolumeFlowM3S);
              } else if (face.kind === "constraint") {
                constraintCount++;
                assert.equal(grid.faceInfo(component, face.neighborIndex).boundary, "solid");
                assert.equal(face.primalFaceIndex, null);
              } else {
                const primal = grid.faceInfo(face.axis, face.primalFaceIndex);
                assert.equal(primal.boundary, face.kind);
                const area = primal.areaM2 / (component === face.axis ? 1 : 2);
                near(face.areaM2, area);
                near(
                  face.outwardVolumeFlowM3S,
                  face.side * area * velocity[face.axis][face.primalFaceIndex],
                );
                assert.equal(face.neighborIndex, null);
              }
            }
            near(cell.outgoingRatePerS, outgoing / cell.volumeM3);
            for (const direction of axes) {
              for (const side of [-1, 1]) {
                const boundary = cell.interfaces.filter(
                  (face) => face.axis === direction && face.side === side,
                );
                const totalArea = boundary.reduce((sum, face) => sum + face.areaM2, 0);
                const expectedArea =
                  (grid.faceAreasM2[direction] * (direction === component ? 2 : adjacent.length)) /
                  2;
                near(totalArea, expectedArea);
                if (
                  boundary.some((face) => face.kind === "solid") &&
                  boundary.some((face) => face.kind === "aperture")
                ) {
                  mixedPhysicalSides++;
                }
              }
            }
          }
        }
      }
    }
  }
  assert.ok(checked > 0);
  assert.ok(mixedPhysicalSides > 0);
  assert.ok(constraintCount > 0);
  t.diagnostic(JSON.stringify({ checked, maxError, mixedPhysicalSides, constraintCount }));
});

test("frozen dual carrier owns input fields and rejects solid nodes and invalid carriers", () => {
  const grid = fixture("x", 1);
  const mac = createFixedApertureMacOperators(grid);
  const { velocity, low } = exchange(grid, 0.5);
  const op = createFixedApertureDualCarrier(grid, velocity);
  const index = grid.faceIndex("x", ...low);
  const result = op.dualCell("x", index);
  assert.ok(Object.isFrozen(op));
  assert.ok(Object.isFrozen(result));
  assert.ok(Object.isFrozen(result.interfaces));
  for (const face of result.interfaces) assert.ok(Object.isFrozen(face));
  for (const axis of axes) velocity[axis].fill(0);
  assert.deepEqual(op.dualCell("x", index), result);
  const rest = createFixedApertureDualCarrier(grid, velocity);
  assert.equal(rest.dualCell("x", index).outgoingRatePerS, 0);
  assert.throws(() => op.dualCell("x", 0), /not an active dual cell/);
  assert.throws(() => op.dualCell("z", -1));
  assert.throws(() => op.dualCell("invalid", 0));
  const invalid = mac.zeroFaceField();
  invalid.x[0] = 1;
  assert.throws(() => createFixedApertureDualCarrier(grid, invalid), /solid boundary/);
  invalid.x[0] = 0;
  invalid.x[index] = Infinity;
  assert.throws(() => createFixedApertureDualCarrier(grid, invalid), /Nonfinite/);
  assert.throws(() =>
    createFixedApertureDualCarrier(grid, { ...invalid, x: new Float32Array(invalid.x.length) }),
  );
});
