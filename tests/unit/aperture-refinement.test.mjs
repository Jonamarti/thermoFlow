import test from "node:test";
import assert from "node:assert/strict";
import { scenarioBuildingKey } from "../../dist/packages/domain/src/index.js";
import {
  compareApertureObservations,
  restrictApertureObservation,
  runApertureRefinement,
} from "../../dist/packages/experiments/src/index.js";
import { createFixedApertureMacGrid } from "../../dist/packages/mesh/src/index.js";

const axes = ["x", "y", "z"];

function grid(h) {
  const building = {
    schemaVersion: 1,
    id: "restriction-test",
    heightM: 2,
    rooms: [{ id: "room", xM: 0, yM: 0, widthM: 2, depthM: 1 }],
    openings: [
      {
        id: "window",
        wallId: "x:2000:0:1000",
        kind: "window",
        offsetM: 0,
        widthM: 0.5,
        sillM: 0.5,
        heightM: 1,
        operation: "casement",
        hinge: "start",
        swing: "positive",
        shutter: false,
      },
    ],
  };
  return createFixedApertureMacGrid(building, {
    schemaVersion: 1,
    buildingId: building.id,
    buildingKey: scenarioBuildingKey(building),
    roomTemperatures: [{ roomId: "room", temperatureK: 305 }],
    exteriorTemperatureK: 300,
    openingStates: [
      { openingId: "window", mode: "casement", angleRad: Math.PI / 2, shutter: null },
    ],
    mesh: { cellSizeM: h },
    time: { durationS: 1, maxStepS: 1 / 64 },
  });
}

function field(g) {
  const value = ([x, y, z]) => x + 2 * y + 3 * z;
  return {
    temperatureK: Float64Array.from({ length: g.cellCount }, (_, i) => {
      return 300 + value(g.cellCenterM(i));
    }),
    velocity: Object.fromEntries(
      axes.map((axis) => [
        axis,
        Float64Array.from({ length: g.faceCounts[axis] }, (_, i) => {
          const face = g.faceInfo(axis, i);
          return face.boundary === "solid" ? 0 : value(face.centerM);
        }),
      ]),
    ),
  };
}

test("nested aperture observations preserve affine means and exact coarse masks", () => {
  const coarse = grid(0.5);
  const fine = grid(0.125);
  const a = restrictApertureObservation(coarse, field(coarse), 1);
  const b = restrictApertureObservation(fine, field(fine), 4);
  assert.deepEqual(a.shape, [4, 2, 4]);
  assert.deepEqual(b.temperatureK, a.temperatureK);
  assert.deepEqual(b.velocity, a.velocity);
  assert.deepEqual(b.weights, a.weights);
  assert.deepEqual(compareApertureObservations(a, b), {
    temperatureRmsK: 0,
    velocityRmsMps: 0,
  });
  assert.equal(a.weights.x.filter((weight) => weight === 0.5).length, 2);
  assert.equal(a.weights.y.filter((weight) => weight === 0.5).length, 0);
  assert.equal(a.weights.z.filter((weight) => weight === 0.5).length, 0);
  assert.throws(() => restrictApertureObservation(fine, field(fine), 3), /Non-nested/);
  assert.throws(() => restrictApertureObservation(fine, field(fine), 8), /Mixed coarse/);
});

test("restricted velocity RMS excludes solid nodes and halves aperture weights", () => {
  const g = grid(0.5);
  const a = restrictApertureObservation(g, field(g), 1);
  const b = restrictApertureObservation(g, field(g), 1);
  b.temperatureK.fill(0);
  b.temperatureK.set(a.temperatureK.map((value) => value + 2));
  for (const axis of axes) {
    for (let i = 0; i < b.velocity[axis].length; i++) {
      const weight = b.weights[axis][i];
      b.velocity[axis][i] += weight === 0 ? 100 : 3;
    }
  }
  assert.deepEqual(compareApertureObservations(a, b), {
    temperatureRmsK: 2,
    velocityRmsMps: 3,
  });
  const c = restrictApertureObservation(g, field(g), 1);
  const index = c.weights.x.findIndex((weight) => weight === 0.5);
  c.velocity.x[index] += 2;
  const weightSum = axes.reduce((sum, axis) => {
    return sum + c.weights[axis].reduce((total, weight) => total + weight, 0);
  }, 0);
  assert.equal(compareApertureObservations(a, c).velocityRmsMps, Math.sqrt(2 / weightSum));
});

test("aperture refinement smoke keeps geometry, fixed steps and common physical support", (t) => {
  const report = runApertureRefinement("smoke");
  assert.equal(report.cases.length, 4);
  assert.deepEqual(report.cases.map((c) => c.cells), [32, 32, 256, 256]);
  assert.deepEqual(report.cases.map((c) => c.totalSteps), [2, 4, 2, 4]);
  for (const c of report.cases) {
    assert.equal(c.apertureAreaM2, 0.5);
    assert.deepEqual(c.rows.map((row) => row.timeS), [0, 1 / 64, 1 / 32]);
    assert.equal(c.rows.at(-1).work.accepted, c.totalSteps);
    assert.equal(c.rows.at(-1).work.attempts, c.totalSteps);
    assert.ok(c.rows.at(-1).grossInflowM3 > 0);
    assert.ok(c.rows.at(-1).apertureHeatJ < 0);
    assert.ok(c.maxThermalError <= 1e-10);
    assert.ok(c.maxCfl <= 1);
  }
  assert.equal(report.spatial.length, 4);
  assert.equal(report.temporal.length, 6);
  assert.equal(report.spatialRatios.length, 0);
  assert.equal(report.temporalToSpatial.length, 2);
  for (const d of [...report.spatial, ...report.temporal]) {
    assert.ok(Number.isFinite(d.temperatureRmsK));
    assert.ok(Number.isFinite(d.velocityRmsMps));
    assert.ok(d.temperatureRmsK >= 0);
    assert.ok(d.velocityRmsMps >= 0);
  }
  assert.throws(() => runApertureRefinement("invalid"), /Unknown/);
  t.diagnostic(JSON.stringify({ kind: "aperture-refinement-smoke", spatial: report.spatial }));
});
