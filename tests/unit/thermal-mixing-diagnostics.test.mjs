import test from "node:test";
import assert from "node:assert/strict";
import { scenarioBuildingKey } from "../../dist/packages/domain/src/index.js";
import { diagnoseDonorCellThermalMixing } from "../../dist/packages/experiments/src/index.js";
import { createSealedMacGrid } from "../../dist/packages/mesh/src/index.js";
import {
  createSealedMacOperators,
  createSealedThermalAdvection,
} from "../../dist/packages/physics/src/index.js";

function box() {
  const building = {
    schemaVersion: 1,
    id: "mixing-box",
    heightM: 0.4,
    rooms: [{ id: "room", xM: 0, yM: 0, widthM: 2.4, depthM: 2 }],
    openings: [],
  };
  const scenario = {
    schemaVersion: 1,
    buildingId: building.id,
    buildingKey: scenarioBuildingKey(building),
    roomTemperatures: [{ roomId: "room", temperatureK: 300 }],
    exteriorTemperatureK: 280,
    openingStates: [],
    mesh: { cellSizeM: 1.2 },
    time: { durationS: 1, maxStepS: 0.125 },
  };
  return createSealedMacGrid(building, scenario);
}

function carrier(grid) {
  const u = createSealedMacOperators(grid).zeroFaceField();
  u.x[grid.faceIndex("x", 1, 0, 0)] = 1.2;
  u.y[grid.faceIndex("y", 1, 1, 0)] = 1;
  u.x[grid.faceIndex("x", 1, 1, 0)] = -1.2;
  u.y[grid.faceIndex("y", 0, 1, 0)] = -1;
  return u;
}

function near(value, expected, tolerance = 1e-10) {
  assert.ok(Math.abs(value - expected) <= tolerance, value + " != " + expected);
}

test("donor-cell artificial mixing has the analytic face dissipation on an anisotropic cycle", () => {
  const grid = box();
  assert.deepEqual(grid.shape, [2, 2, 1]);
  const u = carrier(grid);
  const initial = new Float64Array([300, 302, 304, 306]);
  const diagnostic = diagnoseDonorCellThermalMixing(grid, initial, u, 0.02);
  const molecular = 0.02 * (2 * 4 * (0.4 / 1.2) + 2 * 16 * 0.48);
  near(diagnostic.maxNumericalDiffusivityM2S, 0.72);
  near(diagnostic.maxFacePeclet, 72);
  near(diagnostic.numericalInteriorDissipationK2M3S, 9.6);
  near(diagnostic.molecularInteriorDissipationK2M3S, molecular);
  near(diagnostic.numericalToMolecularDissipation, 9.6 / molecular);
  // For this exact circulation and zero divergence the Euler variance change
  // is the semidiscrete sink plus the known quadratic-in-dt term.
  const dt = 0.125;
  const next = createSealedThermalAdvection(grid, u).step(initial, dt).temperatureK;
  const centeredEnergy = (field) =>
    field.reduce((sum, value) => sum + 0.5 * grid.cellVolumeM3 * (value - 303) ** 2, 0);
  const incrementsSquared = next.reduce((sum, value, i) => sum + (value - initial[i]) ** 2, 0);
  near(
    centeredEnergy(next) - centeredEnergy(initial),
    -dt * diagnostic.numericalInteriorDissipationK2M3S +
      0.5 * grid.cellVolumeM3 * incrementsSquared,
  );
  assert.deepEqual(initial, new Float64Array([300, 302, 304, 306]));
  assert.deepEqual(u, carrier(grid));
  assert.deepEqual(diagnoseDonorCellThermalMixing(grid, initial, u, 0.02), diagnostic);
});

test("rest, uniform fields and absent molecular diffusion have explicit diagnostic semantics", () => {
  const grid = box();
  const u = carrier(grid);
  const field = new Float64Array([300, 302, 304, 306]);
  const rest = createSealedMacOperators(grid).zeroFaceField();
  const zero = diagnoseDonorCellThermalMixing(grid, field, rest, 0.02);
  assert.equal(zero.numericalInteriorDissipationK2M3S, 0);
  assert.equal(zero.maxFacePeclet, 0);
  assert.equal(zero.numericalToMolecularDissipation, 0);
  assert.ok(zero.molecularInteriorDissipationK2M3S > 0);
  const uniform = diagnoseDonorCellThermalMixing(grid, new Float64Array(4).fill(300), u, 0.02);
  assert.equal(uniform.numericalInteriorDissipationK2M3S, 0);
  assert.equal(uniform.molecularInteriorDissipationK2M3S, 0);
  assert.equal(uniform.numericalToMolecularDissipation, null);
  const noDiffusion = diagnoseDonorCellThermalMixing(grid, field, u, 0);
  assert.equal(noDiffusion.maxFacePeclet, null);
  assert.equal(noDiffusion.numericalToMolecularDissipation, null);
  near(noDiffusion.numericalInteriorDissipationK2M3S, 9.6);
});

test("mixing diagnostic rejects invalid fields, wall velocity and arithmetic", () => {
  const grid = box();
  const field = new Float64Array([300, 302, 304, 306]);
  const u = carrier(grid);
  assert.throws(() => diagnoseDonorCellThermalMixing(grid, field, u, -1), RangeError);
  assert.throws(() => diagnoseDonorCellThermalMixing(grid, new Float64Array(1), u, 1));
  assert.throws(() =>
    diagnoseDonorCellThermalMixing(grid, new Float64Array([300, 302, 0, 306]), u, 1),
  );
  assert.throws(() =>
    diagnoseDonorCellThermalMixing(grid, new Float64Array([300, 302, 1e308, 306]), u, 1),
  );
  assert.throws(() =>
    diagnoseDonorCellThermalMixing(grid, field, { ...u, z: new Float64Array(1) }, 1),
  );
  u.x[0] = 0.1;
  assert.throws(() => diagnoseDonorCellThermalMixing(grid, field, u, 1), /sealed/);
  u.x[0] = NaN;
  assert.throws(() => diagnoseDonorCellThermalMixing(grid, field, u, 1), /Nonfinite/);
});
