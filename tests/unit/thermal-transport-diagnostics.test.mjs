import test from "node:test";
import assert from "node:assert/strict";
import {
  ADIABATIC_THERMAL_BOUNDARIES,
  scenarioBuildingKey,
} from "../../dist/packages/domain/src/index.js";
import { createSealedMacGrid } from "../../dist/packages/mesh/src/index.js";
import {
  createSealedMacOperators,
  createSealedThermalAdvection,
  createThermalBoundaryDiffusion,
  diagnoseThermalTransport,
} from "../../dist/packages/physics/src/index.js";
import { SealedConvectionSimulation } from "../../dist/packages/simulation/src/index.js";

const axes = ["x", "y", "z"];
const rhoCv = 1.2 * 718;

function box(widthM, depthM, heightM, cellSizeM) {
  const building = {
    schemaVersion: 1,
    id: "transport-box",
    heightM,
    rooms: [{ id: "room", xM: 0, yM: 0, widthM, depthM }],
    openings: [],
  };
  const scenario = {
    schemaVersion: 1,
    buildingId: building.id,
    buildingKey: scenarioBuildingKey(building),
    roomTemperatures: [{ roomId: "room", temperatureK: 300 }],
    exteriorTemperatureK: 280,
    openingStates: [],
    mesh: { cellSizeM },
    time: { durationS: 1, maxStepS: 0.125 },
  };
  return { building, scenario, grid: createSealedMacGrid(building, scenario) };
}

function conditions(surfaces = {}) {
  return {
    schemaVersion: 1,
    surfaces: { ...ADIABATIC_THERMAL_BOUNDARIES.surfaces, ...surfaces },
  };
}

function near(value, expected, tolerance = 1e-10) {
  assert.ok(Math.abs(value - expected) <= tolerance, value + " != " + expected);
}

function rest(grid) {
  return createSealedMacOperators(grid).zeroFaceField();
}

function checkUpdate(grid, temperature, flux, dt, updated) {
  const delta = new Float64Array(grid.cellCount);
  for (const axis of axes) {
    for (let i = 0; i < grid.faceCounts[axis]; i++) {
      const face = grid.faceInfo(axis, i);
      const energy = dt * face.areaM2 * flux[axis][i];
      if (face.minusCell !== null) delta[face.minusCell] -= energy;
      if (face.plusCell !== null) delta[face.plusCell] += energy;
    }
  }
  for (let i = 0; i < temperature.length; i++) {
    near(updated[i], temperature[i] + delta[i] / (rhoCv * grid.cellVolumeM3), 1e-9);
  }
}

test("affine field has exact gradient and Fourier flux including prescribed walls", () => {
  const { grid } = box(4, 2, 1.5, 1);
  const k = 8.616;
  const boundaries = conditions({
    xMin: { kind: "temperature", temperatureK: 290 },
    xMax: { kind: "temperature", temperatureK: 310 },
  });
  const temperature = Float64Array.from(
    { length: grid.cellCount },
    (_, i) => 290 + 5 * grid.cellCenterM(i)[0],
  );
  const field = diagnoseThermalTransport(grid, k, boundaries, temperature, rest(grid));
  assert.equal(field.wallGradientAvailable, true);
  for (const axis of axes) {
    for (let i = 0; i < grid.faceCounts[axis]; i++) {
      near(field.gradientKPerM[axis][i], axis === "x" ? 5 : 0);
      near(field.conductiveFluxWm2[axis][i], axis === "x" ? -5 * k : 0);
      assert.equal(field.advectiveFluxWm2[axis][i], 0);
    }
  }
  const diffusion = createThermalBoundaryDiffusion(grid, k, boundaries);
  const next = diffusion.step(temperature, 0.125);
  checkUpdate(grid, temperature, field.conductiveFluxWm2, 0.125, next.temperatureK);
  next.temperatureK.forEach((value, i) => near(value, temperature[i]));
});

test("six wall flux signs and Robin/Dirichlet resistance agree with power ledger", () => {
  const { grid } = box(2, 3, 4, 4);
  const boundaries = conditions({
    xMin: { kind: "exchange", exteriorTemperatureK: 280, coefficientWm2K: 4 },
    xMax: { kind: "temperature", temperatureK: 310 },
    yMin: { kind: "flux", fluxWm2: 5 },
    yMax: { kind: "flux", fluxWm2: -6 },
    floor: { kind: "flux", fluxWm2: -7 },
    ceiling: { kind: "flux", fluxWm2: 8 },
  });
  const temperature = new Float64Array([300]);
  const d = diagnoseThermalTransport(grid, 2, boundaries, temperature, rest(grid));
  const expected = { x: [-20 / 0.75, -20], y: [5, 6], z: [-7, -8] };
  const surfaces = ["xMin", "xMax", "yMin", "yMax", "floor", "ceiling"];
  const diffusion = createThermalBoundaryDiffusion(grid, 2, boundaries);
  const power = diffusion.diagnose(temperature).surfacePowerW;
  for (const [normal, axis] of axes.entries()) {
    for (let i = 0; i < 2; i++) {
      near(d.conductiveFluxWm2[axis][i], expected[axis][i]);
      near(d.gradientKPerM[axis][i], -expected[axis][i] / 2);
      near(
        power[surfaces[normal * 2 + i]],
        expected[axis][i] * grid.faceAreasM2[axis] * (i === 0 ? 1 : -1),
      );
      assert.equal(d.advectiveFluxWm2[axis][i], 0);
    }
  }
  checkUpdate(
    grid,
    temperature,
    d.conductiveFluxWm2,
    0.125,
    diffusion.step(temperature, 0.125).temperatureK,
  );
});

test("zero conductivity preserves prescribed heat but marks wall gradients unavailable", () => {
  const { grid } = box(2, 1, 1, 1);
  const boundaries = conditions({ floor: { kind: "flux", fluxWm2: 12 } });
  const d = diagnoseThermalTransport(grid, 0, boundaries, new Float64Array([300, 310]), rest(grid));
  assert.equal(d.wallGradientAvailable, false);
  assert.equal(d.gradientKPerM.x[grid.faceIndex("x", 1, 0, 0)], 10);
  assert.equal(d.conductiveFluxWm2.x[grid.faceIndex("x", 1, 0, 0)], 0);
  assert.equal(d.gradientKPerM.z[grid.faceIndex("z", 0, 0, 0)], 0);
  assert.equal(d.conductiveFluxWm2.z[grid.faceIndex("z", 0, 0, 0)], 12);
});

test("donor-cell internal energy flux has both signs and reconstructs the transport step", () => {
  const { grid } = box(2, 1, 2, 1);
  const u = rest(grid);
  u.x[grid.faceIndex("x", 1, 0, 0)] = 0.1;
  u.x[grid.faceIndex("x", 1, 0, 1)] = -0.1;
  u.z[grid.faceIndex("z", 0, 0, 1)] = -0.1;
  u.z[grid.faceIndex("z", 1, 0, 1)] = 0.1;
  const t = new Float64Array([295, 300, 305, 310]);
  const adv = createSealedThermalAdvection(grid, u);
  const d = diagnoseThermalTransport(grid, 8.616, conditions(), t, u);
  near(d.advectiveFluxWm2.x[grid.faceIndex("x", 1, 0, 0)], rhoCv * 295 * 0.1);
  near(d.advectiveFluxWm2.x[grid.faceIndex("x", 1, 0, 1)], -rhoCv * 310 * 0.1);
  near(d.advectiveFluxWm2.z[grid.faceIndex("z", 0, 0, 1)], -rhoCv * 305 * 0.1);
  near(d.advectiveFluxWm2.z[grid.faceIndex("z", 1, 0, 1)], rhoCv * 300 * 0.1);
  for (const axis of axes) {
    for (let i = 0; i < grid.faceCounts[axis]; i++) {
      if (grid.faceInfo(axis, i).boundary === "sealed") {
        assert.equal(d.advectiveFluxWm2[axis][i], 0);
      }
    }
  }
  checkUpdate(grid, t, d.advectiveFluxWm2, 0.125, adv.step(t, 0.125).temperatureK);
  // The operator owns the original carrier rates; mutating the input cannot alter its diagnostic.
  u.x.fill(0);
  assert.deepEqual(adv.energyFluxWm2(t), d.advectiveFluxWm2);
  assert.throws(() => diagnoseThermalTransport(grid, 1, conditions(), t, u));
  assert.throws(() => adv.energyFluxWm2(new Float64Array([0, 300, 300, 300])));
});

test("cosine cell averages give second-order gradient convergence", (t) => {
  const errors = [];
  for (const n of [4, 8, 16]) {
    const { grid } = box(1, 1, 1, 1 / n);
    const angle = Math.PI / (2 * n);
    const amplitude = (5 * Math.sin(angle)) / angle;
    const field = Float64Array.from(
      { length: grid.cellCount },
      (_, i) => 300 + amplitude * Math.cos(Math.PI * grid.cellCenterM(i)[0]),
    );
    const d = diagnoseThermalTransport(grid, 1, conditions(), field, rest(grid));
    let squared = 0;
    let count = 0;
    for (let i = 0; i < grid.faceCounts.x; i++) {
      const face = grid.faceInfo("x", i);
      if (face.boundary !== "interior") continue;
      const exact = -5 * Math.PI * Math.sin(Math.PI * face.centerM[0]);
      squared += (d.gradientKPerM.x[i] - exact) ** 2;
      count++;
    }
    errors.push(Math.sqrt(squared / count));
  }
  const ratios = [errors[0] / errors[1], errors[1] / errors[2]];
  for (const ratio of ratios) assert.ok(ratio >= 3.5 && ratio <= 4.5);
  t.diagnostic(JSON.stringify({ kind: "thermal-gradient-refinement", errors, ratios }));
});

test("simulation diagnostics are caller-owned, current and isolated from physical commands", () => {
  const { building, scenario, grid } = box(2, 1, 2, 1);
  const simulation = new SealedConvectionSimulation(building, scenario, {
    conductivityWmK: 8.616,
    viscosityM2S: 0.01,
    referenceTemperatureK: 300,
    thermalExpansionPerK: 1 / 300,
    gravityMps2: 9.81,
  });
  simulation.advanceTo(0.125);
  const before = simulation.snapshot();
  const old = simulation.thermalDiagnostics();
  assert.equal(old.elapsedS, 0.125);
  old.gradientKPerM.x.fill(999);
  old.conductiveFluxWm2.z.fill(999);
  old.advectiveFluxWm2.x.fill(999);
  assert.deepEqual(simulation.snapshot(), before);
  const face = grid.faceIndex("z", 0, 0, 0);
  simulation.setThermalBoundaries(conditions({ floor: { kind: "flux", fluxWm2: 50 } }));
  const current = simulation.thermalDiagnostics();
  assert.equal(current.elapsedS, 0.125);
  assert.equal(current.conductiveFluxWm2.z[face], 50);
  near(current.gradientKPerM.z[face], -50 / 8.616);
  assert.equal(current.advectiveFluxWm2.z[face], 0);
  assert.deepEqual(simulation.snapshot().temperatureK, before.temperatureK);
  simulation.reset();
  assert.equal(simulation.thermalDiagnostics().elapsedS, 0);
  assert.equal(simulation.thermalDiagnostics().conductiveFluxWm2.z[face], 50);
  assert.throws(() =>
    diagnoseThermalTransport(grid, -1, conditions(), before.temperatureK, rest(grid)),
  );
  assert.throws(() =>
    diagnoseThermalTransport(grid, 1, conditions(), new Float64Array(1), rest(grid)),
  );
});
