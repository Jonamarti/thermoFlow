import test from "node:test";
import assert from "node:assert/strict";
import { scenarioBuildingKey } from "../../dist/packages/domain/src/index.js";
import {
  createSealedMacOperators,
  createSealedViscosity,
} from "../../dist/packages/physics/src/index.js";
import {
  SealedConvectionSimulation,
  diagnoseConvectionVelocityDissipation,
} from "../../dist/packages/simulation/src/index.js";
import { runCubicCavityBenchmark } from "../../dist/packages/experiments/src/index.js";

const building = {
  schemaVersion: 1,
  id: "velocity-dissipation",
  heightM: 1,
  rooms: [{ id: "room", xM: 0, yM: 0, widthM: 2, depthM: 2 }],
  openings: [],
};
const scenario = {
  schemaVersion: 1,
  buildingId: building.id,
  buildingKey: scenarioBuildingKey(building),
  roomTemperatures: [{ roomId: "room", temperatureK: 300 }],
  exteriorTemperatureK: 300,
  openingStates: [],
  mesh: { cellSizeM: 1 },
  time: { durationS: 1, maxStepS: 0.125 },
};
const options = {
  conductivityWmK: 0,
  viscosityM2S: 0.1,
  referenceTemperatureK: 300,
  thermalExpansionPerK: 1 / 300,
  gravityMps2: 0,
};
const near = (a, b) => assert.ok(Math.abs(a - b) <= 1e-12, a + " != " + b);

test("isolated diagnostic distinguishes analytic momentum mixing and viscous power", () => {
  const rest = new SealedConvectionSimulation(building, scenario, options);
  const restSnapshot = rest.snapshot();
  const zero = diagnoseConvectionVelocityDissipation(rest.grid, restSnapshot);
  assert.deepEqual(zero.viscousKineticEnergyRateW, [0, 0, 0]);
  assert.deepEqual(zero.numericalToViscousDissipation, [null, null, null]);
  assert.equal(zero.totalNumericalToViscousDissipation, null);

  const grid = rest.grid;
  const velocity = createSealedMacOperators(grid).zeroFaceField();
  velocity.x[grid.faceIndex("x", 1, 0, 0)] = 1;
  velocity.x[grid.faceIndex("x", 1, 1, 0)] = -1;
  velocity.y[grid.faceIndex("y", 1, 1, 0)] = 1;
  velocity.y[grid.faceIndex("y", 0, 1, 0)] = -1;
  const sim = new SealedConvectionSimulation(building, scenario, options, undefined, velocity);
  const snapshot = sim.snapshot();
  const d = diagnoseConvectionVelocityDissipation(sim.grid, snapshot);
  assert.equal(d.interpretation, "isolated-frozen-snapshot");
  assert.equal(d.elapsedS, 0);
  assert.equal(d.viscosityProbeDtS, 0.125);
  near(d.momentum.totalConstraintAdjacentDissipationW, 2.4);
  near(d.viscousKineticEnergyRateW[0], -2.4);
  near(d.viscousKineticEnergyRateW[1], -2.4);
  near(d.totalViscousKineticEnergyRateW, -4.8);
  near(d.totalNumericalToViscousDissipation, 0.5);
  assert.equal(d.numericalToViscousDissipation[2], null);
  const actual = createSealedViscosity(grid, options.viscosityM2S, 1.2).step(
    snapshot.velocity,
    d.viscosityProbeDtS,
  );
  near(d.viscousProbeEnergyChangeJ, actual.diagnostics.kineticEnergyChangeJ);
  near(d.viscousProbeEnergyChangeJ, -0.5625);
  assert.deepEqual(sim.snapshot(), snapshot);
  assert.deepEqual(diagnoseConvectionVelocityDissipation(sim.grid, snapshot), d);
});

test("opt-in final cavity diagnostics leave all original benchmark results unchanged", (t) => {
  for (const thermalAdvectionScheme of ["donor-cell", "fct-ssprk2"]) {
    const config = {
      rayleigh: 1000,
      cellsPerAxis: 4,
      stepsPerDiffusionTime: 256,
      durationDiffusionTimes: 1 / 8,
      thermalAdvectionScheme,
    };
    const baseline = runCubicCavityBenchmark(config);
    assert.equal(baseline.finalVelocityDiagnostics, undefined);
    const { finalVelocityDiagnostics: d, ...original } = runCubicCavityBenchmark(config, true);
    assert.deepEqual(original, baseline);
    assert.equal(d.elapsedS, baseline.final.elapsedS);
    assert.equal(d.comparisonStatus, baseline.comparisonStatus);
    assert.ok(d.dissipation.totalViscousKineticEnergyRateW < 0);
    assert.ok(d.dissipation.totalNumericalToViscousDissipation > 0);
    for (const [axis, metric] of [
      ["x", "uMax"],
      ["y", "vMax"],
      ["z", "wMax"],
    ]) {
      assert.equal(
        d.peaks[axis].native.valueMps / baseline.physical.velocityScaleMps,
        baseline.final[metric],
      );
      assert.ok(d.bestLineVelocityStar[axis] >= baseline.final[metric]);
    }
    t.diagnostic(JSON.stringify({ kind: "cavity-velocity-pilot", thermalAdvectionScheme, ...d }));
  }
});
