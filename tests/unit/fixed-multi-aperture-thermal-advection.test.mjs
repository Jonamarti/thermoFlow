import test from "node:test";
import assert from "node:assert/strict";
import { scenarioBuildingKey } from "../../dist/packages/domain/src/index.js";
import {
  createFixedApertureMacGrid,
  createFixedMultiApertureMacGrid,
} from "../../dist/packages/mesh/src/index.js";
import {
  createFixedMultiApertureMacOperators,
  createFixedApertureThermalAdvection,
  createFixedMultiApertureThermalAdvection,
  DRY_AIR_CV_J_KG_K,
  DRY_AIR_DENSITY_KG_M3,
} from "../../dist/packages/physics/src/index.js";

const axes = ["x", "y", "z"];
const capacity = DRY_AIR_CV_J_KG_K * DRY_AIR_DENSITY_KG_M3;

function near(actual, expected, tolerance = 1e-9) {
  assert.ok(Math.abs(actual - expected) <= tolerance, actual + " != " + expected);
}

function fixture(lengths, h, plans, active = plans.map((p) => p[0])) {
  const [widthM, depthM, heightM] = lengths;
  const building = {
    schemaVersion: 1,
    id: "multi-thermal",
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

function checkPower(report, incoming, outgoing, sensible) {
  near(report.grossInflowThermalPowerW, capacity * incoming);
  near(report.grossOutflowThermalPowerW, capacity * outgoing);
  near(report.boundaryThermalPowerW, capacity * (incoming - outgoing));
  near(report.boundarySensiblePowerW, capacity * sensible);
}

function checkEnergy(g, before, result) {
  const d = result.diagnostics;
  const sum = (field) => field.reduce((total, value) => total + value, 0);
  near(d.initialEnergyJ, capacity * g.cellVolumeM3 * sum(before), 1e-8);
  near(d.internalEnergyJ, capacity * g.cellVolumeM3 * sum(result.temperatureK), 1e-8);
  near(d.internalEnergyJ - d.initialEnergyJ, d.boundaryThermalEnergyJ, 1e-8);
  near(
    d.thermalEnergyByOpening.reduce((total, report) => total + report.boundaryThermalEnergyJ, 0),
    d.boundaryThermalEnergyJ,
    1e-8,
  );
  assert.ok(Math.abs(d.relativeEnergyError) <= 1e-12);
}

test("opposite one-cell windows cool or warm with separate absolute and sensible ledgers", () => {
  const { g } = opposite(1);
  const mac = createFixedMultiApertureMacOperators(g);
  for (const sign of [-1, 1]) {
    const velocity = mac.zeroFaceField();
    velocity.x.fill(0.5 * sign);
    const exterior = sign === 1 ? 280 : 360;
    const initial = new Float64Array([320]);
    const op = createFixedMultiApertureThermalAdvection(g, velocity, exterior);
    const result = op.step(initial, 1);
    const d = result.diagnostics;
    assert.deepEqual([...result.temperatureK], [sign === 1 ? 300 : 340]);
    assert.deepEqual([...initial], [320]);
    const reports = d.thermalEnergyByOpening;
    assert.deepEqual(
      reports.map((a) => a.openingId),
      ["left", "right"],
    );
    const inflow = reports[sign === 1 ? 0 : 1];
    const outflow = reports[sign === 1 ? 1 : 0];
    checkPower(inflow, 0.5 * exterior, 0, 0);
    checkPower(outflow, 0, 160, 0.5 * (exterior - 320));
    checkPower(d, 0.5 * exterior, 160, 0.5 * (exterior - 320));
    const flux = op.energyFluxWm2(initial);
    near(flux.x[sign === 1 ? 0 : 1], sign * 0.5 * exterior * capacity);
    near(flux.x[sign === 1 ? 1 : 0], sign * 160 * capacity);
    assert.equal(op.maxCflStepS, 2);
    assert.deepEqual([...op.step(initial, 2).temperatureK], [exterior]);
    assert.throws(() => op.step(initial, 2.01), /unstable/);
    checkEnergy(g, initial, result);
    assert.ok(Object.isFrozen(reports));
    assert.ok(reports.every(Object.isFrozen));
  }
});

test("opposite two-cell cascade conserves energy and converges to independent transient", (t) => {
  const { g } = opposite(2);
  const velocity = createFixedMultiApertureMacOperators(g).zeroFaceField();
  velocity.x.fill(0.5);
  const op = createFixedMultiApertureThermalAdvection(g, velocity, 280);
  const initial = new Float64Array([300, 320]);
  const step = op.step(initial, 1);
  assert.deepEqual([...step.temperatureK], [290, 310]);
  checkEnergy(g, initial, step);
  const decay = Math.exp(-0.5);
  const expected = [280 + 20 * decay, 280 + 50 * decay];
  const errors = [];
  for (const n of [8, 16, 32, 64]) {
    let field = initial;
    let exchanged = 0;
    for (let i = 0; i < n; i++) {
      const result = op.step(field, 1 / n);
      field = result.temperatureK;
      exchanged += result.diagnostics.boundaryThermalEnergyJ;
    }
    const error = Math.hypot(field[0] - expected[0], field[1] - expected[1]) / Math.sqrt(2);
    errors.push(error);
    near(capacity * (field[0] + field[1] - 620), exchanged, 1e-8);
  }
  const ratios = errors.slice(1).map((error, i) => errors[i] / error);
  for (const ratio of ratios) assert.ok(ratio >= 1.8 && ratio <= 2.2);
  t.diagnostic(JSON.stringify({ errors, ratios }));
});

test("four exterior walls on an anisotropic cell preserve individual flux areas and frozen carrier", () => {
  const { building, scenario } = fixture([2, 1, 1], 3, [
    ["x-low", "x:0:0:1000", 0, 1, 0, 1],
    ["x-high", "x:2000:0:1000", 0, 1, 0, 1],
    ["y-low", "y:0:0:2000", 0, 2, 0, 1],
    ["y-high", "y:1000:0:2000", 0, 2, 0, 1],
  ]);
  const g = createFixedMultiApertureMacGrid(building, scenario);
  assert.deepEqual(g.shape, [1, 1, 1]);
  const velocity = createFixedMultiApertureMacOperators(g).zeroFaceField();
  velocity.x.set([0.5, 0.25]);
  velocity.y.set([0.125, 0.25]);
  const op = createFixedMultiApertureThermalAdvection(g, velocity, 340);
  const initial = new Float64Array([300]);
  const reports = op.boundaryThermalPowersByOpening(initial);
  assert.deepEqual(
    reports.map((a) => a.openingId),
    ["x-high", "x-low", "y-high", "y-low"],
  );
  checkPower(reports[0], 0, 75, 10);
  checkPower(reports[1], 170, 0, 0);
  checkPower(reports[2], 0, 150, 20);
  checkPower(reports[3], 85, 0, 0);
  for (const axis of axes) velocity[axis].fill(0);
  const result = op.step(initial, 1);
  assert.deepEqual([...result.temperatureK], [315]);
  assert.equal(result.diagnostics.maxCourant, 0.375);
  checkPower(result.diagnostics, 255, 225, 30);
  const flux = op.energyFluxWm2(initial);
  near(flux.x[0], 170 * capacity);
  near(flux.x[1], 75 * capacity);
  near(flux.y[0], 42.5 * capacity);
  near(flux.y[1], 75 * capacity);
  assert.ok(flux.z.every((v) => v === 0));
  checkEnergy(g, initial, result);
  result.temperatureK[0] = 100;
  assert.deepEqual([...op.step(initial, 1).temperatureK], [315]);
});

test("touching windows remain distinct and one opening can simultaneously gain and lose heat", () => {
  const { building, scenario } = fixture([1, 1, 2], 1, [
    ["upper", "x:1000:0:1000", 0, 1, 1, 1],
    ["left", "x:0:0:1000", 0, 1, 0, 2],
    ["lower", "x:1000:0:1000", 0, 1, 0, 1],
  ]);
  const g = createFixedMultiApertureMacGrid(building, scenario);
  const velocity = createFixedMultiApertureMacOperators(g).zeroFaceField();
  velocity.x.set([1, 1, -0.5, -0.5]);
  const op = createFixedMultiApertureThermalAdvection(g, velocity, 280);
  const initial = new Float64Array([300, 320]);
  const result = op.step(initial, 0.5);
  assert.deepEqual([...result.temperatureK], [290, 310]);
  const [left, lower, upper] = result.diagnostics.thermalEnergyByOpening;
  assert.deepEqual([left.openingId, lower.openingId, upper.openingId], ["left", "lower", "upper"]);
  checkPower(left, 280, 160, -20);
  checkPower(lower, 0, 300, -20);
  checkPower(upper, 140, 0, 0);
  checkPower(result.diagnostics, 420, 460, -40);
  checkEnergy(g, initial, result);
});

test("one active window in plural API exactly matches singular thermal numerics", () => {
  for (const id of ["left", "right"]) {
    const { building, scenario } = fixture(
      [1, 1, 2],
      1,
      [
        ["left", "x:0:0:1000", 0, 1, 0, 2],
        ["right", "x:1000:0:1000", 0, 1, 0, 2],
      ],
      [id],
    );
    const g = createFixedMultiApertureMacGrid(building, scenario);
    const single = createFixedApertureMacGrid(building, scenario);
    const velocity = createFixedMultiApertureMacOperators(g).zeroFaceField();
    if (id === "left") velocity.x.set([0.5, 0, -0.5, 0]);
    else velocity.x.set([0, -0.5, 0, 0.5]);
    velocity.z[g.faceIndex("z", 0, 0, 1)] = 0.5;
    const initial = new Float64Array([300, 320]);
    const op = createFixedMultiApertureThermalAdvection(g, velocity, 280);
    const old = createFixedApertureThermalAdvection(single, velocity, 280);
    assert.deepEqual(op.energyFluxWm2(initial), old.energyFluxWm2(initial));
    assert.deepEqual(op.boundaryThermalPowers(initial), old.boundaryThermalPowers(initial));
    assert.deepEqual(op.boundaryThermalPowersByOpening(initial), [
      { openingId: id, ...old.boundaryThermalPowers(initial) },
    ]);
    const result = op.step(initial, 0.5);
    const baseline = old.step(initial, 0.5);
    const { volumeFlowByOpening, thermalEnergyByOpening, ...shared } = result.diagnostics;
    assert.deepEqual(shared, baseline.diagnostics);
    assert.deepEqual(result.temperatureK, baseline.temperatureK);
    assert.deepEqual(volumeFlowByOpening, [{ openingId: id, ...shared.volumeFlow }]);
    assert.deepEqual(thermalEnergyByOpening, [
      {
        openingId: id,
        ...old.boundaryThermalPowers(initial),
        boundaryThermalEnergyJ: shared.boundaryThermalEnergyJ,
      },
    ]);
  }
});

test("rest, zero step and near-solenoidal imbalance retain original bounds and reject invalid input", () => {
  const { g } = opposite(1);
  const mac = createFixedMultiApertureMacOperators(g);
  const velocity = mac.zeroFaceField();
  const initial = new Float64Array([300]);
  const resting = createFixedMultiApertureThermalAdvection(g, velocity, 250);
  assert.equal(resting.maxAllowedStepS, Infinity);
  assert.deepEqual(resting.step(initial, 100).temperatureK, initial);
  for (const report of resting.boundaryThermalPowersByOpening(initial)) {
    checkPower(report, 0, 0, 0);
  }
  velocity.x.set([0.5 + 5e-11, 0.5]);
  const op = createFixedMultiApertureThermalAdvection(g, velocity, 300);
  const result = op.step(initial, 1);
  assert.ok(result.diagnostics.volumeFlow.netOutwardM3S < 0);
  assert.equal(result.diagnostics.boundarySensiblePowerW, 0);
  assert.ok(result.diagnostics.boundaryThermalPowerW > 0);
  near(result.temperatureK[0], 300 + 300 * 5e-11, 1e-12);
  checkEnergy(g, initial, result);
  const zero = op.step(initial, 0);
  assert.deepEqual(zero.temperatureK, initial);
  assert.ok(zero.diagnostics.thermalEnergyByOpening.every((a) => a.boundaryThermalEnergyJ === 0));
  assert.throws(() => op.step(initial, 3), /unstable/);
  assert.throws(() => op.boundaryThermalPowersByOpening(new Float64Array([NaN])));
  assert.throws(() => createFixedMultiApertureThermalAdvection(g, velocity, 0));
  velocity.x[0] = 1;
  assert.throws(
    () => createFixedMultiApertureThermalAdvection(g, velocity, 300),
    /near-solenoidal/,
  );
  velocity.x.fill(0);
  velocity.y[0] = 1;
  assert.throws(() => createFixedMultiApertureThermalAdvection(g, velocity, 300), /solid boundary/);
});
