import test from "node:test";
import assert from "node:assert/strict";
import { scenarioBuildingKey } from "../../dist/packages/domain/src/index.js";
import {
  createFixedApertureMacGrid,
  createFixedMultiApertureMacGrid,
} from "../../dist/packages/mesh/src/index.js";
import {
  createFixedApertureMacOperators,
  createFixedMultiApertureMacOperators,
  createFixedApertureBuoyancy,
  createFixedMultiApertureBuoyancy,
  projectFixedMultiApertureVelocity,
} from "../../dist/packages/physics/src/index.js";

const axes = ["x", "y", "z"];
const dt = 0.4;
const rho = 1.2;

function near(actual, expected, tolerance = 1e-9) {
  assert.ok(Math.abs(actual - expected) <= tolerance, actual + " != " + expected);
}

function fixture(lengths, h, plans, active = plans.map((p) => p[0])) {
  const [widthM, depthM, heightM] = lengths;
  const building = {
    schemaVersion: 1,
    id: "multi-buoyancy",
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

const options = {
  referenceTemperatureK: 300,
  densityKgM3: rho,
  thermalExpansionPerK: 0.01,
  gravityMps2: 10,
};

const plans = [
  ["left", "x:0:0:1000", 0, 1, 0, 2],
  ["right", "x:1000:0:1000", 0, 1, 0, 2],
];

test("two opposite full apertures give analytic buoyancy and global pressure exchange", () => {
  const { building, scenario } = fixture([1, 1, 2], 1, plans);
  const grid = createFixedMultiApertureMacGrid(building, scenario);
  const mac = createFixedMultiApertureMacOperators(grid);
  const op = createFixedMultiApertureBuoyancy(grid, options);
  for (const contrast of [-5, 0, 5]) {
    const field = new Float64Array([300 + contrast, 300 + contrast]);
    const w = dt * 0.1 * contrast;
    const step = op.step(mac.zeroFaceField(), field, dt);
    near(step.velocity.z[1], w);
    near(step.diagnostics.forceWorkJ, (rho * w ** 2) / 2);
    const result = projectFixedMultiApertureVelocity(grid, step.velocity, dt, rho);
    // A=[[5,-1],[-1,5]], b=[-w,w].
    near(result.correctionPotentialM2S[0], -w / 6);
    near(result.correctionPotentialM2S[1], w / 6);
    near(result.velocity.z[1], (2 * w) / 3);
    for (const flow of result.diagnostics.finalVolumeFlowByOpening) {
      near(flow.inflowM3S, Math.abs(w) / 3);
      near(flow.outflowM3S, Math.abs(w) / 3);
      near(flow.netOutwardM3S, 0);
    }
    near(result.diagnostics.finalVolumeFlow.netOutwardM3S, 0);
  }
});

test("plural buoyancy retains exact singular parity and strict validation", () => {
  const { building, scenario } = fixture([1, 1, 2], 1, plans, ["left"]);
  const grid = createFixedMultiApertureMacGrid(building, scenario);
  const old = createFixedApertureMacGrid(building, scenario);
  const field = createFixedApertureMacOperators(old).zeroFaceField();
  field.x[0] = 2;
  field.z[1] = -1;
  const temp = new Float64Array([305, 303]);
  const op = createFixedMultiApertureBuoyancy(grid, options);
  const baseline = createFixedApertureBuoyancy(old, options);
  assert.deepEqual(op.acceleration(temp), baseline.acceleration(temp));
  assert.deepEqual(op.step(field, temp, dt), baseline.step(field, temp, dt));
  assert.throws(() => op.acceleration(new Float64Array([311, 300])));
  assert.throws(() => op.step(field, temp, -1));
  assert.throws(() => createFixedMultiApertureBuoyancy(old, options), /validated/);
  assert.throws(() => createFixedApertureBuoyancy(grid, options), /validated/);
});

test("four-wall partial windows retain centered vertical interpolation and solid normals", () => {
  const { building, scenario } = fixture([2, 1.2, 1.5], 0.6, [
    ["a", "x:0:0:1200", 0, 0.6, 0.5, 1],
    ["b", "x:2000:0:1200", 0, 0.6, 0.5, 1],
    ["c", "y:0:0:2000", 0, 1, 0.5, 1],
    ["d", "y:1200:0:2000", 0, 1, 0.5, 1],
  ]);
  const grid = createFixedMultiApertureMacGrid(building, scenario);
  const field = Float64Array.from({ length: grid.cellCount }, (_, i) => {
    const [x, y, z] = grid.cellCenterM(i);
    return 298 + x - y + 2 * z;
  });
  const source = createFixedMultiApertureBuoyancy(grid, options).acceleration(field);
  for (const axis of axes) {
    for (let i = 0; i < source.accelerationMps2[axis].length; i++) {
      const face = grid.faceInfo(axis, i);
      const [x, y, z] = face.centerM;
      const expected =
        axis === "z" && face.boundary === "interior" ? 0.1 * (-2 + x - y + 2 * z) : 0;
      near(source.accelerationMps2[axis][i], expected);
    }
  }
});
