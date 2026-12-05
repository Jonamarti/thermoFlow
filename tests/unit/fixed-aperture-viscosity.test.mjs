import test from "node:test";
import assert from "node:assert/strict";
import { scenarioBuildingKey } from "../../dist/packages/domain/src/index.js";
import { createFixedApertureMacGrid } from "../../dist/packages/mesh/src/index.js";
import {
  createFixedApertureMacOperators,
  createFixedApertureViscosity,
} from "../../dist/packages/physics/src/index.js";

const axes = ["x", "y", "z"];
const rho = 1.2;
const nu = 0.1;

function near(actual, expected, tolerance = 1e-10) {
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

function checkLedger(d) {
  for (const error of d.momentumErrorKgMps) near(error, 0);
  near(d.kineticRateIdentityErrorW, 0);
  near(d.energyIdentityErrorJ, 0);
  near(d.directKineticEnergyRateW, -d.totalDissipationW);
  near(d.kineticEnergyChangeJ, -d.dtS * d.totalDissipationW + d.eulerCorrectionEnergyJ);
  assert.ok(d.finalKineticEnergyJ <= d.initialKineticEnergyJ + 1e-12);
  assert.ok(d.maxFinalAbsComponentMps <= d.maxInitialAbsComponentMps + 1e-12);
}

test("single aperture half-cell has analytic viscous decay and wall impulse", () => {
  for (const axis of ["x", "y"]) {
    for (const sign of [-1, 1]) {
      const grid = fixture(axis, sign, [1, 1, 1]);
      const field = createFixedApertureMacOperators(grid).zeroFaceField();
      const index = sign === -1 ? 0 : 1;
      const direction = axes.indexOf(axis);
      field[axis][index] = 2 * sign;
      const op = createFixedApertureViscosity(grid, nu, rho);
      near(op.maxRowSumPerS, 10 * nu);
      near(op.maxStableStepS, 1);
      const result = op.step(field, op.maxStableStepS);
      const d = result.diagnostics;
      near(result.velocity[axis][index], 0);
      near(d.initialKineticEnergyJ, rho);
      near(d.finalKineticEnergyJ, 0);
      near(d.constraintImpulseKgMps[direction], -rho * nu * 2 * sign);
      near(d.solidWallImpulseKgMps[direction], -rho * nu * 8 * sign);
      near(d.interiorDissipationW, 0);
      near(d.constraintDissipationW, rho * nu * 4);
      near(d.solidWallDissipationW, rho * nu * 16);
      near(d.totalDissipationW, rho * nu * 20);
      near(d.eulerCorrectionEnergyJ, rho);
      checkLedger(d);
      assert.throws(() => op.step(field, op.maxStableStepS * 1.01), /unstable/);
      assert.equal(field[axis][index], 2 * sign);
    }
  }
});

function pairField(grid, a, b, c) {
  const field = createFixedApertureMacOperators(grid).zeroFaceField();
  const axis = grid.aperture.axis;
  const normal = axes.indexOf(axis);
  const low = [0, 0, 0];
  low[normal] = grid.aperture.outwardSign < 0 ? 0 : grid.shape[normal];
  const high = [...low];
  high[2]++;
  const inlet = grid.faceIndex(axis, ...low);
  const outlet = grid.faceIndex(axis, ...high);
  const vertical = grid.faceIndex("z", 0, 0, 1);
  field[axis][inlet] = a;
  field[axis][outlet] = b;
  field.z[vertical] = c;
  return { field, inlet, outlet, vertical };
}

test("two stacked cells match independent mixed viscous matrix and energy terms", () => {
  for (const axis of ["x", "y"]) {
    for (const sign of [-1, 1]) {
      const grid = fixture(axis, sign);
      const a = 2;
      const b = -1;
      const c = 3;
      const dt = 0.5;
      const direction = axes.indexOf(axis);
      const { field, inlet, outlet, vertical } = pairField(grid, a, b, c);
      const op = createFixedApertureViscosity(grid, nu, rho);
      near(op.maxRowSumPerS, 9 * nu);
      near(op.maxStableStepS, 1 / (9 * nu));
      const result = op.step(field, dt);
      const d = result.diagnostics;
      near(result.velocity[axis][inlet], a + dt * nu * (-9 * a + b));
      near(result.velocity[axis][outlet], b + dt * nu * (a - 9 * b));
      near(result.velocity.z[vertical], c * (1 - 8 * dt * nu));
      near(d.constraintImpulseKgMps[direction], -dt * rho * nu * (a + b));
      near(d.solidWallImpulseKgMps[direction], -dt * rho * nu * 3 * (a + b));
      near(d.constraintImpulseKgMps[2], -dt * rho * nu * 2 * c);
      near(d.solidWallImpulseKgMps[2], -dt * rho * nu * 6 * c);
      near(d.interiorDissipationW, (rho * nu * (a - b) ** 2) / 2);
      near(d.constraintDissipationW, rho * nu * (a * a + b * b + 2 * c * c));
      near(d.solidWallDissipationW, rho * nu * (3 * (a * a + b * b) + 6 * c * c));
      checkLedger(d);
    }
  }
});

// Independent coordinate stencil for the partial aperture fixture. Does not use dualCell.
function reference(grid, component, index, field) {
  const node = grid.faceInfo(component, index);
  const normal = axes.indexOf(component);
  const apertureAxis = axes.indexOf(grid.aperture.axis);
  const tangent = 1 - apertureAxis;
  const shape = grid.faceShapes[component];
  const volume = grid.cellVolumeM3 * (node.boundary === "aperture" ? 0.5 : 1);
  let row = 0;
  let derivative = 0;
  const value = field[component][index];
  for (const [direction, axis] of axes.entries()) {
    for (const side of [-1, 1]) {
      const adjacent = [...node.coordinates];
      adjacent[direction] += side;
      const outside = adjacent[direction] < 0 || adjacent[direction] >= shape[direction];
      let rate = 0;
      let neighbor = 0;
      if (!outside) {
        const area =
          grid.faceAreasM2[axis] * (direction === normal ? 1 : volume / grid.cellVolumeM3);
        rate = (nu * area) / (grid.spacingM[direction] * volume);
        neighbor = field[component][grid.faceIndex(component, ...adjacent)];
      } else if (direction !== normal) {
        // Count solid portions independently from the validated rectangular aperture mask.
        let solidHalves = 0;
        for (const cellIndex of [node.minusCell, node.plusCell]) {
          if (cellIndex === null) continue;
          const c = grid.cellCoordinates(cellIndex);
          const isOpen =
            direction === apertureAxis &&
            side === grid.aperture.outwardSign &&
            c[tangent] < grid.shape[tangent] / 2 &&
            c[2] >= 1;
          if (!isOpen) solidHalves++;
        }
        rate = (nu * grid.faceAreasM2[axis] * solidHalves) / (grid.spacingM[direction] * volume);
      }
      row += rate;
      derivative += rate * (neighbor - value);
    }
  }
  return { row, derivative, volume };
}

test("anisotropic partial aperture matches independent stencil and mass-weighted symmetry", (t) => {
  let checked = 0;
  let maxError = 0;
  let maxSymmetryError = 0;
  for (const axis of ["x", "y"]) {
    for (const sign of [-1, 1]) {
      const grid = fixture(axis, sign, [2, 1.2, 1.5], 0.6, true);
      assert.deepEqual(grid.shape, [4, 2, 3]);
      const mac = createFixedApertureMacOperators(grid);
      const a = mac.zeroFaceField();
      const b = mac.zeroFaceField();
      for (const component of axes) {
        for (let i = 0; i < a[component].length; i++) {
          if (grid.faceInfo(component, i).boundary !== "solid") {
            a[component][i] = Math.sin(i * 0.79 + axes.indexOf(component));
            b[component][i] = Math.cos(i * 0.37 + axes.indexOf(component));
          }
        }
      }
      const op = createFixedApertureViscosity(grid, nu, rho);
      const dt = op.maxStableStepS;
      const ra = op.step(a, dt);
      const rb = op.step(b, dt);
      let maxRow = 0;
      let left = 0;
      let right = 0;
      let quadratic = 0;
      for (const component of axes) {
        for (let i = 0; i < a[component].length; i++) {
          if (grid.faceInfo(component, i).boundary === "solid") {
            assert.equal(ra.velocity[component][i], 0);
            assert.equal(rb.velocity[component][i], 0);
            continue;
          }
          const ref = reference(grid, component, i, a);
          maxRow = Math.max(maxRow, ref.row);
          const da = (ra.velocity[component][i] - a[component][i]) / dt;
          const db = (rb.velocity[component][i] - b[component][i]) / dt;
          near(da, ref.derivative);
          maxError = Math.max(maxError, Math.abs(da - ref.derivative));
          left += rho * ref.volume * a[component][i] * db;
          right += rho * ref.volume * b[component][i] * da;
          quadratic += rho * ref.volume * a[component][i] * da;
          checked++;
        }
      }
      near(maxRow, op.maxRowSumPerS);
      near(left, right);
      maxSymmetryError = Math.max(maxSymmetryError, Math.abs(left - right));
      near(quadratic, -ra.diagnostics.totalDissipationW);
      assert.ok(quadratic < 0);
      checkLedger(ra.diagnostics);
      checkLedger(rb.diagnostics);
    }
  }
  t.diagnostic(
    JSON.stringify({ kind: "open-viscosity-stencil", checked, maxError, maxSymmetryError }),
  );
});

test("full aperture mixed sine mode gives second-order spatial viscous refinement", (t) => {
  const viscosity = 0.01;
  const errors = [];
  for (const n of [8, 16, 32]) {
    const grid = fixture("x", 1, [1, 1, 1], 1 / n);
    const field = createFixedApertureMacOperators(grid).zeroFaceField();
    const op = createFixedApertureViscosity(grid, viscosity, rho);
    const dt = op.maxStableStepS / 4;
    const lambda =
      4 *
      viscosity *
      n ** 2 *
      (Math.sin(Math.PI / (4 * n)) ** 2 + 2 * Math.sin(Math.PI / (2 * n)) ** 2);
    const exactLambda = 2.25 * viscosity * Math.PI ** 2;
    for (const axis of axes) {
      for (let i = 0; i < field[axis].length; i++) {
        const face = grid.faceInfo(axis, i);
        if (face.boundary === "solid") continue;
        const [x, y, z] = face.centerM;
        field[axis][i] =
          Math.sin((Math.PI * x) / 2) * Math.sin(Math.PI * y) * Math.sin(Math.PI * z);
      }
    }
    const result = op.step(field, dt);
    let sum = 0;
    let count = 0;
    for (const axis of axes) {
      for (let i = 0; i < field[axis].length; i++) {
        if (grid.faceInfo(axis, i).boundary === "solid") continue;
        const value = field[axis][i];
        const derivative = (result.velocity[axis][i] - value) / dt;
        near(derivative, -lambda * value);
        sum += (derivative + exactLambda * value) ** 2;
        count++;
      }
    }
    errors.push(Math.sqrt(sum / count));
    checkLedger(result.diagnostics);
  }
  const ratios = errors.slice(1).map((error, i) => errors[i] / error);
  for (const ratio of ratios) assert.ok(ratio >= 3.5 && ratio <= 4.5);
  t.diagnostic(JSON.stringify({ kind: "open-viscosity-spatial", errors, ratios }));
});

test("two-cell viscous eigenmodes converge to exact semidiscrete decay at first order in time", (t) => {
  const grid = fixture("x", 1);
  const { field, inlet, outlet, vertical } = pairField(grid, 2, -1, 3);
  const op = createFixedApertureViscosity(grid, nu, rho);
  const even = 0.5 * Math.exp(-8 * nu);
  const odd = 1.5 * Math.exp(-10 * nu);
  const expected = [even + odd, even - odd, 3 * Math.exp(-8 * nu)];
  const errors = [];
  for (const n of [8, 16, 32, 64]) {
    let current = field;
    for (let i = 0; i < n; i++) {
      const result = op.step(current, 1 / n);
      checkLedger(result.diagnostics);
      current = result.velocity;
    }
    errors.push(
      Math.hypot(
        current.x[inlet] - expected[0],
        current.x[outlet] - expected[1],
        current.z[vertical] - expected[2],
      ),
    );
  }
  const ratios = errors.slice(1).map((error, i) => errors[i] / error);
  for (const ratio of ratios) assert.ok(ratio >= 1.8 && ratio <= 2.2);
  t.diagnostic(JSON.stringify({ kind: "open-viscosity-temporal", errors, ratios }));
});

test("zero viscosity and zero time preserve data and invalid inputs are rejected", () => {
  const grid = fixture("x", 1);
  const { field, inlet } = pairField(grid, 2, -1, 3);
  const before = field.x.slice();
  const op = createFixedApertureViscosity(grid, nu, rho);
  const rest = createFixedApertureViscosity(grid, 0, rho);
  assert.equal(rest.maxStableStepS, Infinity);
  assert.equal(rest.maxRowSumPerS, 0);
  const result = rest.step(field, 100);
  assert.deepEqual(result.velocity, field);
  assert.equal(result.diagnostics.totalDissipationW, 0);
  assert.equal(result.diagnostics.energyIdentityErrorJ, 0);
  assert.notEqual(result.velocity.x, field.x);
  assert.deepEqual(op.step(field, 0).velocity, field);
  assert.ok(Object.isFrozen(op));
  assert.ok(Object.isFrozen(result.diagnostics));
  result.velocity.x[inlet] = 100;
  assert.deepEqual(field.x, before);
  assert.deepEqual(op.step(field, 0.25), op.step(field, 0.25));
  for (const value of [-1, NaN, Infinity]) {
    assert.throws(() => createFixedApertureViscosity(grid, value, rho));
  }
  for (const value of [0, -1, NaN, Infinity, Number.MIN_VALUE]) {
    assert.throws(() => createFixedApertureViscosity(grid, nu, value));
  }
  for (const dt of [-1, NaN, Infinity, 2]) assert.throws(() => op.step(field, dt));
  assert.throws(() => op.step({ ...field, z: new Float32Array(field.z.length) }, 0));
  field.x[0] = 1;
  assert.throws(() => op.step(field, 0), /solid boundary/);
  field.x[0] = 0;
  field.x[inlet] = Infinity;
  assert.throws(() => op.step(field, 0), /Nonfinite/);
});
