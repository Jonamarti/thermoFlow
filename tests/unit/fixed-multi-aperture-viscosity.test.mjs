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
  createFixedApertureViscosity,
  createFixedMultiApertureViscosity,
  projectFixedMultiApertureVelocity,
} from "../../dist/packages/physics/src/index.js";

const axes = ["x", "y", "z"];
const nu = 0.1;
const rho = 1.2;

function near(actual, expected, tolerance = 1e-9) {
  assert.ok(Math.abs(actual - expected) <= tolerance, actual + " != " + expected);
}

function fixture(lengths, h, plans, active = plans.map((p) => p[0])) {
  const [widthM, depthM, heightM] = lengths;
  const building = {
    schemaVersion: 1,
    id: "multi-viscosity",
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

function checkLedger(d) {
  for (const error of d.momentumErrorKgMps) near(error, 0);
  near(d.kineticRateIdentityErrorW, 0);
  near(d.energyIdentityErrorJ, 0);
  near(d.directKineticEnergyRateW, -d.totalDissipationW);
  near(d.kineticEnergyChangeJ, -d.dtS * d.totalDissipationW + d.eulerCorrectionEnergyJ);
  assert.ok(d.finalKineticEnergyJ <= d.initialKineticEnergyJ + 1e-12);
  assert.ok(d.maxFinalAbsComponentMps <= d.maxInitialAbsComponentMps + 1e-12);
}

function opposite(active = ["left", "right"]) {
  const { building, scenario } = fixture(
    [1, 1, 1],
    1,
    [
      ["right", "x:1000:0:1000", 0, 1, 0, 1],
      ["left", "x:0:0:1000", 0, 1, 0, 1],
    ],
    active,
  );
  return { building, scenario, grid: createFixedMultiApertureMacGrid(building, scenario) };
}

test("opposite aperture half nodes satisfy an independent viscous matrix and ledger", () => {
  const { grid } = opposite();
  const field = createFixedMultiApertureMacOperators(grid).zeroFaceField();
  const a = 2;
  const b = -1;
  field.x.set([a, b]);
  const op = createFixedMultiApertureViscosity(grid, nu, rho);
  const dt = 0.25;
  near(op.maxRowSumPerS, 10 * nu);
  near(op.maxStableStepS, 1 / (10 * nu));
  const result = op.step(field, dt);
  const d = result.diagnostics;
  near(result.velocity.x[0], a + dt * nu * (-10 * a + 2 * b));
  near(result.velocity.x[1], b + dt * nu * (2 * a - 10 * b));
  near(d.initialKineticEnergyJ, (rho * (a * a + b * b)) / 4);
  near(d.initialMomentumKgMps[0], (rho * (a + b)) / 2);
  assert.deepEqual(d.constraintImpulseKgMps, [0, 0, 0]);
  near(d.solidWallImpulseKgMps[0], -4 * dt * rho * nu * (a + b));
  near(d.interiorDissipationW, rho * nu * (a - b) ** 2);
  near(d.solidWallDissipationW, 4 * rho * nu * (a * a + b * b));
  near(d.constraintDissipationW, 0);
  checkLedger(d);
  assert.deepEqual([...field.x], [a, b]);
  assert.throws(() => op.step(field, 1.01 * op.maxStableStepS), /unstable/);
});

test("opposite opening eigenmodes converge to exact semidiscrete decay in time", (t) => {
  const { grid } = opposite();
  const field = createFixedMultiApertureMacOperators(grid).zeroFaceField();
  field.x.set([2, -1]);
  const op = createFixedMultiApertureViscosity(grid, nu, rho);
  const even = 0.5 * Math.exp(-8 * nu);
  const odd = 1.5 * Math.exp(-12 * nu);
  const errors = [];
  for (const n of [8, 16, 32, 64]) {
    let current = field;
    for (let i = 0; i < n; i++) {
      const result = op.step(current, 1 / n);
      checkLedger(result.diagnostics);
      current = result.velocity;
    }
    errors.push(Math.hypot(current.x[0] - even - odd, current.x[1] - even + odd));
  }
  const ratios = errors.slice(1).map((error, i) => errors[i] / error);
  for (const ratio of ratios) assert.ok(ratio >= 1.8 && ratio <= 2.2);
  t.diagnostic(JSON.stringify({ kind: "multi-viscosity-temporal", errors, ratios }));
});

test("adjacent corner apertures remove only their own transverse wall conductance", () => {
  for (const xSide of [0, 1]) {
    for (const ySide of [0, 1]) {
      const { building, scenario } = fixture([1, 1, 1], 1, [
        ["x", "x:" + xSide * 1000 + ":0:1000", 0, 1, 0, 1],
        ["y", "y:" + ySide * 1000 + ":0:1000", 0, 1, 0, 1],
      ]);
      const grid = createFixedMultiApertureMacGrid(building, scenario);
      const field = createFixedMultiApertureMacOperators(grid).zeroFaceField();
      field.x[xSide] = 2;
      field.y[ySide] = -3;
      const op = createFixedMultiApertureViscosity(grid, nu, rho);
      near(op.maxRowSumPerS, 8 * nu);
      const dt = 0.5;
      const result = op.step(field, dt);
      const d = result.diagnostics;
      near(result.velocity.x[xSide], 2 * (1 - 8 * nu * dt));
      near(result.velocity.y[ySide], -3 * (1 - 8 * nu * dt));
      near(d.constraintImpulseKgMps[0], -2 * dt * rho * nu);
      near(d.constraintImpulseKgMps[1], 3 * dt * rho * nu);
      near(d.solidWallImpulseKgMps[0], -6 * dt * rho * nu);
      near(d.solidWallImpulseKgMps[1], 9 * dt * rho * nu);
      near(d.constraintDissipationW, 13 * rho * nu);
      near(d.solidWallDissipationW, 39 * rho * nu);
      near(d.interiorDissipationW, 0);
      checkLedger(d);
      assert.equal(result.velocity.x[1 - xSide], 0);
      assert.equal(result.velocity.y[1 - ySide], 0);
    }
  }
});

// Independent coordinate stencil for the known four-wall aperture mask, not dualCell().
function reference(grid, component, index, field) {
  const node = grid.faceInfo(component, index);
  const normal = axes.indexOf(component);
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
        let solidHalves = 0;
        for (const cellIndex of [node.minusCell, node.plusCell]) {
          if (cellIndex === null) continue;
          const c = grid.cellCoordinates(cellIndex);
          const isOpen =
            c[2] >= 1 && ((direction === 0 && c[1] === 0) || (direction === 1 && c[0] < 2));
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

test("anisotropic four-wall windows match the independent mass-weighted viscous stencil", () => {
  const { building, scenario } = fixture([2, 1.2, 1.5], 0.6, [
    ["a", "x:0:0:1200", 0, 0.6, 0.5, 1],
    ["b", "x:2000:0:1200", 0, 0.6, 0.5, 1],
    ["c", "y:0:0:2000", 0, 1, 0.5, 1],
    ["d", "y:1200:0:2000", 0, 1, 0.5, 1],
  ]);
  const grid = createFixedMultiApertureMacGrid(building, scenario);
  assert.deepEqual(grid.shape, [4, 2, 3]);
  const mac = createFixedMultiApertureMacOperators(grid);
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
  const op = createFixedMultiApertureViscosity(grid, nu, rho);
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
      near(db, reference(grid, component, i, b).derivative);
      left += rho * ref.volume * a[component][i] * db;
      right += rho * ref.volume * b[component][i] * da;
      quadratic += rho * ref.volume * a[component][i] * da;
    }
  }
  near(maxRow, op.maxRowSumPerS);
  near(left, right);
  near(quadratic, -ra.diagnostics.totalDissipationW);
  assert.ok(quadratic < 0);
  checkLedger(ra.diagnostics);
  checkLedger(rb.diagnostics);
});

test("touching windows give the same viscous step as their single joined aperture", () => {
  const { building, scenario } = fixture([1, 1, 2], 1, [
    ["low", "x:1000:0:1000", 0, 1, 0, 1],
    ["high", "x:1000:0:1000", 0, 1, 1, 1],
  ]);
  const single = fixture([1, 1, 2], 1, [["joined", "x:1000:0:1000", 0, 1, 0, 2]]);
  const grid = createFixedMultiApertureMacGrid(building, scenario);
  const old = createFixedApertureMacGrid(single.building, single.scenario);
  const field = createFixedMultiApertureMacOperators(grid).zeroFaceField();
  field.x[grid.faceIndex("x", 1, 0, 0)] = 2;
  field.x[grid.faceIndex("x", 1, 0, 1)] = -1;
  field.z[grid.faceIndex("z", 0, 0, 1)] = 3;
  const op = createFixedMultiApertureViscosity(grid, nu, rho);
  const baseline = createFixedApertureViscosity(old, nu, rho);
  assert.equal(op.maxStableStepS, baseline.maxStableStepS);
  assert.deepEqual(op.step(field, 0.25), baseline.step(field, 0.25));
});

test("plural one-window path has exact singular parity and strict input validation", () => {
  for (const id of ["left", "right"]) {
    const { building, scenario, grid } = opposite([id]);
    const old = createFixedApertureMacGrid(building, scenario);
    const field = createFixedApertureMacOperators(old).zeroFaceField();
    field.x[id === "left" ? 0 : 1] = -2;
    const op = createFixedMultiApertureViscosity(grid, nu, rho);
    const baseline = createFixedApertureViscosity(old, nu, rho);
    assert.equal(op.maxStableStepS, baseline.maxStableStepS);
    assert.deepEqual(op.step(field, 0.25), baseline.step(field, 0.25));
    assert.deepEqual(op.step(field, 0).velocity, field);
    const disabled = createFixedMultiApertureViscosity(grid, 0, rho);
    assert.equal(disabled.maxStableStepS, Infinity);
    const result = disabled.step(field, 100);
    assert.deepEqual(result.velocity, field);
    assert.notEqual(result.velocity.x, field.x);
    assert.equal(result.diagnostics.totalDissipationW, 0);
    assert.throws(() => createFixedApertureViscosity(grid, nu, rho), /validated/);
    assert.throws(() => createFixedMultiApertureViscosity(old, nu, rho), /validated/);
    for (const value of [-1, NaN, Infinity]) {
      assert.throws(() => createFixedMultiApertureViscosity(grid, value, rho));
    }
    for (const value of [0, -1, NaN, Infinity, Number.MIN_VALUE]) {
      assert.throws(() => createFixedMultiApertureViscosity(grid, nu, value));
    }
    for (const dt of [-1, NaN, Infinity]) assert.throws(() => op.step(field, dt));
    assert.throws(() => op.step({ ...field, z: new Float32Array(field.z.length) }, 0));
    field.y[0] = 1;
    assert.throws(() => op.step(field, 0), /solid boundary/);
    field.y[0] = 0;
    field.x[id === "left" ? 0 : 1] = Infinity;
    assert.throws(() => op.step(field, 0), /Nonfinite/);
  }
});

test("open normal half volumes retain the curved no-slip wall error before projection", (t) => {
  // Prescribe u_x(z)=z(H-z) over x and y, with both x walls fully open.
  // Read only the central y column (no y-wall contribution). No advection,
  // buoyancy or pressure. This tests the viscous stencil, not a flow solution.
  const height = 1;
  const rows = [];
  for (const h of [0.25, 0.125, 0.0625]) {
    const { building, scenario } = fixture([1, 1, height], h, [
      ["left", "x:0:0:1000", 0, 1, 0, height],
      ["right", "x:1000:0:1000", 0, 1, 0, height],
    ]);
    const grid = createFixedMultiApertureMacGrid(building, scenario);
    const field = createFixedMultiApertureMacOperators(grid).zeroFaceField();
    const [nx, ny, nz] = grid.shape;
    for (let k = 0; k < nz; k++) {
      const z = (k + 0.5) * h;
      for (let j = 0; j < ny; j++) {
        for (let i = 0; i <= nx; i++) field.x[grid.faceIndex("x", i, j, k)] = z * (height - z);
      }
    }
    const op = createFixedMultiApertureViscosity(grid, nu, rho);
    const dt = op.maxStableStepS / 4;
    const result = op.step(field, dt);
    checkLedger(result.diagnostics);
    const y = Math.floor(ny / 2);
    const measured = [];
    for (const i of [0, Math.floor(nx / 2), nx]) {
      for (let k = 0; k < nz; k++) {
        const index = grid.faceIndex("x", i, y, k);
        const estimate = (result.velocity.x[index] - field.x[index]) / dt;
        // Interior exact for this quadratic. At z=0/H, the current stationary
        // half-distance wall flux yields (u1-3*u0)/h^2 = -1.5, not -2.
        // Match the diagnostic fingerprint, not a target for a future closure.
        const wallRow = k === 0 || k === nz - 1;
        near(estimate, (wallRow ? -1.5 : -2) * nu);
        if (wallRow) measured.push(estimate);
      }
    }
    rows.push({ h, wallDerivativeMps2: measured[0], exactDerivativeMps2: -2 * nu });
  }
  t.diagnostic(JSON.stringify({ kind: "open-viscosity-wall-curvature", rows }));
});

test("partial opening junction: isolate the viscous change to equal prescribed throughflow", (t) => {
  const openingHeight = 0.5;
  const dt = 0.001;
  const rows = [];
  for (const h of [0.25, 0.125]) {
    const changes = [];
    for (const sill of [0, 0.5, 1]) {
      const { building, scenario } = fixture([1, 1, 1.5], h, [
        ["left", "x:0:0:1000", 0, 1, sill, openingHeight],
        ["right", "x:1000:0:1000", 0, 1, sill, openingHeight],
      ]);
      const grid = createFixedMultiApertureMacGrid(building, scenario);
      const field = createFixedMultiApertureMacOperators(grid).zeroFaceField();
      const [nx, ny, nz] = grid.shape;
      let supplied = 0;
      for (let k = 0; k < nz; k++) {
        const heightInOpening = (k + 0.5) * h - sill;
        if (heightInOpening <= 0 || heightInOpening >= openingHeight) continue;
        for (let j = 0; j < ny; j++) {
          const y = (j + 0.5) * h;
          const speed = 16 * y * (1 - y) * heightInOpening * (openingHeight - heightInOpening);
          supplied += speed * h * h;
          for (let i = 0; i <= nx; i++) field.x[grid.faceIndex("x", i, j, k)] = speed;
        }
      }
      const projected = (input) =>
        projectFixedMultiApertureVelocity(grid, input, dt, rho, {
          absoluteToleranceCapPerS: 5e-11,
        });
      const base = projected(field);
      const op = createFixedMultiApertureViscosity(grid, nu, rho);
      const viscous = op.step(field, dt);
      const coupled = projected(viscous.velocity);
      checkLedger(viscous.diagnostics);
      near(base.diagnostics.finalVolumeFlow.inflowM3S, supplied);
      near(base.diagnostics.finalVolumeFlow.outflowM3S, supplied);
      near(base.diagnostics.finalVolumeFlow.netOutwardM3S, 0);
      near(coupled.diagnostics.finalVolumeFlow.netOutwardM3S, 0);
      assert.ok(coupled.diagnostics.finalMaxDivergencePerS <= coupled.diagnostics.tolerancePerS);
      assert.ok(coupled.diagnostics.finalKineticEnergyJ < base.diagnostics.finalKineticEnergyJ);
      changes.push(coupled.diagnostics.finalVolumeFlow.inflowM3S - supplied);
    }
    // Floor/ceiling under reflection; there is no buoyancy, wind or temperature gradient.
    near(changes[0], changes[2]);
    rows.push({ h, dt, edgeDeltaM3S: changes[0], centerDeltaM3S: changes[1] });
  }
  t.diagnostic(JSON.stringify({ kind: "partial-aperture-viscous-junction", rows }));
});
