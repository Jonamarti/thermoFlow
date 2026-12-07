import test from "node:test";
import assert from "node:assert/strict";
import { scenarioBuildingKey } from "../../dist/packages/domain/src/index.js";
import {
  createFixedApertureMacGrid,
  createFixedMultiApertureMacGrid,
} from "../../dist/packages/mesh/src/index.js";
import {
  createFixedApertureDualCarrier,
  createFixedMultiApertureDualCarrier,
  createFixedMultiApertureMacOperators,
} from "../../dist/packages/physics/src/index.js";

const axes = ["x", "y", "z"];

function near(actual, expected, tolerance = 1e-12) {
  assert.ok(Math.abs(actual - expected) <= tolerance, actual + " != " + expected);
}

function fixture(lengths, h, plans, active = plans.map((p) => p[0])) {
  const [widthM, depthM, heightM] = lengths;
  const building = {
    schemaVersion: 1,
    id: "multi-dual",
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

function apertureParts(g, cell) {
  return cell.interfaces
    .filter((face) => face.kind === "aperture")
    .map((face) => ({
      id: g.apertureForFace(face.axis, face.primalFaceIndex).openingId,
      axis: face.axis,
      side: face.side,
      area: face.areaM2,
      flow: face.outwardVolumeFlowM3S,
    }));
}

test("opposite one-cell openings share an internal midplane rather than a constrained node", () => {
  const { g } = opposite(1);
  const velocity = createFixedMultiApertureMacOperators(g).zeroFaceField();
  for (const sign of [-1, 1]) {
    velocity.x.fill(0.5 * sign);
    const op = createFixedMultiApertureDualCarrier(g, velocity);
    const low = op.dualCell("x", 0);
    const high = op.dualCell("x", 1);
    for (const cell of [low, high]) {
      assert.equal(cell.volumeM3, 0.5);
      assert.equal(cell.divergencePerS, 0);
      assert.equal(cell.expectedDivergencePerS, 0);
      assert.equal(cell.outgoingRatePerS, 1);
      const internal = cell.interfaces.filter((f) => f.kind === "internal");
      assert.equal(internal.length, 1);
      assert.equal(internal[0].neighborIndex, 1 - cell.index);
      assert.equal(internal[0].areaM2, 1);
      assert.equal(internal[0].outwardVolumeFlowM3S, (1 - 2 * cell.index) * 0.5 * sign);
      assert.ok(!cell.interfaces.some((f) => f.kind === "constraint"));
    }
    assert.deepEqual(apertureParts(g, low), [
      { id: "left", axis: "x", side: -1, area: 1, flow: -0.5 * sign },
    ]);
    assert.deepEqual(apertureParts(g, high), [
      { id: "right", axis: "x", side: 1, area: 1, flow: 0.5 * sign },
    ]);
  }
});

test("four open walls at anisotropic one-cell corners retain all transverse half-face flows", () => {
  const { building, scenario } = fixture([2, 1, 1], 3, [
    ["x-low", "x:0:0:1000", 0, 1, 0, 1],
    ["x-high", "x:2000:0:1000", 0, 1, 0, 1],
    ["y-low", "y:0:0:2000", 0, 2, 0, 1],
    ["y-high", "y:1000:0:2000", 0, 2, 0, 1],
  ]);
  const g = createFixedMultiApertureMacGrid(building, scenario);
  assert.deepEqual(g.shape, [1, 1, 1]);
  const velocity = createFixedMultiApertureMacOperators(g).zeroFaceField();
  for (const sign of [-1, 1]) {
    velocity.x.set([sign, 0.5 * sign]);
    velocity.y.set([0.25 * sign, 0.5 * sign]);
    const op = createFixedMultiApertureDualCarrier(g, velocity);
    const expected = [
      [
        "x",
        0,
        1.25,
        [
          ["x-low", 1, -1],
          ["y-low", 1, -0.25],
          ["y-high", 1, 0.5],
        ],
      ],
      [
        "x",
        1,
        1,
        [
          ["x-high", 1, 0.5],
          ["y-low", 1, -0.25],
          ["y-high", 1, 0.5],
        ],
      ],
      [
        "y",
        0,
        1,
        [
          ["x-low", 0.5, -0.5],
          ["x-high", 0.5, 0.25],
          ["y-low", 2, -0.5],
        ],
      ],
      [
        "y",
        1,
        1.25,
        [
          ["x-low", 0.5, -0.5],
          ["x-high", 0.5, 0.25],
          ["y-high", 2, 1],
        ],
      ],
    ];
    for (const [component, index, outgoing, parts] of expected) {
      const cell = op.dualCell(component, index);
      assert.equal(cell.volumeM3, 1);
      assert.equal(cell.divergencePerS, 0);
      assert.equal(cell.expectedDivergencePerS, 0);
      assert.equal(cell.outgoingRatePerS, outgoing);
      assert.deepEqual(
        apertureParts(g, cell).map((part) => [part.id, part.area, part.flow]),
        parts.map(([id, area, flow]) => [id, area, flow * sign]),
      );
      const internal = cell.interfaces.find((f) => f.kind === "internal");
      assert.equal(internal.neighborIndex, 1 - index);
      near(internal.outwardVolumeFlowM3S, (1 - 2 * index) * 0.75 * sign);
    }
    assert.throws(() => op.dualCell("z", 0), /not an active dual cell/);
  }
});

test("touching windows and bidirectional exchange retain distinct transverse physical subfaces", () => {
  const { building, scenario } = fixture([1, 1, 2], 1, [
    ["upper", "x:1000:0:1000", 0, 1, 1, 1],
    ["left", "x:0:0:1000", 0, 1, 0, 2],
    ["lower", "x:1000:0:1000", 0, 1, 0, 1],
  ]);
  const g = createFixedMultiApertureMacGrid(building, scenario);
  const velocity = createFixedMultiApertureMacOperators(g).zeroFaceField();
  for (const sign of [-1, 1]) {
    velocity.x.set([sign, sign, -0.5 * sign, -0.5 * sign]);
    const op = createFixedMultiApertureDualCarrier(g, velocity);
    const cell = op.dualCell("z", g.faceIndex("z", 0, 0, 1));
    assert.equal(cell.volumeM3, 1);
    assert.equal(cell.divergencePerS, 0);
    assert.equal(cell.outgoingRatePerS, 0.75);
    assert.deepEqual(
      apertureParts(g, cell).map((part) => [part.id, part.area, part.flow]),
      [
        ["left", 0.5, -0.5 * sign],
        ["left", 0.5, 0.25 * sign],
        ["lower", 0.5, 0.5 * sign],
        ["upper", 0.5, -0.25 * sign],
      ],
    );
  }
});

function independentDivergence(g, velocity, index) {
  const c = g.cellCoordinates(index);
  let result = 0;
  for (const [direction, axis] of axes.entries()) {
    const upper = [...c];
    upper[direction]++;
    result +=
      (velocity[axis][g.faceIndex(axis, ...upper)] - velocity[axis][g.faceIndex(axis, ...c)]) /
      g.spacingM[direction];
  }
  return result;
}

test("anisotropic four-wall dual geometry satisfies independent divergence and boundary partition", (t) => {
  const { building, scenario } = fixture([2, 1.2, 1.5], 0.6, [
    ["a", "x:0:0:1200", 0, 0.6, 0.5, 1],
    ["b", "x:2000:0:1200", 0, 0.6, 0.5, 1],
    ["c", "y:0:0:2000", 0, 1, 0.5, 1],
    ["d", "y:1200:0:2000", 0, 1, 0.5, 1],
  ]);
  const g = createFixedMultiApertureMacGrid(building, scenario);
  assert.deepEqual(g.shape, [4, 2, 3]);
  const mac = createFixedMultiApertureMacOperators(g);
  let checked = 0;
  let maxError = 0;
  let corners = 0;
  let mixedSides = 0;
  let constraints = 0;
  for (let k = 1; k <= 4; k++) {
    const velocity = mac.zeroFaceField();
    for (const [a, axis] of axes.entries()) {
      for (let i = 0; i < g.faceCounts[axis]; i++) {
        if (g.faceInfo(axis, i).boundary !== "solid") {
          velocity[axis][i] = Math.sin(i * 1.37 + k * 0.61 + a);
        }
      }
    }
    const op = createFixedMultiApertureDualCarrier(g, velocity);
    const divergence = Array.from({ length: g.cellCount }, (_, i) =>
      independentDivergence(g, velocity, i),
    );
    near(op.maxPrimalDivergencePerS, Math.max(...divergence.map(Math.abs)));
    for (const [normal, component] of axes.entries()) {
      const coverage = new Map();
      for (let i = 0; i < g.faceCounts[component]; i++) {
        const node = g.faceInfo(component, i);
        if (node.boundary === "solid") continue;
        const cell = op.dualCell(component, i);
        const adjacent = [node.minusCell, node.plusCell].filter((j) => j !== null);
        const expected = adjacent.reduce((sum, j) => sum + divergence[j] / adjacent.length, 0);
        near(cell.volumeM3, (g.cellVolumeM3 * adjacent.length) / 2);
        near(cell.divergencePerS, expected);
        near(cell.expectedDivergencePerS, expected);
        maxError = Math.max(maxError, Math.abs(cell.divergencePerS - expected));
        checked++;
        if (new Set(apertureParts(g, cell).map((part) => part.axis)).size > 1) corners++;
        let outgoing = 0;
        for (const face of cell.interfaces) {
          outgoing += Math.max(face.outwardVolumeFlowM3S, 0);
          if (face.kind === "internal") {
            const reverse = op
              .dualCell(component, face.neighborIndex)
              .interfaces.find(
                (f) => f.axis === face.axis && f.side === -face.side && f.neighborIndex === i,
              );
            assert.equal(reverse.kind, "internal");
            near(reverse.areaM2, face.areaM2);
            near(reverse.outwardVolumeFlowM3S, -face.outwardVolumeFlowM3S);
          } else if (face.kind === "constraint") {
            constraints++;
            assert.equal(g.faceInfo(component, face.neighborIndex).boundary, "solid");
            assert.equal(face.primalFaceIndex, null);
          } else {
            const primal = g.faceInfo(face.axis, face.primalFaceIndex);
            assert.equal(face.kind, primal.boundary);
            const area = primal.areaM2 / (face.axis === component ? 1 : 2);
            near(face.areaM2, area);
            near(
              face.outwardVolumeFlowM3S,
              face.side * area * velocity[face.axis][face.primalFaceIndex],
            );
            assert.equal(face.neighborIndex, null);
            if (face.kind === "aperture") {
              const key = face.axis + ":" + face.primalFaceIndex;
              coverage.set(key, (coverage.get(key) ?? 0) + face.areaM2);
            }
          }
        }
        near(cell.outgoingRatePerS, outgoing / cell.volumeM3);
        for (const axis of axes) {
          for (const side of [-1, 1]) {
            const faces = cell.interfaces.filter((f) => f.axis === axis && f.side === side);
            const area = faces.reduce((sum, f) => sum + f.areaM2, 0);
            near(area, (g.faceAreasM2[axis] * (axis === component ? 2 : adjacent.length)) / 2);
            if (faces.some((f) => f.kind === "solid") && faces.some((f) => f.kind === "aperture")) {
              mixedSides++;
            }
          }
        }
      }
      // Independently enumerate the component nodes that cover each aperture primal face.
      // A constrained solid tangential node removes its half from the active partition.
      for (const axis of axes) {
        for (let i = 0; i < g.faceCounts[axis]; i++) {
          const face = g.faceInfo(axis, i);
          if (face.boundary !== "aperture") continue;
          let expected = face.areaM2;
          if (axis !== component) {
            const c = g.cellCoordinates(face.minusCell ?? face.plusCell);
            const upper = [...c];
            upper[normal]++;
            const nodes = [g.faceIndex(component, ...c), g.faceIndex(component, ...upper)];
            const active = nodes.filter((j) => g.faceInfo(component, j).boundary !== "solid");
            expected = (face.areaM2 * active.length) / 2;
          }
          near(coverage.get(axis + ":" + i) ?? 0, expected);
        }
      }
    }
  }
  assert.ok(checked > 0 && corners > 0 && mixedSides > 0 && constraints > 0);
  t.diagnostic(JSON.stringify({ checked, maxError, corners, mixedSides, constraints }));
});

test("plural one-window carrier exactly matches singular and owns input arrays", () => {
  for (const id of ["left", "right"]) {
    const { building, scenario, g } = opposite(2, [id]);
    const single = createFixedApertureMacGrid(building, scenario);
    const velocity = createFixedMultiApertureMacOperators(g).zeroFaceField();
    for (const axis of axes) {
      for (let i = 0; i < velocity[axis].length; i++) {
        if (g.faceInfo(axis, i).boundary !== "solid") velocity[axis][i] = Math.sin(i + 0.3);
      }
    }
    const op = createFixedMultiApertureDualCarrier(g, velocity);
    const old = createFixedApertureDualCarrier(single, velocity);
    assert.equal(op.maxPrimalDivergencePerS, old.maxPrimalDivergencePerS);
    for (const axis of axes) velocity[axis].fill(0);
    for (const axis of axes) {
      for (let i = 0; i < velocity[axis].length; i++) {
        if (g.faceInfo(axis, i).boundary === "solid") continue;
        const cell = op.dualCell(axis, i);
        assert.deepEqual(cell, old.dualCell(axis, i));
        assert.ok(Object.isFrozen(cell));
        assert.ok(Object.isFrozen(cell.interfaces));
        assert.ok(cell.interfaces.every(Object.isFrozen));
      }
    }
    assert.throws(() => createFixedApertureDualCarrier(g, velocity), /validated fixed-aperture/);
    assert.throws(
      () => createFixedMultiApertureDualCarrier(single, velocity),
      /validated fixed multi-aperture/,
    );
    assert.throws(() => op.dualCell("z", -1));
    assert.throws(() => op.dualCell("z", 0), /not an active dual cell/);
    velocity.z[0] = 1;
    assert.throws(() => createFixedMultiApertureDualCarrier(g, velocity), /solid boundary/);
    velocity.z[0] = 0;
    velocity.x[0] = NaN;
    assert.throws(() => createFixedMultiApertureDualCarrier(g, velocity), /Nonfinite/);
  }
});
