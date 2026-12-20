import test from "node:test";
import assert from "node:assert/strict";
import { scenarioBuildingKey } from "../../dist/packages/domain/src/index.js";
import { createSealedMacGrid } from "../../dist/packages/mesh/src/index.js";
import { createSealedMacOperators } from "../../dist/packages/physics/src/index.js";
import { bindTracerPanel } from "../../dist/apps/web/src/tracer-panel.js";
function gridBox() {
  const building = {
    schemaVersion: 1,
    id: "tracer-display-fixture",
    heightM: 3,
    rooms: [{ id: "room", xM: 0, yM: 0, widthM: 3, depthM: 3 }],
    openings: [],
  };
  const scenario = {
    schemaVersion: 1,
    buildingId: building.id,
    buildingKey: scenarioBuildingKey(building),
    roomTemperatures: [{ roomId: "room", temperatureK: 300 }],
    exteriorTemperatureK: 280,
    openingStates: [],
    mesh: { cellSizeM: 1 },
    time: { durationS: 1, maxStepS: 0.125 },
  };
  return createSealedMacGrid(building, scenario);
}
function velocity(grid) {
  const f = createSealedMacOperators(grid).zeroFaceField();
  for (let i = 0; i < f.x.length; i++)
    if (grid.faceInfo("x", i).boundary === "interior") f.x[i] = 1;
  return f;
}
class Node {
  dataset = {};
  attributes = new Map();
  children = [];
  checked = true;
  disabled = false;
  textContent = "";
  setAttribute(k, v) {
    this.attributes.set(k, v);
  }
  replaceChildren() {
    this.children = [];
  }
  append(c) {
    this.children.push(c);
  }
}
test("an invalid tracer frame cannot change accepted fields and reset resumes at physical time", () => {
  const old = globalThis.document;
  globalThis.document = { createElementNS: () => new Node() };
  try {
    const grid = gridBox(),
      f = velocity(grid);
    const a = { velocity: f, elapsedS: 0 },
      ok = { velocity: f, elapsedS: 0.125 },
      validLater = { velocity: f, elapsedS: 0.375 };
    const bad = { velocity: { ...f, z: new Float64Array(1) }, elapsedS: 0.25 };
    const retained = structuredClone([a, ok, bad, validLater]);
    const [toggle, pause, group, status] = Array.from({ length: 4 }, () => new Node());
    const panel = bindTracerPanel(toggle, pause, group, status);
    const show = () => panel.render(grid, "xy", 1, false);
    panel.reset(grid, 0);
    show();
    const seeds = group.dataset.positions;
    assert.equal(JSON.parse(seeds).length, 36);
    assert(group.children.length > 0);
    panel.advance(grid, a, ok);
    show();
    assert.equal(group.dataset.sampleTime, "0.125");
    assert.notEqual(group.dataset.positions, seeds);
    panel.advance(grid, ok, bad);
    show();
    assert.equal(group.dataset.sampleTime, "0.125");
    assert.equal(group.dataset.positions, "[]");
    assert.equal(group.dataset.visible, "0");
    assert.equal(group.children.length, 0);
    assert.match(status.textContent, /no disponibles.*Reinícialos/);
    assert.equal(pause.disabled, true);
    panel.togglePause();
    panel.advance(grid, ok, validLater);
    show();
    assert.equal(group.dataset.sampleTime, "0.125");
    assert.equal(group.dataset.positions, "[]");
    panel.reset(grid, validLater.elapsedS);
    show();
    assert.equal(group.dataset.sampleTime, "0.375");
    assert.equal(group.dataset.positions, seeds);
    assert.equal(pause.disabled, false);
    assert.doesNotMatch(status.textContent, /no disponibles/);
    panel.advance(grid, validLater, { velocity: f, elapsedS: 0.5 });
    show();
    assert.equal(group.dataset.sampleTime, "0.5");
    assert.notEqual(group.dataset.positions, seeds);
    assert.deepEqual([a, ok, bad, validLater], retained);
  } finally {
    if (old === undefined) delete globalThis.document;
    else globalThis.document = old;
  }
});
