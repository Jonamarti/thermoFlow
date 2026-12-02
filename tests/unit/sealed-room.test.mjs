import test from "node:test";
import assert from "node:assert/strict";
import { toKelvin, toCelsius, roomVolumeM3 } from "../../dist/packages/domain/src/index.js";
import { SEALED_ROOM } from "../../dist/packages/templates/src/index.js";
import { SealedSimulation } from "../../dist/packages/simulation/src/index.js";

const make = () => new SealedSimulation(SEALED_ROOM.dimensions, toKelvin(20), toKelvin(5));

test("SI conversion and synthetic fixture", () => {
  assert.equal(toKelvin(0), 273.15);
  assert.equal(toCelsius(toKelvin(20)), 20);
  assert.ok(Math.abs(roomVolumeM3(SEALED_ROOM.dimensions) - 31.2) < 1e-12);
  assert.equal(SEALED_ROOM.openings.length, 2);
  assert.ok(SEALED_ROOM.openings.every((item) => item.state === "closed"));
});
test("sealed box conserves temperature and internal energy under changing exterior", () => {
  const sim = make();
  const initial = sim.snapshot();
  for (const exterior of [-30, 5, 50, 0, 20]) {
    sim.setExterior(toKelvin(exterior));
    for (let i = 0; i < 60; i++) sim.advance(60);
    const current = sim.snapshot();
    assert.equal(current.temperatureK, initial.temperatureK);
    assert.equal(current.internalEnergyJ, initial.internalEnergyJ);
    assert.equal(current.energyErrorJ, 0);
    assert.equal(current.thermalPowerW, 0);
    assert.equal(current.massFlowKgS, 0);
    assert.equal(current.exteriorK, toKelvin(exterior));
  }
  assert.equal(sim.snapshot().elapsedS, 18000);
});
test("exterior update does not reset clock; reset preserves exterior", () => {
  const sim = make();
  sim.advance(17);
  sim.setExterior(toKelvin(-10));
  assert.equal(sim.snapshot().elapsedS, 17);
  sim.reset(toKelvin(24));
  assert.equal(sim.snapshot().elapsedS, 0);
  assert.equal(sim.snapshot().temperatureK, toKelvin(24));
  assert.equal(sim.snapshot().exteriorK, toKelvin(-10));
  assert.equal(sim.snapshot().energyErrorJ, 0);
});
test("time partitioning and immutable snapshots", () => {
  const a = make(),
    b = make();
  a.advance(3600);
  for (let i = 0; i < 360; i++) b.advance(10);
  assert.deepEqual(a.snapshot(), b.snapshot());
  assert.throws(() => {
    a.snapshot().elapsedS = 2;
  }, TypeError);
});
test("reject nonfinite or invalid inputs without changing state", () => {
  const sim = make(),
    before = sim.snapshot();
  for (const n of [NaN, Infinity, -1]) {
    assert.throws(() => sim.advance(n), RangeError);
    assert.throws(() => sim.setExterior(n), RangeError);
    assert.throws(() => sim.reset(n), RangeError);
  }
  assert.deepEqual(sim.snapshot(), before);
  assert.throws(() => roomVolumeM3({ widthM: 0, depthM: 3, heightM: 2 }), RangeError);
  assert.throws(() => toKelvin(-274), RangeError);
});
