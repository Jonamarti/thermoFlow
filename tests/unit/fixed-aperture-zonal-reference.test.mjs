import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import test from "node:test";

const fixture = JSON.parse(
  readFileSync(new URL("../fixtures/fixed-aperture-zonal-endpoints.json", import.meta.url), "utf8"),
);
const roomVolumeM3 = 4;
const referenceTemperatureK = 300;
const densityKgM3 = 1.2;
const cvJkgK = 718;
const apertureWidthM = 0.5;
const apertureHeightM = 1;
const gravityMPerS2 = 10;
const betaPerK = 0.01;
const conductance = (cd) =>
  (2 / 3) *
  cd *
  apertureWidthM *
  Math.sqrt(2 * gravityMPerS2 * betaPerK) *
  (apertureHeightM / 2) ** 1.5;
const exchangeM3S = (contrastK, cd) => conductance(cd) * Math.sqrt(Math.abs(contrastK));
const mixedContrastK = (initialK, elapsedS, cd) =>
  initialK /
  (1 + (conductance(cd) * elapsedS * Math.sqrt(Math.abs(initialK))) / (2 * roomVolumeM3)) ** 2;

function byHeightQuadrature(contrastK, cd) {
  const count = 32768;
  const dz = apertureHeightM / count;
  let inward = 0;
  let outward = 0;
  let lower = 0;
  let upper = 0;
  for (let i = 0; i < count; i++) {
    const zRelativeM = (i + 0.5) * dz - apertureHeightM / 2;
    const pressureOverDensity = gravityMPerS2 * betaPerK * contrastK * zRelativeM;
    const flow =
      Math.sign(pressureOverDensity) *
      cd *
      apertureWidthM *
      dz *
      Math.sqrt(2 * Math.abs(pressureOverDensity));
    inward += Math.max(0, -flow);
    outward += Math.max(0, flow);
    if (zRelativeM < 0) lower += flow;
    else upper += flow;
  }
  return { inward, outward, lower, upper };
}

function integrateTemperatureRk4(initialK, elapsedS, cd) {
  const steps = 64;
  const dt = elapsedS / steps;
  const rate = (contrastK) => (-exchangeM3S(contrastK, cd) * contrastK) / roomVolumeM3;
  let value = initialK;
  for (let i = 0; i < steps; i++) {
    const a = rate(value);
    const b = rate(value + (dt * a) / 2);
    const c = rate(value + (dt * b) / 2);
    const d = rate(value + dt * c);
    value += (dt * (a + 2 * b + 2 * c + d)) / 6;
  }
  return value;
}

test("hydrostatic quadrature reproduces symmetric gross exchange, also reversed and isothermal", () => {
  for (const contrastK of [-5, 0, 5]) {
    for (const cd of [0.5, 0.6, 1]) {
      const flow = byHeightQuadrature(contrastK, cd);
      const integral = exchangeM3S(contrastK, cd);
      assert.ok(Math.abs(flow.inward - integral) < 1e-8);
      assert.ok(Math.abs(flow.outward - integral) < 1e-8);
      assert.ok(Math.abs(flow.inward - flow.outward) < 1e-14);
      assert.equal(Math.sign(flow.lower), contrastK === 0 ? 0 : -Math.sign(contrastK));
      assert.equal(Math.sign(flow.upper), Math.sign(contrastK));
    }
  }
  assert.equal(exchangeM3S(5, 0.5) * 2, exchangeM3S(5, 1));
  assert.equal(exchangeM3S(0, 0.6), 0);
});

test("well-mixed temperature agrees with independent RK4 and accumulated advection", () => {
  const elapsedS = 0.5;
  for (const initialK of [-5, 0, 5]) {
    for (const cd of [0.5, 0.6, 1]) {
      const endpointK = mixedContrastK(initialK, elapsedS, cd);
      assert.ok(Math.abs(endpointK - integrateTemperatureRk4(initialK, elapsedS, cd)) < 1e-12);
      assert.ok(Math.abs(endpointK) <= Math.abs(initialK));
      const count = 32768;
      const dt = elapsedS / count;
      let transported = 0;
      for (let i = 0; i < count; i++) {
        const c = mixedContrastK(initialK, (i + 0.5) * dt, cd);
        transported -= exchangeM3S(c, cd) * c * dt;
      }
      assert.ok(Math.abs(transported - roomVolumeM3 * (endpointK - initialK)) < 1e-11);
    }
  }
});

test("archived endpoint fixture has a consistent heat ledger; volume-conditioned comparison is not a gate", () => {
  assert.equal(fixture.source.run, 47556453384);
  assert.equal(fixture.rows.length, 6);
  assert.equal(new Set(fixture.rows.map(({ hM, dtS }) => `${hM}/${dtS}`)).size, 6);
  const heatCapacityJPerK = roomVolumeM3 * densityKgM3 * cvJkgK;
  const initialK = 305;
  for (const row of fixture.rows) {
    assert.equal(row.elapsedS, 0.5);
    assert.ok(row.meanTemperatureK > referenceTemperatureK && row.meanTemperatureK < initialK);
    assert.ok(row.grossInflowM3 > 0 && row.grossOutflowM3 > 0);
    const ledgerFromMeanJ = heatCapacityJPerK * (row.meanTemperatureK - initialK);
    assert.ok(
      Math.abs(ledgerFromMeanJ - row.apertureHeatJ) <
        32 * Number.EPSILON * initialK * heatCapacityJPerK,
    );
    // Compare temperatures at the already observed volume. Never use this
    // reconstruction to assert a field or aperture-flow accuracy threshold.
    const conditionedK =
      initialK + (initialK - referenceTemperatureK) * Math.expm1(-row.grossInflowM3 / roomVolumeM3);
    const reverse =
      -roomVolumeM3 * Math.log1p((conditionedK - initialK) / (initialK - referenceTemperatureK));
    assert.ok(
      Math.abs(reverse - row.grossInflowM3) < 32 * Number.EPSILON * initialK * roomVolumeM3,
    );
  }
});
