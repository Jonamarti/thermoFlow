import test from "node:test";
import assert from "node:assert/strict";
import { scenarioBuildingKey } from "../../dist/packages/domain/src/index.js";
import { createFixedMultiApertureMacGrid } from "../../dist/packages/mesh/src/index.js";
import {
  createFixedMultiApertureMacOperators,
  createFixedMultiApertureViscosity,
} from "../../dist/packages/physics/src/index.js";

const nu = 0.1;
const rho = 1.2;
const dt = 0.05;
const close = (u, v) => assert.ok(Math.abs(u - v) < 1e-12, u + " != " + v);

function probe(mixed, x) {
  const opening = (id, wallId, offsetM, widthM) => ({
    id,
    wallId,
    kind: "window",
    offsetM,
    widthM,
    sillM: 0,
    heightM: 1,
    operation: "casement",
    hinge: "start",
    swing: "positive",
    shutter: false,
  });
  const building = {
    schemaVersion: 1,
    id: "split-wall-stress",
    heightM: 1,
    rooms: [{ id: "room", xM: 0, yM: 0, widthM: 2, depthM: 2 }],
    openings: [opening("west", "x:0:0:2000", 0, 2), opening("south", "y:0:0:2000", 1, 1)],
  };
  const grid = createFixedMultiApertureMacGrid(building, {
    schemaVersion: 1,
    buildingId: building.id,
    buildingKey: scenarioBuildingKey(building),
    roomTemperatures: [{ roomId: "room", temperatureK: 300 }],
    exteriorTemperatureK: 300,
    openingStates: building.openings.map(({ id }) => ({
      openingId: id,
      mode: id === "west" || mixed ? "casement" : "closed",
      angleRad: id === "west" || mixed ? Math.PI / 2 : 0,
      shutter: null,
    })),
    mesh: { cellSizeM: 1 },
    time: { durationS: 1, maxStepS: dt },
  });
  const field = createFixedMultiApertureMacOperators(grid).zeroFaceField();
  const index = grid.faceIndex("x", x, 0, 0);
  field.x[index] = 2;
  const r = createFixedMultiApertureViscosity(grid, nu, rho).step(field, dt);
  return { value: r.velocity.x[index], d: r.diagnostics };
}

test("only the solid half of a mixed side applies viscous wall impulse", () => {
  // At x=1 the dual volume is one. The y-low physical side spans x=[.5,1.5];
  // opening only x=[1,2] removes the half x=[1,1.5] and leaves x=[.5,1].
  // z walls supply conductance 4*nu total; the mixed y-low wall supplies nu.
  // Three other unit conductances face x+/x-/y+; x+ is constrained.
  const mixed = probe(true, 1);
  const closed = probe(false, 1);
  close(mixed.value, 2 * (1 - 8 * nu * dt));
  close(closed.value, 2 * (1 - 9 * nu * dt));
  close(mixed.d.initialMomentumKgMps[0], 2 * rho);
  close(mixed.d.solidWallImpulseKgMps[0], -2 * rho * nu * dt * 5);
  close(closed.d.solidWallImpulseKgMps[0], -2 * rho * nu * dt * 6);
  close(mixed.d.constraintImpulseKgMps[0], -2 * rho * nu * dt);
  // x=0 is instead a normal aperture half-volume. Its y-low transverse side
  // covers only x=[0,.5], so the adjacent aperture cannot remove wall area.
  const clipped = probe(true, 0);
  const clippedClosed = probe(false, 0);
  close(clipped.d.initialMomentumKgMps[0], rho);
  close(clipped.value, 2 * (1 - 9 * nu * dt));
  close(clipped.d.solidWallImpulseKgMps[0], -2 * rho * nu * dt * 3);
  close(clipped.d.constraintImpulseKgMps[0], 0);
  close(clipped.value, clippedClosed.value);
  for (const { d } of [mixed, closed, clipped, clippedClosed]) {
    close(d.momentumErrorKgMps[0], 0);
    close(d.kineticRateIdentityErrorW, 0);
    close(d.energyIdentityErrorJ, 0);
    assert.ok(d.finalKineticEnergyJ < d.initialKineticEnergyJ);
  }
});

test("whole-face means can hide a nonzero solid-subface stress at a junction", () => {
  // A local manufactured pair across the same y-low side. Let r range from
  // 0 to .5 on each half; equal lateral bumps b(r)=r^3*(.5-r)^3 vanish with
  // two derivatives at the join. Use +b(r)*qS(y) on the solid half and
  // -b(r)*qO(y) on the open half. Neither is the zero field on its own.
  const qS = (y) => y - y ** 2;
  const qO = (y) => 1 / 8 + (7 / 8) * y ** 2 - y ** 3;
  const sInt = (y) => y ** 2 / 2 - y ** 3 / 3;
  const oInt = (y) => y / 8 + (7 / 24) * y ** 3 - y ** 4 / 4;
  close(qS(0), 0);
  close(qS(1), 0);
  close(qO(1), 0);
  const qSPrime = (y) => 1 - 2 * y;
  const qOPrime = (y) => (7 / 4) * y - 3 * y ** 2;
  close(qOPrime(0), 0);
  // If y is normalized to depth, physical shear is scaled by 1/depth.
  // Neither the first whole-side average nor its next row reveals the split.
  const half = 0.5;
  const bump = (r) => r ** 3 * (half - r) ** 3;
  const bumpIntegral = (half ** 7 * 36) / 5040;
  // Degree-six bump: independent four-point Gauss-Legendre check.
  const nodes = [0.3399810435848563, 0.8611363115940526];
  const weights = [0.6521451548625461, 0.3478548451374538];
  close(
    (nodes.reduce(
      (total, x, i) =>
        total + weights[i] * (bump((half * (1 - x)) / 2) + bump((half * (1 + x)) / 2)),
      0,
    ) *
      half) /
      2,
    bumpIntegral,
  );
  for (const [low, high] of [
    [0, 0.5],
    [0.5, 1],
  ]) {
    close(sInt(high) - sInt(low), 1 / 12);
    close(oInt(high) - oInt(low), 1 / 12);
    close(bumpIntegral * (sInt(high) - sInt(low) - oInt(high) + oInt(low)), 0);
  }
  const physicalSolidForce = -rho * nu * bumpIntegral * qSPrime(0);
  close(physicalSolidForce, (-rho * nu) / 17920);
  assert.ok(physicalSolidForce < 0);
  close(-rho * nu * bumpIntegral * qOPrime(0), 0);
  // This is a local information-loss witness, not a velocity/pressure
  // solution of the room and not an error estimate for either wall method.
});
