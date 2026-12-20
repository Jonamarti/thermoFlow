import assert from "node:assert/strict";
import { test } from "node:test";
import { scenarioBuildingKey } from "../../dist/packages/domain/src/index.js";
import {
  createFixedInteriorCellGraph,
  createFixedInteriorDoorTopology,
  createSealedMacGrid,
} from "../../dist/packages/mesh/src/index.js";
const nu = 0.02,
  rho = 1.2;
function geometries(n, width, open, offset = 0, height = 1) {
  const rooms = [
    { id: "a", xM: 0, yM: 0, widthM: 1, depthM: 1 },
    { id: "b", xM: 1, yM: 0, widthM: 1, depthM: 1 },
  ];
  const model = {
    schemaVersion: 1,
    id: "two-cubes",
    heightM: 1,
    rooms,
    openings: [
      {
        id: "ab",
        wallId: "x:1000:0:1000",
        kind: "door",
        offsetM: offset,
        widthM: width,
        sillM: 0,
        heightM: height,
        operation: "hinged",
        hinge: "start",
        swing: "positive",
        shutter: false,
      },
    ],
  };
  const scenario = (b, isOpen) => ({
    schemaVersion: 1,
    buildingId: b.id,
    buildingKey: scenarioBuildingKey(b),
    roomTemperatures: b.rooms.map((r) => ({ roomId: r.id, temperatureK: 300 })),
    exteriorTemperatureK: 300,
    openingStates: b.openings.map((r) => ({
      openingId: r.id,
      mode: isOpen ? "hinged" : "closed",
      angleRad: isOpen ? Math.PI / 2 : 0,
      shutter: null,
    })),
    mesh: { cellSizeM: 1 / n },
    time: { durationS: 0.25, maxStepS: 0.125 },
  });
  return {
    graph: createFixedInteriorCellGraph(
      createFixedInteriorDoorTopology(model, scenario(model, open)),
    ),
    local: rooms.map((room) => {
      const single = { ...model, id: "sealed-" + room.id, rooms: [room], openings: [] };
      return createSealedMacGrid(single, scenario(single, false));
    }),
  };
}
const close = (x, y) =>
  assert(
    Math.abs(x - y) <= 64 * Number.EPSILON * Math.max(1, Math.abs(x), Math.abs(y)),
    JSON.stringify([x, y]),
  );
test("fixed interior apertures cover both tangential dual faces without assigning motion to boundary strips", () => {
  for (const n of [4, 8, 20]) {
    const h = 1 / n,
      A = h * h,
      M = rho * h ** 3;
    for (const [label, isOpen, y0, width, height] of [
      ["closed", false, 0.25, 0.5, 0.5],
      ["full", true, 0, 1, 1],
      ["off-centre", true, 0.25, 0.5, 0.5],
      ["mirrored-left", true, 0, 0.25, 0.5],
      ["mirrored-right", true, 0.75, 0.25, 0.5],
      ["thin", true, 0.5, h, h],
    ]) {
      const { graph, local } = geometries(n, width, isOpen, y0, height);
      const planes = new Set();
      for (const f of graph.edgesWithMacAddresses()) {
        if (!f.edge.openingId) continue;
        assert.equal(f.aliases.length, 2);
        const coords = local.map(
          (g) => g.faceInfo("x", f.aliases.find((a) => a.roomId === g.roomId).index).coordinates,
        );
        const [[x, y, z]] = coords;
        assert.equal(x, n);
        assert.deepEqual(coords[1], [0, y, z]);
        const key = y * n + z;
        assert(!planes.has(key));
        planes.add(key);
      }
      close(planes.size * A, isOpen ? width * height : 0);
      const contains = (y, z) => y >= 0 && y < n && z >= 0 && z < n && planes.has(y * n + z);
      for (const component of ["y", "z"]) {
        let total = 0,
          moving = 0,
          stationaryBorder = 0,
          mixed = 0,
          openSamples = 0,
          solid = 0;
        for (let j = 0; j <= n; j++)
          for (let k = 0; k < n; k++) {
            const [y, z] = component === "y" ? [j, k] : [k, j];
            const open =
              ((component === "y"
                ? Number(contains(y - 1, z)) + Number(contains(y, z))
                : Number(contains(y, z - 1)) + Number(contains(y, z))) *
                A) /
              2;
            const rect = (a, b, c, d) => Math.max(0, Math.min(b, d) - Math.max(a, c));
            const ymax = component === "y" ? j + 0.5 : k + 1,
              ymin = component === "y" ? j - 0.5 : k;
            const zmax = component === "z" ? j + 0.5 : k + 1,
              zmin = component === "z" ? j - 0.5 : k;
            close(
              open,
              isOpen
                ? rect(ymin * h, ymax * h, y0, y0 + width) * rect(zmin * h, zmax * h, 0, height)
                : 0,
            );
            total += open;
            if (j === 0 || j === n) {
              stationaryBorder += open;
              continue;
            }
            moving += open;
            if (open === 0) solid++;
            else if (open === A) openSamples++;
            else mixed++;
            // Isolate only this pair's seam contributions, not the full PDE or pressure projection.
            const a = (rho * nu * open) / h,
              b = (rho * nu * (A - open)) / (h / 2);
            const l = 1.375,
              r = -0.25,
              fL = a * (r - l) - b * l,
              fR = a * (l - r) - b * r;
            close(fL + fR, -b * (l + r));
            close(l * fL + r * fR, -a * (l - r) ** 2 - b * (l * l + r * r));
            const dt = (0.075 * h * h) / nu;
            for (const s of [-1, 1]) {
              let x = 1,
                y = s;
              for (let q = 0; q < 8; q++) {
                const afterX = x + (dt * (a * (y - x) - b * x)) / M;
                const afterY = y + (dt * (a * (x - y) - b * y)) / M;
                assert(afterX ** 2 + afterY ** 2 <= x * x + y * y + 1e-14);
                x = afterX;
                y = afterY;
              }
              const exact = (1 - (dt * (b + (1 - s) * a)) / M) ** 8;
              close(x, exact);
              close(y, s * exact);
            }
          }
        close(total, moving + stationaryBorder);
        close(total, isOpen ? width * height : 0);
        if (label === "off-centre") {
          close(stationaryBorder, component === "y" ? 0 : (width * h) / 2);
          assert.equal(mixed, component === "y" ? n : n / 2);
        }
        if (label === "closed" || label === "full") assert.equal(mixed, 0);
        assert.equal(openSamples + solid + mixed, n * (n - 1));
      }
    }
  }
});
