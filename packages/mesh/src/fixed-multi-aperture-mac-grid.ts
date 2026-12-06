import { inspectBuilding, inspectScenario } from "../../domain/src/index.js";
import { alignedAperture, type FixedAperture, resolveExteriorWindow } from "./aligned-aperture.js";
import {
  type Axis,
  createRectangularMacLattice,
  type RectangularMacGrid,
  type Vector3,
} from "./rectangular-mac-lattice.js";

type ApertureBoundary = "solid" | "aperture";
type VerticalAxis = "x" | "y";

export interface FixedMultiApertureMacGrid extends RectangularMacGrid<ApertureBoundary> {
  /** Canonical ascending opening ID order; no singular aperture fallback. */
  readonly apertures: readonly FixedAperture[];
  readonly apertureFaceCount: number;
  readonly apertureAreaM2: number;
  /** Null for solid and interior faces; canonical immutable owner for an open face. */
  apertureForFace(axis: Axis, index: number): FixedAperture | null;
}

function sideIndex(axis: VerticalAxis, sign: -1 | 1): 0 | 1 | 2 | 3 {
  if (axis === "x") return sign === -1 ? 0 : 1;
  return sign === -1 ? 2 : 3;
}

/** One room, one or more distinct fixed, unobstructed, aligned exterior windows. */
export function createFixedMultiApertureMacGrid(
  buildingInput: unknown,
  scenarioInput: unknown,
): FixedMultiApertureMacGrid {
  const geometry = inspectBuilding(buildingInput);
  const building = geometry.document;
  const scenario = inspectScenario(scenarioInput, building);
  const room = building.rooms[0];
  if (building.rooms.length !== 1 || !room) {
    throw new RangeError("Fixed multi-aperture grid requires exactly one rectangular room.");
  }
  const active = scenario.openingStates.filter((state) => state.mode !== "closed");
  if (active.length === 0) {
    throw new RangeError("Fixed multi-aperture grid requires at least one open window.");
  }
  const resolved = active.map((state) => resolveExteriorWindow(geometry, room, state));
  const lattice = createRectangularMacLattice(
    scenario.buildingKey,
    room.id,
    [room.xM, room.yM, 0],
    [room.widthM, room.depthM, building.heightM],
    scenario.mesh.cellSizeM,
  );
  const apertures = Object.freeze(
    resolved
      .map((window) => alignedAperture(geometry, room, window, lattice))
      .sort((a, b) => (a.openingId < b.openingId ? -1 : a.openingId > b.openingId ? 1 : 0)),
  );
  const [nx, ny, nz] = lattice.shape;
  // Store only the four vertical boundary planes, not all volume faces.
  // Combined length = 2*ny*nz + 2*nx*nz, already bounded by the lattice face cap.
  const sides = [
    new Int32Array(ny * nz),
    new Int32Array(ny * nz),
    new Int32Array(nx * nz),
    new Int32Array(nx * nz),
  ] as const;
  let apertureFaceCount = 0;
  let apertureAreaM2 = 0;
  for (const [ordinal, aperture] of apertures.entries()) {
    const mask = sides[sideIndex(aperture.axis, aperture.outwardSign)];
    const width = aperture.axis === "x" ? ny : nx;
    let count = 0;
    for (let k = aperture.zStartIndex; k < aperture.zEndIndex; k++) {
      for (let j = aperture.tangentStartIndex; j < aperture.tangentEndIndex; j++) {
        const index = j + width * k;
        if (mask[index] !== 0) throw new RangeError("Overlapping aperture face ownership.");
        mask[index] = ordinal + 1;
        count++;
      }
    }
    if (count !== aperture.faceCount) throw new Error("Aperture face count mismatch.");
    apertureFaceCount += count;
    apertureAreaM2 += aperture.areaM2;
  }
  function owner(axis: Axis, ijk: Vector3, sign: -1 | 1): FixedAperture | null {
    if (axis === "z") return null;
    const mask = sides[sideIndex(axis, sign)];
    const index = axis === "x" ? ijk[1] + ny * ijk[2] : ijk[0] + nx * ijk[2];
    const ordinal = mask[index]!;
    return ordinal === 0 ? null : apertures[ordinal - 1]!;
  }
  const grid = lattice.withBoundary<ApertureBoundary>((axis, ijk, sign) =>
    owner(axis, ijk, sign) === null ? "solid" : "aperture",
  );
  return Object.freeze({
    ...grid,
    apertures,
    apertureFaceCount,
    apertureAreaM2,
    apertureForFace(axis: Axis, index: number): FixedAperture | null {
      const face = grid.faceInfo(axis, index);
      if (face.boundary !== "aperture") return null;
      const aperture = owner(axis, face.coordinates, face.minusCell === null ? -1 : 1);
      if (aperture === null) throw new Error("Missing aperture face owner.");
      return aperture;
    },
  });
}
