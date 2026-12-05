import { inspectBuilding, inspectScenario } from "../../domain/src/index.js";
import {
  createRectangularMacLattice,
  type RectangularMacGrid,
} from "./rectangular-mac-lattice.js";

import {
  alignedAperture,
  resolveExteriorWindow,
  type FixedAperture,
} from "./aligned-aperture.js";

export type { FixedAperture, FixedApertureFace } from "./aligned-aperture.js";

type ApertureBoundary = "solid" | "aperture";

export interface FixedApertureMacGrid extends RectangularMacGrid<ApertureBoundary> {
  readonly aperture: FixedAperture;
}

/** Separate fixed, full-face exterior aperture; no pressure or flow is computed here. */
export function createFixedApertureMacGrid(
  buildingInput: unknown,
  scenarioInput: unknown,
): FixedApertureMacGrid {
  const geometry = inspectBuilding(buildingInput);
  const building = geometry.document;
  const scenario = inspectScenario(scenarioInput, building);
  const room = building.rooms[0];
  if (building.rooms.length !== 1 || !room) {
    throw new RangeError("Fixed aperture grid requires exactly one rectangular room.");
  }
  const active = scenario.openingStates.filter((state) => state.mode !== "closed");
  const state = active[0];
  if (active.length !== 1 || !state) {
    throw new RangeError("Fixed aperture grid requires exactly one open window.");
  }
  const resolved = resolveExteriorWindow(geometry, room, state);
  const lattice = createRectangularMacLattice(
    scenario.buildingKey,
    room.id,
    [room.xM, room.yM, 0],
    [room.widthM, room.depthM, building.heightM],
    scenario.mesh.cellSizeM,
  );
  const aperture = alignedAperture(geometry, room, resolved, lattice);
  const tangent = aperture.tangentAxis === "x" ? 0 : 1;
  const grid = lattice.withBoundary<ApertureBoundary>((axis, ijk, sign) => {
    if (
      axis === aperture.axis &&
      sign === aperture.outwardSign &&
      ijk[tangent] >= aperture.tangentStartIndex &&
      ijk[tangent] < aperture.tangentEndIndex &&
      ijk[2] >= aperture.zStartIndex &&
      ijk[2] < aperture.zEndIndex
    ) {
      return "aperture";
    }
    return "solid";
  });
  return Object.freeze({ ...grid, aperture });
}
