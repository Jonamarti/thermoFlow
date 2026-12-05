import { inspectBuilding, inspectScenario } from "../../domain/src/index.js";
import {
  createRectangularMacLattice,
  type RectangularGridFace,
  type RectangularMacGrid,
} from "./rectangular-mac-lattice.js";

export {
  MAX_GRID_CELLS,
  MAX_GRID_FACES,
  type Axis,
  type Vector3,
} from "./rectangular-mac-lattice.js";

export type GridFace = RectangularGridFace<"sealed">;
export type SealedMacGrid = RectangularMacGrid<"sealed">;

/** Immutable, implicit MAC topology for one closed rectangular air volume. */
export function createSealedMacGrid(buildingInput: unknown, scenarioInput: unknown): SealedMacGrid {
  const building = inspectBuilding(buildingInput).document;
  const scenario = inspectScenario(scenarioInput, building);
  const room = building.rooms[0];
  if (building.rooms.length !== 1 || !room) {
    throw new RangeError("Sealed MAC grid requires exactly one rectangular room.");
  }
  if (scenario.openingStates.some((opening) => opening.mode !== "closed")) {
    throw new RangeError("Sealed MAC grid requires every opening to be closed.");
  }
  return createRectangularMacLattice(
    scenario.buildingKey,
    room.id,
    [room.xM, room.yM, 0],
    [room.widthM, room.depthM, building.heightM],
    scenario.mesh.cellSizeM,
  ).withBoundary<"sealed">(() => "sealed");
}
