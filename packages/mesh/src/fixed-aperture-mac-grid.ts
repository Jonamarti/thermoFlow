import { inspectBuilding, inspectScenario } from "../../domain/src/index.js";
import {
  createRectangularMacLattice,
  type RectangularGridFace,
  type RectangularMacGrid,
} from "./rectangular-mac-lattice.js";

type VerticalAxis = "x" | "y";
type ApertureBoundary = "solid" | "aperture";

export type FixedApertureFace = RectangularGridFace<ApertureBoundary>;

export interface FixedAperture {
  readonly openingId: string;
  readonly wallId: string;
  readonly axis: VerticalAxis;
  readonly outwardSign: -1 | 1;
  readonly tangentAxis: VerticalAxis;
  readonly facePlaneIndex: number;
  readonly tangentStartIndex: number;
  readonly tangentEndIndex: number;
  readonly zStartIndex: number;
  readonly zEndIndex: number;
  readonly faceCount: number;
  readonly areaM2: number;
}

export interface FixedApertureMacGrid extends RectangularMacGrid<ApertureBoundary> {
  readonly aperture: FixedAperture;
}

// Only called on dimensions already normalized by the domain validator.
function mm(metres: number): number {
  return Math.round(metres * 1000);
}

function alignedEdge(edgeMm: number, lengthMm: number, cells: number): number {
  const product = edgeMm * cells;
  if (
    edgeMm < 0 ||
    edgeMm > lengthMm ||
    !Number.isSafeInteger(product) ||
    product % lengthMm !== 0
  ) {
    throw new RangeError("Fixed aperture edges must align exactly with grid faces.");
  }
  return product / lengthMm;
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
  const opening = building.openings.find((plan) => plan.id === state.openingId);
  if (
    !opening ||
    opening.kind !== "window" ||
    opening.shutter ||
    state.mode !== "casement" ||
    state.angleRad !== Math.PI / 2
  ) {
    throw new RangeError("Fixed aperture requires an unobstructed fully open casement window.");
  }
  const wall = geometry.walls.find((segment) => segment.id === opening.wallId);
  if (!wall) throw new RangeError("Missing aperture wall.");
  let outwardSign: -1 | 1;
  if (wall.negativeRoomId === room.id && wall.positiveRoomId === null) {
    outwardSign = 1;
  } else if (wall.positiveRoomId === room.id && wall.negativeRoomId === null) {
    outwardSign = -1;
  } else {
    throw new RangeError("Fixed aperture requires an exterior wall.");
  }

  const lattice = createRectangularMacLattice(
    scenario.buildingKey,
    room.id,
    [room.xM, room.yM, 0],
    [room.widthM, room.depthM, building.heightM],
    scenario.mesh.cellSizeM,
  );
  const normal = wall.axis === "x" ? 0 : 1;
  const tangent = wall.axis === "x" ? 1 : 0;
  const tangentAxis = wall.axis === "x" ? "y" : "x";
  const tangentLengthMm = mm(tangent === 0 ? room.widthM : room.depthM);
  const tangentOriginMm = mm(tangent === 0 ? room.xM : room.yM);
  const tangentLowMm = mm(wall.startM) - tangentOriginMm + mm(opening.offsetM);
  const tangentHighMm = tangentLowMm + mm(opening.widthM);
  const zLowMm = mm(opening.sillM);
  const zHighMm = zLowMm + mm(opening.heightM);
  const heightMm = mm(building.heightM);
  const tangentStartIndex = alignedEdge(tangentLowMm, tangentLengthMm, lattice.shape[tangent]);
  const tangentEndIndex = alignedEdge(tangentHighMm, tangentLengthMm, lattice.shape[tangent]);
  const zStartIndex = alignedEdge(zLowMm, heightMm, lattice.shape[2]);
  const zEndIndex = alignedEdge(zHighMm, heightMm, lattice.shape[2]);
  if (tangentStartIndex >= tangentEndIndex || zStartIndex >= zEndIndex) {
    throw new RangeError("Fixed aperture must contain at least one full face.");
  }
  const faceCount = (tangentEndIndex - tangentStartIndex) * (zEndIndex - zStartIndex);
  const aperture: FixedAperture = Object.freeze({
    openingId: opening.id,
    wallId: wall.id,
    axis: wall.axis,
    outwardSign,
    tangentAxis,
    facePlaneIndex: outwardSign === -1 ? 0 : lattice.shape[normal],
    tangentStartIndex,
    tangentEndIndex,
    zStartIndex,
    zEndIndex,
    faceCount,
    areaM2: faceCount * lattice.faceAreasM2[wall.axis],
  });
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
