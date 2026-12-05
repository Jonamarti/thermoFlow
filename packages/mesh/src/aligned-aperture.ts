import type {
  BuildingGeometry,
  OpeningState,
  RoomPlan,
} from "../../domain/src/index.js";
import type { createRectangularMacLattice, RectangularGridFace } from "./rectangular-mac-lattice.js";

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


export function resolveExteriorWindow(
  geometry: BuildingGeometry,
  room: RoomPlan,
  state: OpeningState,
) {
  const building = geometry.document;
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

  return { opening, wall, outwardSign };
}

export function alignedAperture(
  geometry: BuildingGeometry,
  room: RoomPlan,
  resolved: ReturnType<typeof resolveExteriorWindow>,
  lattice: ReturnType<typeof createRectangularMacLattice>,
): FixedAperture {
  const building = geometry.document;
  const { opening, wall, outwardSign } = resolved;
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
  return aperture;
}
