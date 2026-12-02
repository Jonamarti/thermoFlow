/** Coordinates and dimensions are metres, z points upward, all floors start at z=0. */
export interface RoomPlan {
  readonly id: string;
  readonly xM: number;
  readonly yM: number;
  readonly widthM: number;
  readonly depthM: number;
}

export type WallAxis = "x" | "y";

/** A wall lies at a fixed coordinate on axis, and spans startM..endM on the other axis. */
export interface WallSegment {
  readonly id: string;
  readonly axis: WallAxis;
  readonly coordinateM: number;
  readonly startM: number;
  readonly endM: number;
  readonly negativeRoomId: string | null;
  readonly positiveRoomId: string | null;
}

export interface OpeningPlan {
  readonly id: string;
  readonly wallId: string;
  readonly kind: "window" | "door";
  readonly offsetM: number;
  readonly widthM: number;
  readonly sillM: number;
  readonly heightM: number;
  readonly operation: "fixed" | "casement" | "tilt-turn" | "hinged";
  readonly hinge: "start" | "end" | null;
  readonly swing: "negative" | "positive" | null;
  readonly shutter: boolean;
}

/** Walls are derived, not duplicated in the serialized source of truth. */
export interface BuildingDocument {
  readonly schemaVersion: 1;
  readonly id: string;
  readonly heightM: number;
  readonly rooms: readonly RoomPlan[];
  readonly openings: readonly OpeningPlan[];
}

export interface BuildingGeometry {
  readonly document: BuildingDocument;
  readonly walls: readonly WallSegment[];
  readonly floorAreaM2: number;
  readonly airVolumeM3: number;
}

/** Internal exact millimetre representation used for topology. */
export interface RectMm {
  readonly id: string;
  readonly x0: number;
  readonly x1: number;
  readonly y0: number;
  readonly y1: number;
}
