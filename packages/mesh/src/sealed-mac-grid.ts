import { inspectBuilding, inspectScenario } from "../../domain/src/index.js";

export type Axis = "x" | "y" | "z";
export type Vector3 = readonly [number, number, number];

export const MAX_GRID_CELLS = 1_000_000;
export const MAX_GRID_FACES = 6_000_000;

type AxisValues<T> = Readonly<Record<Axis, T>>;

export interface GridFace {
  readonly axis: Axis;
  readonly index: number;
  readonly coordinates: Vector3;
  readonly centerM: Vector3;
  readonly areaM2: number;
  readonly minusCell: number | null;
  readonly plusCell: number | null;
  readonly boundary: "interior" | "sealed";
}

export interface SealedMacGrid {
  readonly buildingKey: string;
  readonly roomId: string;
  readonly originM: Vector3;
  readonly lengthsM: Vector3;
  readonly requestedCellSizeM: number;
  readonly shape: Vector3;
  readonly spacingM: Vector3;
  readonly cellCount: number;
  readonly cellVolumeM3: number;
  readonly faceShapes: AxisValues<Vector3>;
  readonly faceCounts: AxisValues<number>;
  readonly faceAreasM2: AxisValues<number>;
  readonly totalFaceCount: number;
  cellIndex(i: number, j: number, k: number): number;
  cellCoordinates(index: number): Vector3;
  cellCenterM(index: number): Vector3;
  faceIndex(axis: Axis, i: number, j: number, k: number): number;
  faceInfo(axis: Axis, index: number): GridFace;
}

function vector(x: number, y: number, z: number): Vector3 {
  return Object.freeze([x, y, z] as const);
}

function boundedCount(count: number, limit: number, label: string): number {
  if (!Number.isSafeInteger(count) || count < 1 || count > limit) {
    throw new RangeError(label + " exceeds grid budget.");
  }
  return count;
}

function count(shape: Vector3): number {
  return shape[0] * shape[1] * shape[2];
}

function axisNumber(axis: Axis): 0 | 1 | 2 {
  if (axis === "x") return 0;
  if (axis === "y") return 1;
  if (axis === "z") return 2;
  throw new RangeError("Invalid face axis.");
}

function checkedIndex(value: number, length: number): void {
  if (!Number.isSafeInteger(value) || value < 0 || value >= length) {
    throw new RangeError("Grid index is out of bounds.");
  }
}

function linear(shape: Vector3, i: number, j: number, k: number): number {
  checkedIndex(i, shape[0]);
  checkedIndex(j, shape[1]);
  checkedIndex(k, shape[2]);
  return i + shape[0] * (j + shape[1] * k);
}

function coordinates(shape: Vector3, index: number): Vector3 {
  checkedIndex(index, count(shape));
  const plane = Math.floor(index / shape[0]);
  return vector(index % shape[0], plane % shape[1], Math.floor(plane / shape[1]));
}

function center(
  origin: Vector3,
  spacing: Vector3,
  ijk: Vector3,
  normal: 0 | 1 | 2 | null,
): Vector3 {
  return vector(
    origin[0] + (ijk[0] + (normal === 0 ? 0 : 0.5)) * spacing[0],
    origin[1] + (ijk[1] + (normal === 1 ? 0 : 0.5)) * spacing[1],
    origin[2] + (ijk[2] + (normal === 2 ? 0 : 0.5)) * spacing[2],
  );
}

function faceNeighbour(
  shape: Vector3,
  face: Vector3,
  normal: 0 | 1 | 2,
  minus: boolean,
): number | null {
  const component = face[normal] - (minus ? 1 : 0);
  if (component < 0 || component >= shape[normal]) return null;
  return linear(
    shape,
    normal === 0 ? component : face[0],
    normal === 1 ? component : face[1],
    normal === 2 ? component : face[2],
  );
}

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
  const h = scenario.mesh.cellSizeM;
  const originM = vector(room.xM, room.yM, 0);
  const lengthsM = vector(room.widthM, room.depthM, building.heightM);
  const cellsAlong = (length: number) =>
    boundedCount(Math.max(1, Math.ceil(length / h)), MAX_GRID_CELLS, "Axis count");
  const shape = vector(cellsAlong(lengthsM[0]), cellsAlong(lengthsM[1]), cellsAlong(lengthsM[2]));
  const cellCount = boundedCount(count(shape), MAX_GRID_CELLS, "Cell count");
  const [nx, ny, nz] = shape;
  const spacingM = vector(lengthsM[0] / nx, lengthsM[1] / ny, lengthsM[2] / nz);
  const [dx, dy, dz] = spacingM;
  const faceShapes = Object.freeze({
    x: vector(nx + 1, ny, nz),
    y: vector(nx, ny + 1, nz),
    z: vector(nx, ny, nz + 1),
  });
  const faceCounts = Object.freeze({
    x: count(faceShapes.x),
    y: count(faceShapes.y),
    z: count(faceShapes.z),
  });
  const totalFaceCount = boundedCount(
    faceCounts.x + faceCounts.y + faceCounts.z,
    MAX_GRID_FACES,
    "Face count",
  );
  const faceAreasM2 = Object.freeze({ x: dy * dz, y: dx * dz, z: dx * dy });
  const grid: SealedMacGrid = {
    buildingKey: scenario.buildingKey,
    roomId: room.id,
    originM,
    lengthsM,
    requestedCellSizeM: h,
    shape,
    spacingM,
    cellCount,
    cellVolumeM3: dx * dy * dz,
    faceShapes,
    faceCounts,
    faceAreasM2,
    totalFaceCount,
    cellIndex(i, j, k) {
      return linear(shape, i, j, k);
    },
    cellCoordinates(index) {
      return coordinates(shape, index);
    },
    cellCenterM(index) {
      return center(originM, spacingM, coordinates(shape, index), null);
    },
    faceIndex(axis, i, j, k) {
      axisNumber(axis);
      return linear(faceShapes[axis], i, j, k);
    },
    faceInfo(axis, index) {
      const normal = axisNumber(axis);
      const ijk = coordinates(faceShapes[axis], index);
      const minusCell = faceNeighbour(shape, ijk, normal, true);
      const plusCell = faceNeighbour(shape, ijk, normal, false);
      return Object.freeze({
        axis,
        index,
        coordinates: ijk,
        centerM: center(originM, spacingM, ijk, normal),
        areaM2: faceAreasM2[axis],
        minusCell,
        plusCell,
        boundary: minusCell === null || plusCell === null ? "sealed" : "interior",
      });
    },
  };
  return Object.freeze(grid);
}
