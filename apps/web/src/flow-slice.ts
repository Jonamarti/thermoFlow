import type { SealedMacGrid, Vector3 } from "../../../packages/mesh/src/index.js";
import type { MacFaceField } from "../../../packages/physics/src/index.js";
import { sliceAxes, sliceCell, type SliceGrid, type SlicePlane } from "./thermal-slice.js";

type DisplayGrid = SliceGrid & Pick<SealedMacGrid, "cellCoordinates" | "faceIndex">;

const AXES = ["x", "y", "z"] as const;
const DIRECTIONS = [0, 1, 2] as const;
export const DISPLAY_REST_MPS = 1e-10;

/** Average the two adjacent normal MAC faces for display only. */
export function cellVector(grid: DisplayGrid, field: MacFaceField, cell: Vector3): Vector3 {
  const result: [number, number, number] = [0, 0, 0];
  grid.cellIndex(...cell);
  for (const a of DIRECTIONS) {
    const axis = AXES[a];
    const high: [number, number, number] = [...cell];
    high[a]++;
    const lowValue = field[axis][grid.faceIndex(axis, ...cell)]!;
    const highValue = field[axis][grid.faceIndex(axis, ...high)]!;
    const value = lowValue / 2 + highValue / 2;
    if (!Number.isFinite(value)) throw new RangeError("Invalid display vector.");
    result[a] = value;
  }
  return result;
}

export function maxDisplayMagnitude(grid: DisplayGrid, field: MacFaceField): number {
  let maximum = 0;
  for (let i = 0; i < grid.cellCount; i++) {
    const magnitude = Math.hypot(...cellVector(grid, field, grid.cellCoordinates(i)));
    if (!Number.isFinite(magnitude)) throw new RangeError("Invalid display magnitude.");
    maximum = Math.max(maximum, magnitude);
  }
  return maximum;
}

/** Raster and glyphs share the same top-down row convention as temperature. */
export function vectorSlice(
  grid: DisplayGrid,
  field: MacFaceField,
  plane: SlicePlane,
  layer: number,
) {
  const axes = sliceAxes(plane);
  const columns = grid.shape[axes.horizontal];
  const rows = grid.shape[axes.vertical];
  const samples = [];
  for (let row = 0; row < rows; row++) {
    for (let column = 0; column < columns; column++) {
      const cell = sliceCell(grid, plane, layer, column, row);
      const vector = cellVector(grid, field, cell);
      const magnitude = Math.hypot(...vector);
      if (!Number.isFinite(magnitude)) throw new RangeError("Invalid display magnitude.");
      samples.push({
        index: grid.cellIndex(...cell),
        vector,
        magnitude,
        xM: (column + 0.5) * grid.spacingM[axes.horizontal],
        yM: (row + 0.5) * grid.spacingM[axes.vertical],
      });
    }
  }
  return samples;
}

// Preserve the existing velocity presentation API for callers and regression tests.
export const cellVelocity = cellVector;
export const maxDisplaySpeed = maxDisplayMagnitude;

export function flowSlice(
  grid: DisplayGrid,
  field: MacFaceField,
  plane: SlicePlane,
  layer: number,
) {
  return vectorSlice(grid, field, plane, layer).map(({ vector, magnitude, ...sample }) => ({
    ...sample,
    velocity: vector,
    speedMps: magnitude,
  }));
}

/** SVG direction uses positive physical vertical up, negative screen y. */
export function arrowDelta(
  vector: Vector3,
  plane: SlicePlane,
  scale: number,
  maxLengthM: number,
  minimumMagnitude = DISPLAY_REST_MPS,
): readonly [number, number] | null {
  if (
    !Number.isFinite(scale) ||
    scale <= 0 ||
    !Number.isFinite(minimumMagnitude) ||
    minimumMagnitude < 0 ||
    !Number.isFinite(maxLengthM) ||
    maxLengthM <= 0
  ) {
    throw new RangeError("Invalid arrow scale.");
  }
  const { horizontal, vertical } = sliceAxes(plane);
  const x = vector[horizontal];
  const y = -vector[vertical];
  const magnitude = Math.hypot(x, y);
  if (!Number.isFinite(magnitude)) throw new RangeError("Invalid arrow vector.");
  if (magnitude <= minimumMagnitude) return null;
  const length = maxLengthM * Math.min(1, magnitude / scale);
  return [(x / magnitude) * length, (y / magnitude) * length];
}
