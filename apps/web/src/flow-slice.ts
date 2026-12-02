import type { SealedMacGrid, Vector3 } from "../../../packages/mesh/src/index.js";
import type { MacFaceField } from "../../../packages/physics/src/index.js";
import { sliceAxes, sliceCell, type SlicePlane } from "./thermal-slice.js";

const AXES = ["x", "y", "z"] as const;
const DIRECTIONS = [0, 1, 2] as const;
export const DISPLAY_REST_MPS = 1e-10;

/** Average the two adjacent normal MAC faces for display only. */
export function cellVelocity(
  grid: SealedMacGrid,
  field: MacFaceField,
  cell: Vector3,
): Vector3 {
  const result: [number, number, number] = [0, 0, 0];
  grid.cellIndex(...cell);
  for (const a of DIRECTIONS) {
    const axis = AXES[a];
    const high: [number, number, number] = [...cell];
    high[a]++;
    const lowValue = field[axis][grid.faceIndex(axis, ...cell)]!;
    const highValue = field[axis][grid.faceIndex(axis, ...high)]!;
    const value = lowValue / 2 + highValue / 2;
    if (!Number.isFinite(value)) throw new RangeError("Invalid display velocity.");
    result[a] = value;
  }
  return result;
}

export function maxDisplaySpeed(grid: SealedMacGrid, field: MacFaceField): number {
  let maximum = 0;
  for (let i = 0; i < grid.cellCount; i++) {
    maximum = Math.max(maximum, Math.hypot(...cellVelocity(grid, field, grid.cellCoordinates(i))));
  }
  return maximum;
}

/** Raster and glyphs share the same top-down row convention as temperature. */
export function flowSlice(
  grid: SealedMacGrid,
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
      const velocity = cellVelocity(grid, field, cell);
      samples.push({
        index: grid.cellIndex(...cell),
        velocity,
        speedMps: Math.hypot(...velocity),
        xM: (column + 0.5) * grid.spacingM[axes.horizontal],
        yM: (row + 0.5) * grid.spacingM[axes.vertical],
      });
    }
  }
  return samples;
}

/** SVG direction uses positive physical vertical up, negative screen y. */
export function arrowDelta(
  velocity: Vector3,
  plane: SlicePlane,
  scaleMps: number,
  maxLengthM: number,
): readonly [number, number] | null {
  if (
    !Number.isFinite(scaleMps) ||
    scaleMps <= 0 ||
    !Number.isFinite(maxLengthM) ||
    maxLengthM <= 0
  ) {
    throw new RangeError("Invalid arrow scale.");
  }
  const { horizontal, vertical } = sliceAxes(plane);
  const x = velocity[horizontal];
  const y = -velocity[vertical];
  const speed = Math.hypot(x, y);
  if (!Number.isFinite(speed)) throw new RangeError("Invalid arrow velocity.");
  if (speed <= DISPLAY_REST_MPS) return null;
  const length = maxLengthM * Math.min(1, speed / scaleMps);
  return [(x / speed) * length, (y / speed) * length];
}
