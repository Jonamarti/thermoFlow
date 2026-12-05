import type { SealedMacGrid } from "../../../packages/mesh/src/index.js";

export type SliceGrid = Pick<
  SealedMacGrid,
  "shape" | "spacingM" | "lengthsM" | "originM" | "cellCount" | "cellIndex"
>;

export type SlicePlane = "xy" | "xz" | "yz";
type Direction = 0 | 1 | 2;
type Cell = readonly [number, number, number];

export interface SliceAxes {
  readonly horizontal: Direction;
  readonly vertical: Direction;
  readonly normal: Direction;
}

export interface TemperatureSlice {
  readonly columns: number;
  readonly rows: number;
  readonly widthM: number;
  readonly heightM: number;
  readonly positionM: number;
  /** Row-major raster, top row at the largest vertical coordinate. */
  readonly temperatureK: Float64Array;
}

export function sliceAxes(plane: SlicePlane): SliceAxes {
  if (plane === "xy") return { horizontal: 0, vertical: 1, normal: 2 };
  if (plane === "xz") return { horizontal: 0, vertical: 2, normal: 1 };
  if (plane === "yz") return { horizontal: 1, vertical: 2, normal: 0 };
  throw new RangeError("Unknown slice plane.");
}

function indexWithin(value: number, length: number): void {
  if (!Number.isInteger(value) || value < 0 || value >= length) {
    throw new RangeError("Slice index out of bounds.");
  }
}

export function sliceCell(
  grid: SliceGrid,
  plane: SlicePlane,
  layer: number,
  column: number,
  row: number,
): Cell {
  const { horizontal, vertical, normal } = sliceAxes(plane);
  indexWithin(layer, grid.shape[normal]);
  indexWithin(column, grid.shape[horizontal]);
  indexWithin(row, grid.shape[vertical]);
  const cell: [number, number, number] = [0, 0, 0];
  cell[horizontal] = column;
  cell[vertical] = grid.shape[vertical] - 1 - row;
  cell[normal] = layer;
  return cell;
}

/** Presentation-only indexing; never alters or interpolates the solver field. */
export function extractTemperatureSlice(
  grid: SliceGrid,
  field: Float64Array,
  plane: SlicePlane,
  layer: number,
): TemperatureSlice {
  if (!(field instanceof Float64Array) || field.length !== grid.cellCount) {
    throw new RangeError("Expected a complete Float64 temperature snapshot.");
  }
  const { horizontal, vertical, normal } = sliceAxes(plane);
  indexWithin(layer, grid.shape[normal]);
  const columns = grid.shape[horizontal];
  const rows = grid.shape[vertical];
  const temperatureK = new Float64Array(columns * rows);
  for (let row = 0; row < rows; row++) {
    for (let column = 0; column < columns; column++) {
      const cell = sliceCell(grid, plane, layer, column, row);
      const temperature = field[grid.cellIndex(...cell)]!;
      if (!Number.isFinite(temperature) || temperature <= 0) {
        throw new RangeError("Invalid temperature in snapshot.");
      }
      temperatureK[row * columns + column] = temperature;
    }
  }
  return {
    columns,
    rows,
    widthM: grid.lengthsM[horizontal],
    heightM: grid.lengthsM[vertical],
    positionM: grid.originM[normal] + (layer + 0.5) * grid.spacingM[normal],
    temperatureK,
  };
}

export function temperatureColor(
  temperatureK: number,
  lowK: number,
  highK: number,
): readonly [number, number, number] {
  if (
    !Number.isFinite(temperatureK) ||
    !Number.isFinite(lowK) ||
    !Number.isFinite(highK) ||
    highK <= lowK
  ) {
    throw new RangeError("Invalid temperature color scale.");
  }
  // Saturation is visual only, never a clamp on a physical field.
  const fraction = Math.min(1, Math.max(0, (temperatureK - lowK) / (highK - lowK)));
  const cold = [42, 91, 166] as const;
  const middle = [238, 236, 220] as const;
  const hot = [180, 51, 35] as const;
  const from = fraction <= 0.5 ? cold : middle;
  const to = fraction <= 0.5 ? middle : hot;
  const ratio = fraction <= 0.5 ? fraction * 2 : (fraction - 0.5) * 2;
  return [
    Math.round(from[0] + (to[0] - from[0]) * ratio),
    Math.round(from[1] + (to[1] - from[1]) * ratio),
    Math.round(from[2] + (to[2] - from[2]) * ratio),
  ];
}
