import type { SealedMacGrid } from "../../../packages/mesh/src/index.js";
import type { MacFaceField } from "../../../packages/physics/src/index.js";
import { DISPLAY_REST_MPS } from "./flow-slice.js";
import { sliceAxes, type SlicePlane } from "./thermal-slice.js";

type Point = readonly [number, number];
type Bracket = readonly [number, number, number];
const AXES = ["x", "y", "z"] as const;

export interface SliceVelocitySampler {
  readonly widthM: number;
  readonly heightM: number;
  readonly stepM: number;
  /** Positive local physical axes; null outside the closed rectangular plane. */
  sample(xM: number, yM: number): Point | null;
}

function bracket(position: number, spacing: number, count: number, centered: boolean): Bracket {
  const x = position / spacing;
  if (centered) {
    const p = x - 0.5;
    if (p < 0) return [-1, 0, 2 * x];
    if (p >= count - 1) return [count - 1, count, 2 * (p - count + 1)];
    const low = Math.floor(p);
    return [low, low + 1, p - low];
  }
  const low = Math.min(count - 1, Math.floor(x));
  return [low, low + 1, x - low];
}

function bilinear(read: (i: number, j: number) => number, x: Bracket, y: Bracket): number {
  const blend = (a: number, b: number, t: number) => (1 - t) * a + t * b;
  const low = blend(read(x[0], y[0]), read(x[1], y[0]), x[2]);
  const high = blend(read(x[0], y[1]), read(x[1], y[1]), x[2]);
  const result = blend(low, high, y[2]);
  if (!Number.isFinite(result)) throw new RangeError("Invalid interpolated velocity.");
  return result === 0 ? 0 : result;
}

/** Owned slice samples from native MAC faces; no extrapolation or solver mutation. */
export function createSliceVelocitySampler(
  grid: SealedMacGrid,
  field: MacFaceField,
  plane: SlicePlane,
  layer: number,
): SliceVelocitySampler {
  const a = sliceAxes(plane);
  if (!Number.isInteger(layer) || layer < 0 || layer >= grid.shape[a.normal]) {
    throw new RangeError("Invalid streamline layer.");
  }
  const nx = grid.shape[a.horizontal];
  const ny = grid.shape[a.vertical];
  const dx = grid.spacingM[a.horizontal];
  const dy = grid.spacingM[a.vertical];
  const widthM = grid.lengthsM[a.horizontal];
  const heightM = grid.lengthsM[a.vertical];
  function extract(horizontal: boolean): Float64Array {
    const axis = AXES[horizontal ? a.horizontal : a.vertical];
    const input = field[axis];
    if (!(input instanceof Float64Array) || input.length !== grid.faceCounts[axis]) {
      throw new RangeError("Invalid streamline velocity field.");
    }
    const columns = nx + (horizontal ? 1 : 0);
    const rows = ny + (horizontal ? 0 : 1);
    const output = new Float64Array(columns * rows);
    const ijk: [number, number, number] = [0, 0, 0];
    ijk[a.normal] = layer;
    for (let j = 0; j < rows; j++) {
      ijk[a.vertical] = j;
      for (let i = 0; i < columns; i++) {
        ijk[a.horizontal] = i;
        const value = input[grid.faceIndex(axis, ...ijk)]!;
        const wallNormal = horizontal ? i === 0 || i === nx : j === 0 || j === ny;
        if (!Number.isFinite(value) || (wallNormal && value !== 0)) {
          throw new RangeError("Invalid sealed slice velocity.");
        }
        output[i + columns * j] = value;
      }
    }
    return output;
  }
  const u = extract(true);
  const v = extract(false);
  return Object.freeze({
    widthM,
    heightM,
    stepM: 0.18 * Math.min(dx, dy),
    sample(xM: number, yM: number): Point | null {
      if (!Number.isFinite(xM) || !Number.isFinite(yM)) {
        throw new RangeError("Invalid streamline coordinate.");
      }
      if (xM < 0 || xM > widthM || yM < 0 || yM > heightM) return null;
      if (xM === 0 || xM === widthM || yM === 0 || yM === heightM) return [0, 0];
      const xFace = bracket(xM, dx, nx, false);
      const yFace = bracket(yM, dy, ny, false);
      const xCenter = bracket(xM, dx, nx, true);
      const yCenter = bracket(yM, dy, ny, true);
      return [
        bilinear((i, j) => (j < 0 || j >= ny ? 0 : u[i + (nx + 1) * j]!), xFace, yCenter),
        bilinear((i, j) => (i < 0 || i >= nx ? 0 : v[i + nx * j]!), xCenter, yFace),
      ];
    },
  });
}

function direction(sampler: SliceVelocitySampler, point: Point): Point | null {
  const velocity = sampler.sample(...point);
  if (!velocity) return null;
  const magnitude = Math.hypot(...velocity);
  if (!Number.isFinite(magnitude)) throw new RangeError("Invalid streamline speed.");
  if (magnitude <= DISPLAY_REST_MPS) return null;
  return [velocity[0] / magnitude, velocity[1] / magnitude];
}

function offset(point: Point, unit: Point, distance: number): Point {
  return [point[0] + unit[0] * distance, point[1] + unit[1] * distance];
}

function trace(sampler: SliceVelocitySampler, seed: Point, sign: -1 | 1): Point[] {
  const points: Point[] = [];
  let point = seed;
  const step = sampler.stepM * sign;
  for (let i = 0; i < 80; i++) {
    const start = direction(sampler, point);
    if (!start) break;
    const middle = direction(sampler, offset(point, start, step / 2));
    if (!middle) break;
    const next = offset(point, middle, step);
    if (!sampler.sample(...next)) break;
    if (next[0] === point[0] && next[1] === point[1]) break;
    points.push(next);
    if (i >= 7 && Math.hypot(next[0] - seed[0], next[1] - seed[1]) <= sampler.stepM * 0.6) {
      break;
    }
    point = next;
  }
  return points;
}

/** Frozen, projected field: normalized arc length, not integration in physical time. */
export function sliceStreamlines(sampler: SliceVelocitySampler): readonly (readonly Point[])[] {
  const curves: Point[][] = [];
  for (let j = 0; j < 3; j++) {
    for (let i = 0; i < 4; i++) {
      const seed: Point = [((i + 0.5) * sampler.widthM) / 4, ((j + 0.5) * sampler.heightM) / 3];
      const forward = trace(sampler, seed, 1);
      const backward = trace(sampler, seed, -1);
      if (forward.length + backward.length > 0) {
        curves.push([...backward.reverse(), seed, ...forward]);
      }
    }
  }
  return curves;
}
