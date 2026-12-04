import type { ConvectionSnapshot, SealedConvectionSimulation } from "../../simulation/src/index.js";

const AXES = ["x", "y", "z"] as const;
type Axis = (typeof AXES)[number];
type Vector = readonly [number, number, number];
type Grid = SealedConvectionSimulation["grid"];

export interface VelocityPeakSample {
  readonly valueMps: number;
  readonly faceIndex: number | null;
  readonly positionM: Vector | null;
}

export interface VelocityPeakLineFit {
  readonly direction: Axis;
  readonly valueMps: number;
  readonly positionM: Vector;
  readonly offsetCells: number;
}

export interface ComponentVelocityPeak {
  readonly native: VelocityPeakSample;
  readonly lineFits: readonly VelocityPeakLineFit[];
  readonly bestLineValueMps: number;
}

function finite(value: number): number {
  if (!Number.isFinite(value)) throw new RangeError("Nonfinite velocity peak arithmetic.");
  return value === 0 ? 0 : value;
}

function inspectComponent(
  grid: Grid,
  axis: Axis,
  field: Float64Array,
): ComponentVelocityPeak {
  if (!(field instanceof Float64Array) || field.length !== grid.faceCounts[axis]) {
    throw new RangeError("Invalid velocity peak field shape.");
  }
  let maximum = 0;
  let index: number | null = null;
  for (let i = 0; i < field.length; i++) {
    const value = finite(field[i]!);
    if (value !== 0 && grid.faceInfo(axis, i).boundary === "sealed") {
      throw new RangeError("Nonzero sealed velocity in peak diagnostic.");
    }
    if (value > maximum) {
      maximum = value;
      index = i;
    }
  }
  if (index === null) {
    return Object.freeze({
      native: Object.freeze({ valueMps: 0, faceIndex: null, positionM: null }),
      lineFits: Object.freeze([]),
      bestLineValueMps: 0,
    });
  }
  const face = grid.faceInfo(axis, index);
  const position = face.centerM;
  const native = Object.freeze({ valueMps: maximum, faceIndex: index, positionM: position });
  const shape = grid.faceShapes[axis];
  const stride = [1, shape[0], shape[0] * shape[1]] as const;
  const fits: VelocityPeakLineFit[] = [];
  let best = maximum;
  for (const [direction, directionAxis] of AXES.entries()) {
    const coordinate = face.coordinates[direction]!;
    if (coordinate === 0 || coordinate === shape[direction]! - 1) continue;
    const left = finite(field[index - stride[direction]!]! - maximum);
    const right = finite(field[index + stride[direction]!]! - maximum);
    const a = finite(0.5 * left + 0.5 * right);
    const b = finite(0.5 * right - 0.5 * left);
    if (a >= 0) continue;
    const shift = finite((-0.5 * b) / a);
    if (Math.abs(shift) > 0.5) continue;
    const value = finite(maximum + 0.5 * b * shift);
    const point: [number, number, number] = [...position];
    point[direction] = finite(point[direction]! + shift * grid.spacingM[direction]!);
    fits.push(
      Object.freeze({
        direction: directionAxis,
        valueMps: value,
        positionM: Object.freeze(point),
        offsetCells: shift,
      }),
    );
    best = Math.max(best, value);
  }
  return Object.freeze({
    native,
    lineFits: Object.freeze(fits),
    bestLineValueMps: best,
  });
}

/** Native positive maxima and separate local line fits; no physical field reconstruction. */
export function diagnoseVelocityPeakSampling(
  grid: Grid,
  velocity: ConvectionSnapshot["velocity"],
): Readonly<Record<Axis, ComponentVelocityPeak>> {
  return Object.freeze({
    x: inspectComponent(grid, "x", velocity.x),
    y: inspectComponent(grid, "y", velocity.y),
    z: inspectComponent(grid, "z", velocity.z),
  });
}
