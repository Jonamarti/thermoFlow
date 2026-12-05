import type { FixedApertureConvectionSimulation, FixedApertureConvectionSnapshot } from "../../simulation/src/index.js";

type Grid = FixedApertureConvectionSimulation["grid"];
type Fields = Pick<FixedApertureConvectionSnapshot, "temperatureK" | "velocity">;
type Axis = "x" | "y" | "z";
const AXES = ["x", "y", "z"] as const;
const DIRECTIONS = [0, 1, 2] as const;
type Shape = readonly [number, number, number];

export interface ApertureObservation {
  readonly shape: Shape;
  readonly temperatureK: Float64Array;
  readonly velocity: Readonly<Record<Axis, Float64Array>>;
  readonly weights: Readonly<Record<Axis, Float64Array>>;
}

function cells(shape: Shape): number {
  return shape[0] * shape[1] * shape[2];
}

function coordinates(i: number, shape: Shape): [number, number, number] {
  return [
    i % shape[0],
    Math.floor(i / shape[0]) % shape[1],
    Math.floor(i / (shape[0] * shape[1])),
  ];
}

function requireCase(condition: boolean, message: string): void {
  if (!condition) throw new RangeError("Aperture observation: " + message);
}

/** Nested volume means and coincident-plane face area means. No interpolated peaks. */
export function restrictApertureObservation(
  grid: Grid,
  field: Fields,
  factor: number,
): ApertureObservation {
  requireCase(
    Number.isSafeInteger(factor) &&
      factor >= 1 &&
      grid.shape.every((n) => n % factor === 0),
    "Non-nested support.",
  );
  requireCase(
    field.temperatureK.length === grid.cellCount &&
      AXES.every((axis) => field.velocity[axis].length === grid.faceCounts[axis]),
    "Field shape.",
  );
  const shape: Shape = [
    grid.shape[0] / factor,
    grid.shape[1] / factor,
    grid.shape[2] / factor,
  ];
  const temperatureK = new Float64Array(cells(shape));
  for (let i = 0; i < temperatureK.length; i++) {
    const [x, y, z] = coordinates(i, shape);
    let sum = 0;
    for (let k = 0; k < factor; k++) {
      for (let j = 0; j < factor; j++) {
        for (let l = 0; l < factor; l++) {
          const index = grid.cellIndex(x * factor + l, y * factor + j, z * factor + k);
          sum += field.temperatureK[index]!;
        }
      }
    }
    temperatureK[i] = sum / factor ** 3;
    requireCase(Number.isFinite(temperatureK[i]), "Nonfinite temperature mean.");
  }
  const velocity = { x: new Float64Array(0), y: new Float64Array(0), z: new Float64Array(0) };
  const weights = { x: new Float64Array(0), y: new Float64Array(0), z: new Float64Array(0) };
  for (const normal of DIRECTIONS) {
    const axis = AXES[normal];
    const faceShape: [number, number, number] = [...shape];
    faceShape[normal]++;
    const count = cells(faceShape);
    const values = new Float64Array(count);
    const weight = new Float64Array(count);
    const t0 = DIRECTIONS[(normal + 1) % 3]!;
    const t1 = DIRECTIONS[(normal + 2) % 3]!;
    for (let i = 0; i < count; i++) {
      const c = coordinates(i, faceShape);
      const fine: [number, number, number] = [c[0] * factor, c[1] * factor, c[2] * factor];
      let sum = 0;
      let boundary: string | null = null;
      for (let a = 0; a < factor; a++) {
        for (let b = 0; b < factor; b++) {
          fine[t0] = c[t0] * factor + a;
          fine[t1] = c[t1] * factor + b;
          const index = grid.faceIndex(axis, ...fine);
          const kind = grid.faceInfo(axis, index).boundary;
          requireCase(boundary === null || boundary === kind, "Mixed coarse aperture mask.");
          boundary = kind;
          sum += field.velocity[axis][index]!;
        }
      }
      values[i] = sum / factor ** 2;
      weight[i] = boundary === "solid" ? 0 : boundary === "aperture" ? 0.5 : 1;
      requireCase(Number.isFinite(values[i]), "Nonfinite velocity mean.");
    }
    velocity[axis] = values;
    weights[axis] = weight;
  }
  return Object.freeze({ shape, temperatureK, velocity: Object.freeze(velocity), weights: Object.freeze(weights) });
}

export interface ApertureFieldDifference {
  readonly temperatureRmsK: number;
  readonly velocityRmsMps: number;
}

export function compareApertureObservations(
  a: ApertureObservation,
  b: ApertureObservation,
): ApertureFieldDifference {
  requireCase(a.shape.every((n, i) => n === b.shape[i]), "Different supports.");
  let temperature = 0;
  let velocity = 0;
  let volume = 0;
  for (let i = 0; i < a.temperatureK.length; i++) {
    temperature += (a.temperatureK[i]! - b.temperatureK[i]!) ** 2;
  }
  for (const axis of AXES) {
    for (let i = 0; i < a.velocity[axis].length; i++) {
      const weight = a.weights[axis][i]!;
      requireCase(weight === b.weights[axis][i], "Different active masks.");
      velocity += weight * (a.velocity[axis][i]! - b.velocity[axis][i]!) ** 2;
      volume += weight;
    }
  }
  const temperatureRmsK = Math.sqrt(temperature / a.temperatureK.length);
  const velocityRmsMps = Math.sqrt(velocity / volume);
  requireCase(
    Number.isFinite(temperatureRmsK) && Number.isFinite(velocityRmsMps),
    "Nonfinite difference.",
  );
  return Object.freeze({ temperatureRmsK, velocityRmsMps });
}
