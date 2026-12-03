import type { SealedMacGrid, Vector3 } from "../../../packages/mesh/src/index.js";
import type { MacFaceField } from "../../../packages/physics/src/index.js";
import { DISPLAY_REST_MPS } from "./flow-slice.js";

type Direction = 0 | 1 | 2;
type Bracket = readonly [number, number, number];
const DIRECTIONS = [0, 1, 2] as const;
const AXES = ["x", "y", "z"] as const;
const MAX_TRACERS = 128;
const MAX_SUBSTEPS = 256;

export interface TracerVelocityFrame {
  readonly grid: SealedMacGrid;
  readonly elapsedS: number;
  /** Upper bound on the magnitude of the interpolated velocity. */
  readonly speedBoundMps: number;
  /** Room-local metres, null outside the closed rectangular volume. */
  sample(positionM: Vector3): Vector3 | null;
}

function finitePosition(p: Vector3): void {
  if (p.length !== 3 || !p.every(Number.isFinite)) {
    throw new RangeError("Invalid tracer coordinate.");
  }
}

function inside(grid: SealedMacGrid, p: Vector3): boolean {
  return DIRECTIONS.every((a) => p[a] >= 0 && p[a] <= grid.lengthsM[a]);
}

function interior(grid: SealedMacGrid, p: Vector3): boolean {
  return DIRECTIONS.every((a) => p[a] > 0 && p[a] < grid.lengthsM[a]);
}

function bracket(position: number, spacing: number, count: number, centered: boolean): Bracket {
  // Restrict only the lattice index ratio against endpoint roundoff, not the position.
  const x = Math.min(count, Math.max(0, position / spacing));
  if (centered) {
    if (x <= 0.5) return [-1, 0, 2 * x];
    if (x >= count - 0.5) return [count - 1, count, 2 * (x - count + 0.5)];
    const p = x - 0.5;
    const low = Math.floor(p);
    return [low, low + 1, p - low];
  }
  const low = Math.min(count - 1, Math.floor(x));
  return [low, low + 1, x - low];
}

function interpolateComponent(
  grid: SealedMacGrid,
  field: MacFaceField,
  a: Direction,
  p: Vector3,
): number {
  const axis = AXES[a];
  const bx = bracket(p[0], grid.spacingM[0], grid.shape[0], a !== 0);
  const by = bracket(p[1], grid.spacingM[1], grid.shape[1], a !== 1);
  const bz = bracket(p[2], grid.spacingM[2], grid.shape[2], a !== 2);
  const shape = grid.faceShapes[axis];
  let result = 0;
  for (const k of [0, 1] as const) {
    for (const j of [0, 1] as const) {
      for (const i of [0, 1] as const) {
        const x = bx[i];
        const y = by[j];
        const z = bz[k];
        // The extra tangential nodes at the sealed walls are exactly zero.
        if (x < 0 || y < 0 || z < 0 || x >= shape[0] || y >= shape[1] || z >= shape[2]) {
          continue;
        }
        const weight =
          (i === 0 ? 1 - bx[2] : bx[2]) *
          (j === 0 ? 1 - by[2] : by[2]) *
          (k === 0 ? 1 - bz[2] : bz[2]);
        result += weight * field[axis][grid.faceIndex(axis, x, y, z)]!;
      }
    }
  }
  if (!Number.isFinite(result)) throw new RangeError("Invalid interpolated tracer velocity.");
  return result === 0 ? 0 : result;
}

/** Owns the accepted velocity samples; never modifies an accepted solver snapshot. */
export function createTracerVelocityFrame(
  grid: SealedMacGrid,
  velocity: MacFaceField,
  elapsedS: number,
): TracerVelocityFrame {
  if (!Number.isFinite(elapsedS) || elapsedS < 0) throw new RangeError("Invalid tracer time.");
  const maxima: [number, number, number] = [0, 0, 0];
  function copy(a: Direction): Float64Array {
    const axis = AXES[a];
    const input = velocity[axis];
    if (!(input instanceof Float64Array) || input.length !== grid.faceCounts[axis]) {
      throw new RangeError("Invalid tracer velocity field.");
    }
    const owned = new Float64Array(input);
    const shape = grid.faceShapes[axis];
    const stride = a === 0 ? 1 : a === 1 ? shape[0] : shape[0] * shape[1];
    for (let i = 0; i < owned.length; i++) {
      const value = owned[i]!;
      const normalIndex = Math.floor(i / stride) % shape[a];
      if (
        !Number.isFinite(value) ||
        ((normalIndex === 0 || normalIndex === shape[a] - 1) && value !== 0)
      ) {
        throw new RangeError("Invalid sealed tracer velocity.");
      }
      maxima[a] = Math.max(maxima[a], Math.abs(value));
    }
    return owned;
  }
  const field = { x: copy(0), y: copy(1), z: copy(2) };
  const speedBoundMps = Math.hypot(...maxima);
  if (!Number.isFinite(speedBoundMps)) throw new RangeError("Invalid tracer speed bound.");
  return Object.freeze({
    grid,
    elapsedS,
    speedBoundMps,
    sample(positionM: Vector3): Vector3 | null {
      finitePosition(positionM);
      if (!inside(grid, positionM)) return null;
      if (!interior(grid, positionM)) return [0, 0, 0];
      return [
        interpolateComponent(grid, field, 0, positionM),
        interpolateComponent(grid, field, 1, positionM),
        interpolateComponent(grid, field, 2, positionM),
      ];
    },
  });
}

export function seedTracers(grid: SealedMacGrid): readonly Vector3[] {
  const seeds: Vector3[] = [];
  for (let k = 0; k < 3; k++) {
    for (let j = 0; j < 3; j++) {
      for (let i = 0; i < 4; i++) {
        seeds.push([
          ((i + 0.5) / 4) * grid.lengthsM[0],
          ((j + 0.5) / 3) * grid.lengthsM[1],
          ((k + 0.5) / 3) * grid.lengthsM[2],
        ]);
      }
    }
  }
  return seeds;
}

function velocityAt(
  previous: TracerVelocityFrame,
  next: TracerVelocityFrame,
  p: Vector3,
  fraction: number,
): Vector3 {
  const a = previous.sample(p);
  const b = next.sample(p);
  if (!a || !b) throw new RangeError("Tracer left the sealed volume.");
  const blend = (i: Direction) => (1 - fraction) * a[i] + fraction * b[i];
  const u: Vector3 = [blend(0), blend(1), blend(2)];
  const speed = Math.hypot(...u);
  if (!Number.isFinite(speed)) throw new RangeError("Invalid tracer speed.");
  return speed <= DISPLAY_REST_MPS ? [0, 0, 0] : u;
}

function offset(p: Vector3, u: Vector3, dt: number): Vector3 {
  return [p[0] + dt * u[0], p[1] + dt * u[1], p[2] + dt * u[2]];
}

/** Approximate display pathlines through two consecutive observed physical snapshots. */
export function advanceTracers(
  previous: TracerVelocityFrame,
  next: TracerVelocityFrame,
  positions: readonly Vector3[],
): readonly Vector3[] {
  if (previous.grid !== next.grid) throw new RangeError("Tracer grid changed.");
  const grid = previous.grid;
  const dt = next.elapsedS - previous.elapsedS;
  if (!Number.isFinite(dt) || dt <= 0) throw new RangeError("Invalid tracer time interval.");
  if (positions.length > MAX_TRACERS) throw new RangeError("Tracer count exceeds budget.");
  const bound = Math.max(previous.speedBoundMps, next.speedBoundMps);
  const maxDt = Math.min(1 / 32, (0.2 * Math.min(...grid.spacingM)) / bound);
  const steps = Math.ceil(dt / maxDt);
  if (!Number.isSafeInteger(steps) || steps < 1 || steps > MAX_SUBSTEPS) {
    throw new RangeError("Tracer substeps exceed budget.");
  }
  const h = dt / steps;
  return positions.map((seed) => {
    finitePosition(seed);
    if (!interior(grid, seed)) throw new RangeError("Tracer must start inside the room.");
    let p: Vector3 = [seed[0], seed[1], seed[2]];
    for (let i = 0; i < steps; i++) {
      const u = velocityAt(previous, next, p, i / steps);
      const mid = offset(p, u, h / 2);
      if (!interior(grid, mid)) throw new RangeError("Tracer midpoint left the interior.");
      const v = velocityAt(previous, next, mid, (i + 0.5) / steps);
      p = offset(p, v, h);
      if (!interior(grid, p)) throw new RangeError("Tracer left the interior.");
    }
    return p;
  });
}
