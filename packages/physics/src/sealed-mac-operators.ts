import type { Axis, SealedMacGrid } from "../../mesh/src/index.js";

/** Axis-local normal face components in the sealed MAC topology. */
export interface MacFaceField {
  readonly x: Float64Array;
  readonly y: Float64Array;
  readonly z: Float64Array;
}

export interface SealedMacOperators {
  readonly grid: SealedMacGrid;
  zeroFaceField(): MacFaceField;
  /** Finite-volume divergence, e.g. 1/s for velocity in m/s. */
  divergence(field: MacFaceField): Float64Array;
  /** Normal gradient of a cell scalar, homogeneous Neumann at sealed faces. */
  gradient(scalar: Float64Array): MacFaceField;
  /** Symmetric positive semidefinite -D G with constant null space. */
  negativeLaplacian(scalar: Float64Array): Float64Array;
}

const AXES = ["x", "y", "z"] as const satisfies readonly Axis[];

function validateArray(values: Float64Array, count: number): void {
  if (!(values instanceof Float64Array) || values.length !== count) {
    throw new RangeError("Expected Float64 field of the correct length.");
  }
  for (const value of values) {
    if (!Number.isFinite(value)) throw new RangeError("Nonfinite field value.");
  }
}

function finite(value: number): number {
  if (!Number.isFinite(value)) throw new RangeError("Nonfinite MAC operator result.");
  return value === 0 ? 0 : value;
}

/** Compatible spatial operators for a single closed connected rectangular box. */
export function createSealedMacOperators(grid: SealedMacGrid): SealedMacOperators {
  function zeroFaceField(): MacFaceField {
    return Object.freeze({
      x: new Float64Array(grid.faceCounts.x),
      y: new Float64Array(grid.faceCounts.y),
      z: new Float64Array(grid.faceCounts.z),
    });
  }

  function gradient(scalar: Float64Array): MacFaceField {
    validateArray(scalar, grid.cellCount);
    const result = zeroFaceField();
    for (const [normal, axis] of AXES.entries()) {
      const distance = grid.spacingM[normal]!;
      const output = result[axis];
      for (let index = 0; index < output.length; index++) {
        const { minusCell: m, plusCell: p } = grid.faceInfo(axis, index);
        if (m === null || p === null) continue;
        output[index] = finite((scalar[p]! - scalar[m]!) / distance);
      }
    }
    return result;
  }

  function divergence(field: MacFaceField): Float64Array {
    if (
      field === null ||
      typeof field !== "object" ||
      Object.keys(field).length !== AXES.length ||
      AXES.some((axis) => !Object.hasOwn(field, axis))
    ) {
      throw new TypeError("Expected exactly x, y and z face components.");
    }
    const result = new Float64Array(grid.cellCount);
    for (const [normal, axis] of AXES.entries()) {
      const input = field[axis];
      validateArray(input, grid.faceCounts[axis]);
      const distance = grid.spacingM[normal]!;
      for (let index = 0; index < input.length; index++) {
        const { minusCell: m, plusCell: p } = grid.faceInfo(axis, index);
        const value = input[index]!;
        if (m === null || p === null) {
          if (value !== 0) throw new RangeError("Nonzero normal field at sealed boundary.");
          continue;
        }
        const fluxPerVolume = finite(value / distance);
        result[m] = finite(result[m]! + fluxPerVolume);
        result[p] = finite(result[p]! - fluxPerVolume);
      }
    }
    return result;
  }

  // Geometry is immutable. Cache only the interior cell pairs, in the original
  // face traversal order, for the lifetime of this operator (one pressure solve).
  // Lazily allocate: gradient/divergence-only callers never need this cache.
  let interiorPairs: readonly Int32Array[] | undefined;
  function collectPairs(axis: Axis): Int32Array {
    const pairs = new Int32Array(2 * grid.faceCounts[axis]);
    let length = 0;
    for (let i = 0; i < grid.faceCounts[axis]; i++) {
      const { minusCell: m, plusCell: p } = grid.faceInfo(axis, i);
      if (m === null || p === null) continue;
      pairs[length++] = m;
      pairs[length++] = p;
    }
    return pairs.subarray(0, length);
  }

  function negativeLaplacian(scalar: Float64Array): Float64Array {
    validateArray(scalar, grid.cellCount);
    interiorPairs ??= AXES.map(collectPairs);
    const topology = interiorPairs;
    const result = new Float64Array(grid.cellCount);
    for (const [normal, pairs] of topology.entries()) {
      const distance = grid.spacingM[normal]!;
      for (let i = 0; i < pairs.length; i += 2) {
        const m = pairs[i]!;
        const p = pairs[i + 1]!;
        // Preserve the two divisions and each addition from D(G(scalar)).
        const normalGradient = finite((scalar[p]! - scalar[m]!) / distance);
        const fluxPerVolume = finite(normalGradient / distance);
        result[m] = finite(result[m]! + fluxPerVolume);
        result[p] = finite(result[p]! - fluxPerVolume);
      }
    }
    for (let i = 0; i < result.length; i++) result[i] = finite(-result[i]!);
    return result;
  }

  return Object.freeze({ grid, zeroFaceField, gradient, divergence, negativeLaplacian });
}
