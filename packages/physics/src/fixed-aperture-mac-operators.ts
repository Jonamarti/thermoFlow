import type { Axis, FixedApertureMacGrid } from "../../mesh/src/index.js";
import type { MacFaceField } from "./sealed-mac-operators.js";

const AXES = ["x", "y", "z"] as const satisfies readonly Axis[];

export interface ApertureVolumeFlow {
  /** Nonnegative gross volume rates. The net rate is independently accumulated. */
  readonly inflowM3S: number;
  readonly outflowM3S: number;
  readonly netOutwardM3S: number;
}

export interface FixedApertureMacOperators {
  readonly grid: FixedApertureMacGrid;
  zeroFaceField(): MacFaceField;
  /** Finite-volume divergence, including the signed exterior aperture flux. */
  divergence(field: MacFaceField): Float64Array;
  /** Homogeneous reservoir Dirichlet at the aperture, Neumann on solid walls. */
  gradient(scalar: Float64Array): MacFaceField;
  /** Symmetric positive definite -D G; there is no constant null space. */
  negativeLaplacian(scalar: Float64Array): Float64Array;
  /** Full interior, half aperture, zero constrained-solid volume in the face norm. */
  faceDualVolumeM3(axis: Axis, index: number): number;
  boundaryVolumeFlow(field: MacFaceField): ApertureVolumeFlow;
}

function finite(value: number): number {
  if (!Number.isFinite(value)) throw new RangeError("Nonfinite aperture MAC result.");
  return value === 0 ? 0 : value;
}

function validateArray(values: Float64Array, count: number): void {
  if (!(values instanceof Float64Array) || values.length !== count) {
    throw new RangeError("Expected Float64 field of the correct length.");
  }
  for (const value of values) {
    if (!Number.isFinite(value)) throw new RangeError("Nonfinite field value.");
  }
}

function sumAdd(sum: number, correction: number, value: number): [number, number] {
  const term = finite(value - correction);
  const updated = finite(sum + term);
  return [updated, finite(updated - sum - term)];
}

/** Compatible mixed-boundary spatial operators; not a pressure solve or time advance. */
export function createFixedApertureMacOperators(
  grid: FixedApertureMacGrid,
): FixedApertureMacOperators {
  if (!grid.aperture || grid.aperture.faceCount < 1) {
    throw new RangeError("Expected a validated fixed-aperture grid.");
  }

  function zeroFaceField(): MacFaceField {
    return Object.freeze({
      x: new Float64Array(grid.faceCounts.x),
      y: new Float64Array(grid.faceCounts.y),
      z: new Float64Array(grid.faceCounts.z),
    });
  }

  function validateField(field: MacFaceField): void {
    if (
      field === null ||
      typeof field !== "object" ||
      Object.keys(field).length !== AXES.length ||
      AXES.some((axis) => !Object.hasOwn(field, axis))
    ) {
      throw new TypeError("Expected exactly x, y and z face components.");
    }
    for (const axis of AXES) validateArray(field[axis], grid.faceCounts[axis]);
  }

  function gradient(scalar: Float64Array): MacFaceField {
    validateArray(scalar, grid.cellCount);
    const result = zeroFaceField();
    for (const [normal, axis] of AXES.entries()) {
      const distance = grid.spacingM[normal]!;
      const output = result[axis];
      for (let index = 0; index < output.length; index++) {
        const { minusCell: m, plusCell: p, boundary } = grid.faceInfo(axis, index);
        if (boundary === "solid") continue;
        if (boundary === "aperture") {
          // Positive-axis gradient to the zero reservoir at half-cell distance.
          output[index] = finite((m === null ? scalar[p!]! : -scalar[m]!) / (distance / 2));
        } else {
          output[index] = finite((scalar[p!]! - scalar[m!]!) / distance);
        }
      }
    }
    return result;
  }

  function divergence(field: MacFaceField): Float64Array {
    validateField(field);
    const result = new Float64Array(grid.cellCount);
    for (const [normal, axis] of AXES.entries()) {
      const distance = grid.spacingM[normal]!;
      const input = field[axis];
      for (let index = 0; index < input.length; index++) {
        const { minusCell: m, plusCell: p, boundary } = grid.faceInfo(axis, index);
        const value = input[index]!;
        if (boundary === "solid") {
          if (value !== 0) throw new RangeError("Nonzero normal field at solid boundary.");
          continue;
        }
        const fluxPerVolume = finite(value / distance);
        if (m !== null) result[m] = finite(result[m]! + fluxPerVolume);
        if (p !== null) result[p] = finite(result[p]! - fluxPerVolume);
      }
    }
    return result;
  }

  function negativeLaplacian(scalar: Float64Array): Float64Array {
    // Reference composition: two full topology traversals, with no second stencil.
    const result = divergence(gradient(scalar));
    for (let i = 0; i < result.length; i++) result[i] = finite(-result[i]!);
    return result;
  }

  function faceDualVolumeM3(axis: Axis, index: number): number {
    const { boundary } = grid.faceInfo(axis, index);
    if (boundary === "solid") return 0;
    return boundary === "aperture" ? grid.cellVolumeM3 / 2 : grid.cellVolumeM3;
  }

  function boundaryVolumeFlow(field: MacFaceField): ApertureVolumeFlow {
    validateField(field);
    let inflowM3S = 0;
    let outflowM3S = 0;
    let netOutwardM3S = 0;
    let inCorrection = 0;
    let outCorrection = 0;
    let netCorrection = 0;
    for (const axis of AXES) {
      const input = field[axis];
      for (let index = 0; index < input.length; index++) {
        const { boundary, minusCell, areaM2 } = grid.faceInfo(axis, index);
        const value = input[index]!;
        if (boundary === "solid" && value !== 0) {
          throw new RangeError("Nonzero normal field at solid boundary.");
        }
        if (boundary !== "aperture") continue;
        const outward = finite((minusCell === null ? -value : value) * areaM2);
        [netOutwardM3S, netCorrection] = sumAdd(netOutwardM3S, netCorrection, outward);
        if (outward < 0) {
          [inflowM3S, inCorrection] = sumAdd(inflowM3S, inCorrection, -outward);
        } else {
          [outflowM3S, outCorrection] = sumAdd(outflowM3S, outCorrection, outward);
        }
      }
    }
    return Object.freeze({ inflowM3S, outflowM3S, netOutwardM3S });
  }

  return Object.freeze({
    grid,
    zeroFaceField,
    divergence,
    gradient,
    negativeLaplacian,
    faceDualVolumeM3,
    boundaryVolumeFlow,
  });
}
