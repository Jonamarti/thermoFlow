import type {
  Axis,
  FixedApertureMacGrid,
  FixedMultiApertureMacGrid,
} from "../../mesh/src/index.js";
import type { MacFaceField } from "./sealed-mac-operators.js";

const AXES = ["x", "y", "z"] as const satisfies readonly Axis[];

export interface ApertureVolumeFlow {
  /** Nonnegative gross volume rates. The net rate is independently accumulated. */
  readonly inflowM3S: number;
  readonly outflowM3S: number;
  readonly netOutwardM3S: number;
}

export type OpenMacGrid = FixedApertureMacGrid | FixedMultiApertureMacGrid;

export interface MixedApertureMacOperators<Grid extends OpenMacGrid> {
  readonly grid: Grid;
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

export type FixedApertureMacOperators = MixedApertureMacOperators<FixedApertureMacGrid>;

export interface OpeningVolumeFlow extends ApertureVolumeFlow {
  readonly openingId: string;
}

export interface FixedMultiApertureMacOperators
  extends MixedApertureMacOperators<FixedMultiApertureMacGrid> {
  /** Canonical opening order. Individual net rates need not vanish. */
  boundaryVolumeFlowByOpening(field: MacFaceField): readonly OpeningVolumeFlow[];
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

/** Common homogeneous reservoir operators for the two validated topologies. */
function createMixedApertureMacOperators<Grid extends OpenMacGrid>(grid: Grid) {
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

  function faceGradient(
    scalar: Float64Array,
    face: ReturnType<OpenMacGrid["faceInfo"]>,
    distance: number,
  ): number {
    const { minusCell: m, plusCell: p, boundary } = face;
    if (boundary === "aperture") {
      return finite((m === null ? scalar[p!]! : -scalar[m]!) / (distance / 2));
    }
    return finite((scalar[p!]! - scalar[m!]!) / distance);
  }

  function accumulateDivergence(
    result: Float64Array,
    face: ReturnType<OpenMacGrid["faceInfo"]>,
    value: number,
    distance: number,
  ): void {
    const { minusCell: m, plusCell: p } = face;
    const fluxPerVolume = finite(value / distance);
    if (m !== null) result[m] = finite(result[m]! + fluxPerVolume);
    if (p !== null) result[p] = finite(result[p]! - fluxPerVolume);
  }

  function gradient(scalar: Float64Array): MacFaceField {
    validateArray(scalar, grid.cellCount);
    const result = zeroFaceField();
    for (const [normal, axis] of AXES.entries()) {
      const distance = grid.spacingM[normal]!;
      const output = result[axis];
      for (let index = 0; index < output.length; index++) {
        const face = grid.faceInfo(axis, index);
        if (face.boundary === "solid") continue;
        output[index] = faceGradient(scalar, face, distance);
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
        const face = grid.faceInfo(axis, index);
        const value = input[index]!;
        if (face.boundary === "solid") {
          if (value !== 0) throw new RangeError("Nonzero normal field at solid boundary.");
          continue;
        }
        accumulateDivergence(result, face, value, distance);
      }
    }
    return result;
  }

  function negativeLaplacian(scalar: Float64Array): Float64Array {
    // Fuse -D(Gq), preserving both divisions and the original face summation order.
    // No intermediate face field is required. Final projection still checks D and G.
    validateArray(scalar, grid.cellCount);
    const result = new Float64Array(grid.cellCount);
    for (const [normal, axis] of AXES.entries()) {
      const distance = grid.spacingM[normal]!;
      for (let index = 0; index < grid.faceCounts[axis]; index++) {
        const face = grid.faceInfo(axis, index);
        if (face.boundary === "solid") continue;
        accumulateDivergence(result, face, faceGradient(scalar, face, distance), distance);
      }
    }
    for (let i = 0; i < result.length; i++) result[i] = finite(-result[i]!);
    return result;
  }

  function faceDualVolumeM3(axis: Axis, index: number): number {
    const { boundary } = grid.faceInfo(axis, index);
    if (boundary === "solid") return 0;
    return boundary === "aperture" ? grid.cellVolumeM3 / 2 : grid.cellVolumeM3;
  }

  function boundaryVolumeFlow(
    field: MacFaceField,
    onAperture?: (axis: Axis, index: number, outward: number) => void,
  ): ApertureVolumeFlow {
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
        onAperture?.(axis, index, outward);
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

/** Compatible mixed-boundary spatial operators; not a pressure solve or time advance. */
export function createFixedApertureMacOperators(
  grid: FixedApertureMacGrid,
): FixedApertureMacOperators {
  if (!grid.aperture || grid.aperture.faceCount < 1) {
    throw new RangeError("Expected a validated fixed-aperture grid.");
  }
  return createMixedApertureMacOperators(grid);
}

/** Same homogeneous exterior pressure condition on every open face. */
export function createFixedMultiApertureMacOperators(
  grid: FixedMultiApertureMacGrid,
): FixedMultiApertureMacOperators {
  if (!grid.apertures || grid.apertures.length === 0 || grid.apertureFaceCount < 1) {
    throw new RangeError("Expected a validated fixed multi-aperture grid.");
  }
  const base = createMixedApertureMacOperators(grid);
  function boundaryVolumeFlowByOpening(field: MacFaceField): readonly OpeningVolumeFlow[] {
    const totals = new Map(
      grid.apertures.map((a) => [
        a.openingId,
        { inflow: 0, outflow: 0, net: 0, inCorrection: 0, outCorrection: 0, netCorrection: 0 },
      ]),
    );
    base.boundaryVolumeFlow(field, (axis, index, outward) => {
      const owner = grid.apertureForFace(axis, index);
      const total = owner === null ? undefined : totals.get(owner.openingId);
      if (total === undefined) throw new Error("Missing aperture flow owner.");
      [total.net, total.netCorrection] = sumAdd(total.net, total.netCorrection, outward);
      if (outward < 0) {
        [total.inflow, total.inCorrection] = sumAdd(total.inflow, total.inCorrection, -outward);
      } else {
        [total.outflow, total.outCorrection] = sumAdd(total.outflow, total.outCorrection, outward);
      }
    });
    return Object.freeze(
      grid.apertures.map(({ openingId }) => {
        const total = totals.get(openingId)!;
        return Object.freeze({
          openingId,
          inflowM3S: total.inflow,
          outflowM3S: total.outflow,
          netOutwardM3S: total.net,
        });
      }),
    );
  }
  return Object.freeze({ ...base, boundaryVolumeFlowByOpening });
}
