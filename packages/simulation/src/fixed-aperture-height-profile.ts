import type { FixedApertureMacGrid } from "../../mesh/src/index.js";
import {
  createFixedApertureMacOperators,
  type ApertureVolumeFlow,
  type MacFaceField,
} from "../../physics/src/index.js";

export interface ApertureHeightBand extends ApertureVolumeFlow {
  readonly zLowM: number;
  readonly zHighM: number;
}

/** Pure snapshot diagnostic: integrate actual normal face fluxes in native height bins. */
export function diagnoseFixedApertureHeightProfile(
  grid: FixedApertureMacGrid,
  velocity: MacFaceField,
): readonly ApertureHeightBand[] {
  const expected = createFixedApertureMacOperators(grid).boundaryVolumeFlow(velocity);
  const a = grid.aperture;
  const axis = a.axis;
  const bands: ApertureHeightBand[] = [];
  let totalIn = 0;
  let totalOut = 0;
  let totalNet = 0;
  for (let k = a.zStartIndex; k < a.zEndIndex; k++) {
    let inflowM3S = 0;
    let outflowM3S = 0;
    let netOutwardM3S = 0;
    for (let j = a.tangentStartIndex; j < a.tangentEndIndex; j++) {
      const i =
        axis === "x"
          ? grid.faceIndex(axis, a.facePlaneIndex, j, k)
          : grid.faceIndex(axis, j, a.facePlaneIndex, k);
      const face = grid.faceInfo(axis, i);
      if (face.boundary !== "aperture") throw new Error("Height-profile mask mismatch.");
      const outward = a.outwardSign * face.areaM2 * velocity[axis][i]!;
      inflowM3S += Math.max(0, -outward);
      outflowM3S += Math.max(0, outward);
      netOutwardM3S += outward;
    }
    totalIn += inflowM3S;
    totalOut += outflowM3S;
    totalNet += netOutwardM3S;
    bands.push(
      Object.freeze({
        zLowM: grid.originM[2] + k * grid.spacingM[2],
        zHighM: grid.originM[2] + (k + 1) * grid.spacingM[2],
        inflowM3S,
        outflowM3S,
        netOutwardM3S,
      }),
    );
  }
  // Independent ordinary sums can accumulate roundoff with the number of faces.
  const tolerance =
    64 * Number.EPSILON * a.faceCount * (expected.inflowM3S + expected.outflowM3S);
  if (
    ![totalIn, totalOut, totalNet, tolerance].every(Number.isFinite) ||
    Math.abs(totalIn - expected.inflowM3S) > tolerance ||
    Math.abs(totalOut - expected.outflowM3S) > tolerance ||
    Math.abs(totalNet - expected.netOutwardM3S) > tolerance
  ) {
    throw new RangeError("Height profile does not balance aperture flux.");
  }
  return Object.freeze(bands);
}
