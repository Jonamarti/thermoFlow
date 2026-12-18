import type {
  FixedAperture,
  FixedApertureMacGrid,
  FixedMultiApertureMacGrid,
} from "../../mesh/src/index.js";
import {
  createFixedApertureMacOperators,
  createFixedMultiApertureMacOperators,
  type ApertureVolumeFlow,
  type MacFaceField,
  type OpeningVolumeFlow,
} from "../../physics/src/index.js";

export interface ApertureHeightBand extends ApertureVolumeFlow {
  readonly zLowM: number;
  readonly zHighM: number;
}

export interface OpeningHeightProfile extends OpeningVolumeFlow {
  readonly bands: readonly ApertureHeightBand[];
}

type OpenGrid = FixedApertureMacGrid | FixedMultiApertureMacGrid;

function checkFlow(
  actual: ApertureVolumeFlow,
  expected: ApertureVolumeFlow,
  faceCount: number,
): void {
  // Independent ordinary sums can accumulate roundoff with the number of faces.
  const tolerance = 64 * Number.EPSILON * faceCount * (expected.inflowM3S + expected.outflowM3S);
  const { inflowM3S, outflowM3S, netOutwardM3S } = actual;
  if (
    ![inflowM3S, outflowM3S, netOutwardM3S, tolerance].every(Number.isFinite) ||
    Math.abs(inflowM3S - expected.inflowM3S) > tolerance ||
    Math.abs(outflowM3S - expected.outflowM3S) > tolerance ||
    Math.abs(netOutwardM3S - expected.netOutwardM3S) > tolerance
  ) {
    throw new RangeError("Height profile does not balance aperture flux.");
  }
}

function profile(
  grid: OpenGrid,
  a: FixedAperture,
  velocity: MacFaceField,
  expected: ApertureVolumeFlow,
): OpeningHeightProfile {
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
      if ("apertures" in grid && grid.apertureForFace(axis, i)?.openingId !== a.openingId) {
        throw new Error("Height-profile owner mismatch.");
      }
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
  const flow = { inflowM3S: totalIn, outflowM3S: totalOut, netOutwardM3S: totalNet };
  checkFlow(flow, expected, a.faceCount);
  return Object.freeze({ openingId: a.openingId, ...flow, bands: Object.freeze(bands) });
}

/** Pure snapshot diagnostic: integrate actual normal face fluxes in native height bins. */
export function diagnoseFixedApertureHeightProfile(
  grid: FixedApertureMacGrid,
  velocity: MacFaceField,
): readonly ApertureHeightBand[] {
  const expected = createFixedApertureMacOperators(grid).boundaryVolumeFlow(velocity);
  return profile(grid, grid.aperture, velocity, expected).bands;
}

/** One native-height profile per fixed opening; no zero-net condition per opening. */
export function diagnoseFixedMultiApertureHeightProfiles(
  grid: FixedMultiApertureMacGrid,
  velocity: MacFaceField,
): readonly OpeningHeightProfile[] {
  const mac = createFixedMultiApertureMacOperators(grid);
  const expected = mac.boundaryVolumeFlowByOpening(velocity);
  const total = { inflowM3S: 0, outflowM3S: 0, netOutwardM3S: 0 };
  const profiles = grid.apertures.map((a, i) => {
    const flow = expected[i];
    if (flow?.openingId !== a.openingId) throw new Error("Height-profile order mismatch.");
    const result = profile(grid, a, velocity, flow);
    total.inflowM3S += result.inflowM3S;
    total.outflowM3S += result.outflowM3S;
    total.netOutwardM3S += result.netOutwardM3S;
    return result;
  });
  checkFlow(total, mac.boundaryVolumeFlow(velocity), grid.apertureFaceCount);
  return Object.freeze(profiles);
}
