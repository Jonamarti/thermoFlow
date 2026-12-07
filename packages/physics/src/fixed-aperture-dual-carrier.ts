import type {
  Axis,
  FixedApertureMacGrid,
  FixedMultiApertureMacGrid,
} from "../../mesh/src/index.js";
import {
  createFixedApertureMacOperators,
  createFixedMultiApertureMacOperators,
  type MixedApertureMacOperators,
  type OpenMacGrid,
} from "./fixed-aperture-mac-operators.js";
import type { MacFaceField } from "./sealed-mac-operators.js";

const AXES = ["x", "y", "z"] as const;
const DIRECTIONS = [0, 1, 2] as const;
const SIDES = [-1, 1] as const;

export type DualInterfaceKind = "internal" | "constraint" | "solid" | "aperture";

export interface ClippedDualInterface {
  readonly axis: Axis;
  readonly side: -1 | 1;
  readonly kind: DualInterfaceKind;
  /** Same-component neighbor for internal and constraint interfaces. */
  readonly neighborIndex: number | null;
  /** Original face for each separately classified physical boundary subface. */
  readonly primalFaceIndex: number | null;
  readonly areaM2: number;
  /** Positive out of this dual volume, negative into it. */
  readonly outwardVolumeFlowM3S: number;
}

export interface ClippedDualCell {
  readonly component: Axis;
  readonly index: number;
  readonly volumeM3: number;
  readonly interfaces: readonly ClippedDualInterface[];
  readonly divergencePerS: number;
  readonly expectedDivergencePerS: number;
  readonly divergenceIdentityErrorPerS: number;
  readonly outgoingRatePerS: number;
}

interface MixedApertureDualCarrier<Grid extends OpenMacGrid> {
  readonly grid: Grid;
  readonly maxPrimalDivergencePerS: number;
  /** Only interior and aperture component nodes are active. */
  dualCell(component: Axis, index: number): ClippedDualCell;
}

export type FixedApertureDualCarrier = MixedApertureDualCarrier<FixedApertureMacGrid>;
export type FixedMultiApertureDualCarrier = MixedApertureDualCarrier<FixedMultiApertureMacGrid>;

function finite(value: number): number {
  if (!Number.isFinite(value)) throw new RangeError("Nonfinite clipped dual flux.");
  return value === 0 ? 0 : value;
}

function flow(area: number, speed: number): number {
  const result = finite(area * speed);
  if (speed !== 0 && result === 0) throw new RangeError("Unrepresentable clipped dual flux.");
  return result;
}

/** Frozen primal carrier and exact half-cell partition on a validated open grid. */
function createMixedApertureDualCarrier<Grid extends OpenMacGrid>(
  grid: Grid,
  mac: MixedApertureMacOperators<Grid>,
  carrierInput: MacFaceField,
): MixedApertureDualCarrier<Grid> {
  const primalDivergence = mac.divergence(carrierInput);
  const carrier = {
    x: new Float64Array(carrierInput.x),
    y: new Float64Array(carrierInput.y),
    z: new Float64Array(carrierInput.z),
  };
  let maxPrimalDivergencePerS = 0;
  for (const value of primalDivergence) {
    maxPrimalDivergencePerS = Math.max(maxPrimalDivergencePerS, Math.abs(value));
  }

  function dualCell(component: Axis, index: number): ClippedDualCell {
    const node = grid.faceInfo(component, index);
    if (node.boundary === "solid") {
      throw new RangeError("A solid normal node is not an active dual cell.");
    }
    const normal = AXES.indexOf(component);
    const shape = grid.faceShapes[component];
    const volumeM3 = mac.faceDualVolumeM3(component, index);
    if (!Number.isFinite(volumeM3) || volumeM3 <= 0) {
      throw new RangeError("Unrepresentable clipped dual volume.");
    }
    const neighbors = [node.minusCell, node.plusCell];
    const interfaces: ClippedDualInterface[] = [];
    let net = 0;
    let outgoing = 0;

    function add(entry: ClippedDualInterface): void {
      interfaces.push(Object.freeze(entry));
      net = finite(net + entry.outwardVolumeFlowM3S);
      outgoing = finite(outgoing + Math.max(0, entry.outwardVolumeFlowM3S));
    }

    for (const direction of DIRECTIONS) {
      const axis = AXES[direction];
      for (const side of SIDES) {
        const adjacent: [number, number, number] = [...node.coordinates];
        adjacent[direction] += side;
        const outside = adjacent[direction] < 0 || adjacent[direction] >= shape[direction];
        const neighborIndex = outside ? null : grid.faceIndex(component, ...adjacent);
        if (normal === direction) {
          // A primal midplane is shared by the low and high normal-component nodes.
          const speed =
            neighborIndex === null
              ? carrier[component][index]!
              : 0.5 * carrier[component][index]! + 0.5 * carrier[component][neighborIndex]!;
          const areaM2 = grid.faceAreasM2[axis];
          const kind =
            neighborIndex === null
              ? "aperture"
              : grid.faceInfo(component, neighborIndex).boundary === "solid"
                ? "constraint"
                : "internal";
          add({
            axis,
            side,
            kind,
            neighborIndex,
            primalFaceIndex: outside ? index : null,
            areaM2,
            outwardVolumeFlowM3S: finite(side * flow(areaM2, speed)),
          });
          continue;
        }

        // Each adjacent primal cell contributes exactly one half of its side face.
        // Sum only at internal dual interfaces; physical subfaces keep their own sign.
        let combinedFlow = 0;
        let combinedArea = 0;
        for (const primalCell of neighbors) {
          if (primalCell === null) continue;
          const crossing: [number, number, number] = [...grid.cellCoordinates(primalCell)];
          if (side === 1) crossing[direction]++;
          const primalFaceIndex = grid.faceIndex(axis, ...crossing);
          const primalFace = grid.faceInfo(axis, primalFaceIndex);
          const areaM2 = primalFace.areaM2 / 2;
          const outwardVolumeFlowM3S = finite(side * flow(areaM2, carrier[axis][primalFaceIndex]!));
          if (outside) {
            if (primalFace.boundary === "interior") {
              throw new Error("Interior primal face at physical dual boundary.");
            }
            add({
              axis,
              side,
              kind: primalFace.boundary,
              neighborIndex: null,
              primalFaceIndex,
              areaM2,
              outwardVolumeFlowM3S,
            });
          } else {
            combinedFlow = finite(combinedFlow + outwardVolumeFlowM3S);
            combinedArea = finite(combinedArea + areaM2);
          }
        }
        if (neighborIndex !== null) {
          add({
            axis,
            side,
            kind:
              grid.faceInfo(component, neighborIndex).boundary === "solid"
                ? "constraint"
                : "internal",
            neighborIndex,
            primalFaceIndex: null,
            areaM2: combinedArea,
            outwardVolumeFlowM3S: combinedFlow,
          });
        }
      }
    }

    const divergencePerS = finite(net / volumeM3);
    const expectedDivergencePerS = finite(
      node.minusCell === null
        ? primalDivergence[node.plusCell!]!
        : node.plusCell === null
          ? primalDivergence[node.minusCell]!
          : 0.5 * primalDivergence[node.minusCell]! + 0.5 * primalDivergence[node.plusCell]!,
    );
    return Object.freeze({
      component,
      index,
      volumeM3,
      interfaces: Object.freeze(interfaces),
      divergencePerS,
      expectedDivergencePerS,
      divergenceIdentityErrorPerS: finite(divergencePerS - expectedDivergencePerS),
      outgoingRatePerS: finite(outgoing / volumeM3),
    });
  }

  return Object.freeze({ grid, maxPrimalDivergencePerS, dualCell });
}

/** Frozen primal carrier and exact half-cell partition, not a momentum time advance. */
export function createFixedApertureDualCarrier(
  grid: FixedApertureMacGrid,
  carrierInput: MacFaceField,
): FixedApertureDualCarrier {
  return createMixedApertureDualCarrier(grid, createFixedApertureMacOperators(grid), carrierInput);
}

/** Physical aperture subfaces retain their own primal face and therefore opening owner. */
export function createFixedMultiApertureDualCarrier(
  grid: FixedMultiApertureMacGrid,
  carrierInput: MacFaceField,
): FixedMultiApertureDualCarrier {
  return createMixedApertureDualCarrier(
    grid,
    createFixedMultiApertureMacOperators(grid),
    carrierInput,
  );
}
