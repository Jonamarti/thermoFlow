import {
  ADIABATIC_THERMAL_BOUNDARIES,
  inspectThermalBoundaries,
  THERMAL_SURFACES,
  type ThermalBoundary,
  type ThermalBoundarySet,
  type ThermalSurface,
} from "../../domain/src/index.js";
import type { FixedApertureMacGrid, FixedMultiApertureMacGrid } from "../../mesh/src/index.js";
import { DRY_AIR_CV_J_KG_K, DRY_AIR_DENSITY_KG_M3 } from "./air-reference.js";
import {
  createFixedApertureMacOperators,
  createFixedMultiApertureMacOperators,
  type MixedApertureMacOperators,
  type OpenMacGrid,
} from "./fixed-aperture-mac-operators.js";
import type { MacFaceField } from "./sealed-mac-operators.js";
import type {
  BoundaryDiffusionDiagnostics,
  BoundaryDiffusionStep,
  SurfaceValues,
} from "./thermal-boundary-diffusion.js";

const AXES = ["x", "y", "z"] as const;
const DIRECTIONS = [0, 1, 2] as const;
const ENERGY_TOLERANCE = 1e-12;
const VOLUMETRIC_HEAT_CAPACITY = DRY_AIR_DENSITY_KG_M3 * DRY_AIR_CV_J_KG_K;

interface MixedApertureWallDiffusion<Grid extends OpenMacGrid> {
  readonly grid: Grid;
  readonly boundaries: ThermalBoundarySet;
  readonly conductivityWmK: number;
  readonly diffusivityM2S: number;
  readonly cellHeatCapacityJK: number;
  readonly solidSurfaceAreaM2: SurfaceValues;
  readonly maxRowSumPerS: number;
  readonly maxStableStepS: number;
  diagnose(field: Float64Array): BoundaryDiffusionDiagnostics;
  heatFluxWm2(field: Float64Array): MacFaceField;
  step(field: Float64Array, dtS: number): BoundaryDiffusionStep;
}

export type FixedApertureWallDiffusion = MixedApertureWallDiffusion<FixedApertureMacGrid>;
export type FixedMultiApertureWallDiffusion = MixedApertureWallDiffusion<FixedMultiApertureMacGrid>;

interface Law {
  readonly conductanceWK: number;
  readonly reservoirK: number;
  readonly prescribedPowerW: number;
}

function finite(value: number): number {
  if (!Number.isFinite(value)) throw new RangeError("Nonfinite thermal boundary arithmetic.");
  return value === 0 ? 0 : value;
}

function law(condition: ThermalBoundary, area: number, spacing: number, k: number): Law {
  let conductanceWK = 0;
  let reservoirK = 0;
  let prescribedPowerW = 0;
  if (condition.kind === "flux") {
    prescribedPowerW = finite(condition.fluxWm2 * area);
  } else if (condition.kind === "temperature" || condition.kind === "exchange") {
    reservoirK =
      condition.kind === "temperature" ? condition.temperatureK : condition.exteriorTemperatureK;
    if (k > 0) {
      // Resistance from cell center to wall surface, plus wall-to-reservoir resistance.
      const airResistance = spacing / 2 / k;
      const resistance =
        condition.kind === "temperature"
          ? airResistance
          : condition.coefficientWm2K === 0
            ? Infinity
            : airResistance + 1 / condition.coefficientWm2K;
      conductanceWK = finite(area / resistance);
      if (
        conductanceWK === 0 &&
        (condition.kind === "temperature" || condition.coefficientWm2K > 0)
      ) {
        throw new RangeError("Unrepresentable thermal boundary conductance.");
      }
    }
  }
  return Object.freeze({ conductanceWK, reservoirK, prescribedPowerW });
}

function zeros(): Record<ThermalSurface, number> {
  return { xMin: 0, xMax: 0, yMin: 0, yMax: 0, floor: 0, ceiling: 0 };
}

function power(law: Law, temperatureK: number): number {
  return finite(law.prescribedPowerW + law.conductanceWK * (law.reservoirK - temperatureK));
}

function positive(value: number, label: string): number {
  if (!Number.isFinite(value) || value <= 0) throw new RangeError("Invalid " + label + ".");
  return value;
}

function summarize(field: Float64Array, count: number, capacity: number) {
  if (!(field instanceof Float64Array) || field.length !== count) {
    throw new RangeError("Expected one Float64 temperature per cell.");
  }
  let minimum = Infinity;
  let maximum = -Infinity;
  let energy = 0;
  let correction = 0;
  for (const value of field) {
    positive(value, "cell temperature in K");
    minimum = Math.min(minimum, value);
    maximum = Math.max(maximum, value);
    const term = finite(capacity * value - correction);
    const updated = finite(energy + term);
    correction = finite(updated - energy - term);
    energy = updated;
  }
  return {
    internalEnergyJ: positive(energy, "thermal energy"),
    minTemperatureK: minimum,
    maxTemperatureK: maximum,
    meanTemperatureK: positive(energy / (capacity * count), "mean temperature"),
  };
}

function total(values: SurfaceValues): number {
  return finite(THERMAL_SURFACES.reduce((sum, surface) => sum + values[surface], 0));
}

/** Explicit conductive transport on interior and actual solid faces only. */
function createMixedApertureWallDiffusion<Grid extends OpenMacGrid>(
  grid: Grid,
  conductivityWmK: number,
  boundaryInput: unknown,
  createMac: (grid: Grid) => MixedApertureMacOperators<Grid>,
): MixedApertureWallDiffusion<Grid> {
  if (!Number.isFinite(conductivityWmK) || conductivityWmK < 0) {
    throw new RangeError("Conductivity must be finite and nonnegative.");
  }
  const k = conductivityWmK === 0 ? 0 : conductivityWmK;
  const capacity = positive(VOLUMETRIC_HEAT_CAPACITY * grid.cellVolumeM3, "cell heat capacity");
  positive(capacity * grid.cellCount, "total heat capacity");
  const diffusivity = k / VOLUMETRIC_HEAT_CAPACITY;
  if (k > 0) positive(diffusivity, "thermal diffusivity");
  const boundaries = inspectThermalBoundaries(boundaryInput);
  const mac = createMac(grid);
  const laws = THERMAL_SURFACES.map((surface, i) => {
    const normal = Math.floor(i / 2);
    return law(
      boundaries.surfaces[surface],
      grid.faceAreasM2[AXES[normal]!],
      grid.spacingM[normal]!,
      k,
    );
  });
  const conductances = DIRECTIONS.map((normal) => {
    if (k === 0 || grid.shape[normal] === 1) return 0;
    return positive((k * grid.faceAreasM2[AXES[normal]]) / grid.spacingM[normal], "conductance");
  });
  const row = new Float64Array(grid.cellCount);
  const solidCounts = zeros();
  function addRate(cell: number, g: number): void {
    if (g === 0) return;
    row[cell] = finite(row[cell]! + positive(g / capacity, "thermal rate"));
  }
  for (const normal of DIRECTIONS) {
    const axis = AXES[normal];
    for (let i = 0; i < grid.faceCounts[axis]; i++) {
      const face = grid.faceInfo(axis, i);
      const m = face.minusCell;
      const p = face.plusCell;
      if (face.boundary === "interior") {
        addRate(m!, conductances[normal]!);
        addRate(p!, conductances[normal]!);
      } else if (face.boundary === "solid") {
        const index = normal * 2 + (m === null ? 0 : 1);
        const surface = THERMAL_SURFACES[index]!;
        solidCounts[surface]++;
        addRate((m ?? p)!, laws[index]!.conductanceWK);
      }
    }
  }
  const areas = zeros();
  for (const [i, surface] of THERMAL_SURFACES.entries()) {
    if (solidCounts[surface] === 0 && boundaries.surfaces[surface].kind !== "adiabatic") {
      throw new RangeError("Thermal wall condition on a surface without solid faces: " + surface);
    }
    areas[surface] = finite(solidCounts[surface] * grid.faceAreasM2[AXES[Math.floor(i / 2)]!]);
  }
  const solidSurfaceAreaM2 = Object.freeze(areas);
  let maxRowSumPerS = 0;
  for (const rate of row) maxRowSumPerS = Math.max(maxRowSumPerS, rate);
  let maxStableStepS = maxRowSumPerS === 0 ? Infinity : 1 / maxRowSumPerS;
  if (maxRowSumPerS > 0 && maxStableStepS * maxRowSumPerS > 1) {
    maxStableStepS *= 1 - Number.EPSILON;
  }
  if (maxStableStepS <= 0) throw new RangeError("Unrepresentable thermal time bound.");

  // One old-field power per face. Interior pairs cancel; the aperture is never visited.
  function visit(
    field: Float64Array,
    dtS: number,
    delta: Float64Array | null,
    flux: MacFaceField | null,
  ): SurfaceValues {
    const sum = zeros();
    const correction = zeros();
    for (const normal of DIRECTIONS) {
      const axis = AXES[normal];
      for (let i = 0; i < grid.faceCounts[axis]; i++) {
        const face = grid.faceInfo(axis, i);
        const m = face.minusCell;
        const p = face.plusCell;
        if (face.boundary === "aperture") continue;
        if (face.boundary === "interior") {
          const watts = finite(conductances[normal]! * (field[m!]! - field[p!]!));
          if (flux !== null) flux[axis][i] = finite(watts / face.areaM2);
          if (delta !== null) {
            const change = finite((dtS * watts) / capacity);
            delta[m!] = finite(delta[m!]! - change);
            delta[p!] = finite(delta[p!]! + change);
          }
          continue;
        }
        const side = m === null ? 0 : 1;
        const cell = (m ?? p)!;
        const index = normal * 2 + side;
        const surface = THERMAL_SURFACES[index]!;
        const watts = power(laws[index]!, field[cell]!);
        const term = finite(watts - correction[surface]);
        const updated = finite(sum[surface] + term);
        correction[surface] = finite(updated - sum[surface] - term);
        sum[surface] = updated;
        if (flux !== null) flux[axis][i] = finite((side === 0 ? watts : -watts) / face.areaM2);
        if (delta !== null) delta[cell] = finite(delta[cell]! + (dtS * watts) / capacity);
      }
    }
    return Object.freeze(sum);
  }

  function diagnose(field: Float64Array): BoundaryDiffusionDiagnostics {
    const state = summarize(field, grid.cellCount, capacity);
    const surfacePowerW = visit(field, 0, null, null);
    return Object.freeze({
      ...state,
      surfacePowerW,
      boundaryThermalPowerW: total(surfacePowerW),
    });
  }

  return Object.freeze({
    grid,
    boundaries,
    conductivityWmK: k,
    diffusivityM2S: diffusivity,
    cellHeatCapacityJK: capacity,
    solidSurfaceAreaM2,
    maxRowSumPerS,
    maxStableStepS,
    diagnose,
    heatFluxWm2(field: Float64Array): MacFaceField {
      summarize(field, grid.cellCount, capacity);
      const flux = mac.zeroFaceField();
      visit(field, 0, null, flux);
      return flux;
    },
    step(field: Float64Array, dtS: number): BoundaryDiffusionStep {
      if (!Number.isFinite(dtS) || dtS < 0 || dtS > maxStableStepS) {
        throw new RangeError("Invalid or unstable open thermal diffusion step.");
      }
      const before = summarize(field, grid.cellCount, capacity);
      const delta = dtS > 0 ? new Float64Array(grid.cellCount) : null;
      const oldPower = visit(field, dtS, delta, null);
      const next = new Float64Array(field);
      if (delta !== null) {
        for (let i = 0; i < next.length; i++) next[i] = finite(field[i]! + delta[i]!);
      }
      const integrated = zeros();
      for (const surface of THERMAL_SURFACES) integrated[surface] = finite(dtS * oldPower[surface]);
      const surfaceEnergyJ = Object.freeze(integrated);
      const netBoundaryEnergyJ = total(surfaceEnergyJ);
      const diagnostics = diagnose(next);
      const energyErrorJ = finite(
        diagnostics.internalEnergyJ - before.internalEnergyJ - netBoundaryEnergyJ,
      );
      const absoluteExchangeJ = THERMAL_SURFACES.reduce(
        (sum, surface) => sum + Math.abs(surfaceEnergyJ[surface]),
        0,
      );
      const scale = finite(
        Math.max(before.internalEnergyJ, diagnostics.internalEnergyJ, absoluteExchangeJ),
      );
      const relativeEnergyError = finite(energyErrorJ / scale);
      if (Math.abs(relativeEnergyError) > ENERGY_TOLERANCE) {
        throw new RangeError("Open thermal diffusion energy balance failed.");
      }
      return Object.freeze({
        temperatureK: next,
        diagnostics,
        dtS: dtS === 0 ? 0 : dtS,
        maxStableStepS,
        surfaceEnergyJ,
        netBoundaryEnergyJ,
        energyErrorJ,
        relativeEnergyError,
      });
    },
  });
}

/** Explicit conduction on the interior and remaining solid surfaces of one opening. */
export function createFixedApertureWallDiffusion(
  grid: FixedApertureMacGrid,
  conductivityWmK: number,
  boundaryInput: unknown = ADIABATIC_THERMAL_BOUNDARIES,
): FixedApertureWallDiffusion {
  return createMixedApertureWallDiffusion(
    grid,
    conductivityWmK,
    boundaryInput,
    createFixedApertureMacOperators,
  );
}

/** All open faces are excluded from conductive wall power, regardless of ownership. */
export function createFixedMultiApertureWallDiffusion(
  grid: FixedMultiApertureMacGrid,
  conductivityWmK: number,
  boundaryInput: unknown = ADIABATIC_THERMAL_BOUNDARIES,
): FixedMultiApertureWallDiffusion {
  return createMixedApertureWallDiffusion(
    grid,
    conductivityWmK,
    boundaryInput,
    createFixedMultiApertureMacOperators,
  );
}
