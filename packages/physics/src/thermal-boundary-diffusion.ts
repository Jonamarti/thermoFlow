import {
  ADIABATIC_THERMAL_BOUNDARIES,
  inspectThermalBoundaries,
  THERMAL_SURFACES,
  type ThermalBoundary,
  type ThermalBoundarySet,
  type ThermalSurface,
} from "../../domain/src/index.js";
import type { SealedMacGrid } from "../../mesh/src/index.js";
import { createSealedDiffusion, type DiffusionDiagnostics } from "./sealed-diffusion.js";
import { createSealedMacOperators, type MacFaceField } from "./sealed-mac-operators.js";

const AXES = ["x", "y", "z"] as const;
const DIRECTIONS = [0, 1, 2] as const;
const ENERGY_TOLERANCE = 1e-12;

export type SurfaceValues = Readonly<Record<ThermalSurface, number>>;

export type BoundaryDiffusionDiagnostics = Omit<DiffusionDiagnostics, "boundaryThermalPowerW"> & {
  /** Instantaneous power at the diagnosed field; positive into the air. */
  readonly boundaryThermalPowerW: number;
  readonly surfacePowerW: SurfaceValues;
};

export interface BoundaryDiffusionStep {
  readonly temperatureK: Float64Array;
  readonly diagnostics: BoundaryDiffusionDiagnostics;
  readonly dtS: number;
  readonly maxStableStepS: number;
  /** Energy integrated with the old field over this explicit Euler step. */
  readonly surfaceEnergyJ: SurfaceValues;
  readonly netBoundaryEnergyJ: number;
  readonly energyErrorJ: number;
  readonly relativeEnergyError: number;
}

export interface ThermalBoundaryDiffusion {
  readonly grid: SealedMacGrid;
  readonly boundaries: ThermalBoundarySet;
  readonly conductivityWmK: number;
  readonly cellHeatCapacityJK: number;
  readonly maxStableStepS: number;
  diagnose(field: Float64Array): BoundaryDiffusionDiagnostics;
  /** Instantaneous conductive/boundary heat flux, positive along each coordinate axis. */
  heatFluxWm2(field: Float64Array): MacFaceField;
  step(field: Float64Array, dtS: number): BoundaryDiffusionStep;
}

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

/**
 * Conservative explicit diffusion with prescribed thermal conditions.
 * Uses the unchanged adiabatic interior stencil and old-field boundary fluxes.
 * A thermal condition never changes an impermeable velocity boundary.
 */
export function createThermalBoundaryDiffusion(
  grid: SealedMacGrid,
  conductivityWmK: number,
  boundaryInput: unknown = ADIABATIC_THERMAL_BOUNDARIES,
): ThermalBoundaryDiffusion {
  const boundaries = inspectThermalBoundaries(boundaryInput);
  const interior = createSealedDiffusion(grid, conductivityWmK);
  const capacity = interior.cellHeatCapacityJK;
  const k = interior.conductivityWmK;
  const laws = THERMAL_SURFACES.map((surface, i) => {
    const normal = Math.floor(i / 2);
    const area = grid.faceAreasM2[AXES[normal]!];
    const spacing = grid.spacingM[normal]!;
    return law(boundaries.surfaces[surface], area, spacing, k);
  });
  let maxRowSum = 0;
  for (const normal of DIRECTIONS) {
    const n = grid.shape[normal];
    const axis = AXES[normal];
    const rate = n === 1 ? 0 : (k * grid.faceAreasM2[axis]) / grid.spacingM[normal] / capacity;
    const low = laws[normal * 2]!.conductanceWK / capacity;
    const high = laws[normal * 2 + 1]!.conductanceWK / capacity;
    if (
      (laws[normal * 2]!.conductanceWK > 0 && low === 0) ||
      (laws[normal * 2 + 1]!.conductanceWK > 0 && high === 0)
    ) {
      throw new RangeError("Unrepresentable thermal boundary rate.");
    }
    const row = n === 1 ? low + high : Math.max(rate + low, rate + high, n > 2 ? 2 * rate : 0);
    maxRowSum = finite(maxRowSum + row);
  }
  let maxStableStepS = Math.min(
    interior.maxStableStepS,
    maxRowSum === 0 ? Infinity : 1 / maxRowSum,
  );
  if (maxRowSum > 0 && maxStableStepS * maxRowSum > 1) {
    maxStableStepS *= 1 - Number.EPSILON;
  }
  if (maxStableStepS <= 0) throw new RangeError("Unrepresentable thermal boundary time step.");

  // Sum each complete surface in a fixed order; only true wall-normal faces contribute.
  function visit(field: Float64Array, dtS: number, next: Float64Array | null): SurfaceValues {
    const sum = zeros();
    const correction = zeros();
    for (const normal of DIRECTIONS) {
      const axis = AXES[normal];
      for (let i = 0; i < grid.faceCounts[axis]; i++) {
        const face = grid.faceInfo(axis, i);
        if (face.boundary !== "sealed") continue;
        const side = face.minusCell === null ? 0 : 1;
        const cell = face.minusCell ?? face.plusCell;
        if (cell === null) throw new Error("Missing boundary cell.");
        const index = normal * 2 + side;
        const surface = THERMAL_SURFACES[index]!;
        const watts = power(laws[index]!, field[cell]!);
        const adjusted = finite(watts - correction[surface]);
        const updated = finite(sum[surface] + adjusted);
        correction[surface] = finite(updated - sum[surface] - adjusted);
        sum[surface] = updated;
        if (next !== null && watts !== 0) {
          const energyJ = finite(dtS * watts);
          next[cell] = finite(next[cell]! + energyJ / capacity);
        }
      }
    }
    return Object.freeze(sum);
  }

  function total(values: SurfaceValues): number {
    return finite(THERMAL_SURFACES.reduce((sum, surface) => sum + values[surface], 0));
  }

  function diagnose(field: Float64Array): BoundaryDiffusionDiagnostics {
    const diagnostic = interior.diagnose(field);
    const surfacePowerW = visit(field, 0, null);
    return Object.freeze({
      ...diagnostic,
      surfacePowerW,
      boundaryThermalPowerW: total(surfacePowerW),
    });
  }

  return Object.freeze({
    grid,
    boundaries,
    conductivityWmK: k,
    cellHeatCapacityJK: capacity,
    maxStableStepS,
    diagnose,
    heatFluxWm2(field: Float64Array): MacFaceField {
      interior.diagnose(field);
      const mac = createSealedMacOperators(grid);
      const flux = k === 0 ? mac.zeroFaceField() : mac.gradient(field);
      for (const normal of DIRECTIONS) {
        const axis = AXES[normal];
        for (let i = 0; i < flux[axis].length; i++) {
          const face = grid.faceInfo(axis, i);
          if (face.boundary === "interior") {
            flux[axis][i] = finite(-k * flux[axis][i]!);
            continue;
          }
          const side = face.minusCell === null ? 0 : 1;
          const cell = face.minusCell ?? face.plusCell;
          if (cell === null) throw new Error("Missing boundary cell.");
          const watts = power(laws[normal * 2 + side]!, field[cell]!);
          flux[axis][i] = finite((side === 0 ? watts : -watts) / face.areaM2);
        }
      }
      return flux;
    },
    step(field: Float64Array, dtS: number): BoundaryDiffusionStep {
      if (!Number.isFinite(dtS) || dtS < 0 || dtS > maxStableStepS) {
        throw new RangeError("Invalid or unstable thermal boundary time step.");
      }
      const result = interior.step(field, dtS);
      // The boundary contribution uses the OLD temperature, not the interior-updated field.
      const next = result.temperatureK;
      const oldPower = visit(field, dtS, dtS === 0 ? null : next);
      const integrated = zeros();
      for (const surface of THERMAL_SURFACES) {
        integrated[surface] = finite(dtS * oldPower[surface]);
      }
      const surfaceEnergyJ = Object.freeze(integrated);
      const netBoundaryEnergyJ = total(surfaceEnergyJ);
      // Reconstruct initial U directly from the validated old field, not by cancellation.
      const initialEnergyJ = interior.diagnose(field).internalEnergyJ;
      const diagnostics = diagnose(next);
      const energyErrorJ = finite(
        diagnostics.internalEnergyJ - initialEnergyJ - netBoundaryEnergyJ,
      );
      const absoluteExchangeJ = THERMAL_SURFACES.reduce(
        (sum, surface) => sum + Math.abs(surfaceEnergyJ[surface]),
        0,
      );
      const scale = finite(
        Math.max(initialEnergyJ, diagnostics.internalEnergyJ, absoluteExchangeJ),
      );
      const relativeEnergyError = energyErrorJ / scale;
      if (Math.abs(relativeEnergyError) > ENERGY_TOLERANCE) {
        throw new RangeError("Thermal boundary energy balance failed.");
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
