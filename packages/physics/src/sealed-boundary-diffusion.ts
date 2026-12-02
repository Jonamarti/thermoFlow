import {
  inspectThermalBoundaries,
  THERMAL_SURFACES,
  type ThermalBoundary,
  type ThermalBoundaryDocument,
  type ThermalSurface,
} from "../../domain/src/index.js";
import type { Axis, SealedMacGrid } from "../../mesh/src/index.js";
import { createSealedDiffusion, type DiffusionDiagnostics } from "./sealed-diffusion.js";

export type SurfaceThermalValues = Readonly<Record<ThermalSurface, number>>;

export interface BoundaryDiffusionDiagnostics
  extends Omit<DiffusionDiagnostics, "boundaryThermalPowerW"> {
  /** Instantaneous inward power of this temperature snapshot, not the last step average. */
  readonly boundaryThermalPowerW: number;
  readonly surfaceThermalPowerW: SurfaceThermalValues;
}

export interface BoundaryDiffusionStep {
  readonly temperatureK: Float64Array;
  readonly diagnostics: BoundaryDiffusionDiagnostics;
  readonly dtS: number;
  readonly maxStableStepS: number;
  readonly appliedSurfacePowerW: SurfaceThermalValues;
  readonly surfaceEnergyJ: SurfaceThermalValues;
  readonly boundaryEnergyJ: number;
  readonly energyErrorJ: number;
  readonly relativeEnergyError: number;
}

export interface SealedBoundaryDiffusion {
  readonly grid: SealedMacGrid;
  readonly boundaries: ThermalBoundaryDocument;
  readonly conductivityWmK: number;
  readonly cellHeatCapacityJK: number;
  readonly maxStableStepS: number;
  diagnose(field: Float64Array): BoundaryDiffusionDiagnostics;
  step(field: Float64Array, dtS: number): BoundaryDiffusionStep;
}

const AXES = ["x", "y", "z"] as const;
const ENERGY_TOLERANCE = 1e-12;

interface SurfaceLaw {
  readonly conductanceWK: number;
  readonly targetK: number;
  readonly fixedPowerW: number;
}

interface BoundaryFace {
  readonly cell: number;
  readonly surface: ThermalSurface;
  readonly law: SurfaceLaw;
}

function finite(value: number): number {
  if (!Number.isFinite(value)) throw new RangeError("Nonfinite boundary diffusion arithmetic.");
  return value === 0 ? 0 : value;
}

function zeros(): Record<ThermalSurface, number> {
  return { xMin: 0, xMax: 0, yMin: 0, yMax: 0, zMin: 0, zMax: 0 };
}

function sum(values: SurfaceThermalValues): number {
  let total = 0;
  let correction = 0;
  for (const surface of THERMAL_SURFACES) {
    const term = finite(values[surface] - correction);
    const next = finite(total + term);
    correction = finite(next - total - term);
    total = next;
  }
  return total;
}

function surfaceLaw(
  boundary: ThermalBoundary,
  conductivity: number,
  spacing: number,
  area: number,
): SurfaceLaw {
  if (boundary.kind === "flux") {
    const fixedPowerW = finite(boundary.inwardFluxWm2 * area);
    if (boundary.inwardFluxWm2 !== 0 && fixedPowerW === 0) {
      throw new RangeError("Unrepresentable prescribed surface power.");
    }
    return { conductanceWK: 0, targetK: 0, fixedPowerW };
  }
  if (boundary.kind === "adiabatic" || conductivity === 0) {
    return { conductanceWK: 0, targetK: 0, fixedPowerW: 0 };
  }
  if (boundary.kind === "reservoir" && boundary.heatTransferWm2K === 0) {
    return { conductanceWK: 0, targetK: 0, fixedPowerW: 0 };
  }
  // Half-cell conduction and optional face-to-reservoir resistance in series.
  const halfCell = finite((conductivity / spacing) * 2);
  if (halfCell <= 0) throw new RangeError("Unrepresentable half-cell conductance.");
  let equivalent = halfCell;
  if (boundary.kind === "reservoir") {
    const low = Math.min(halfCell, boundary.heatTransferWm2K);
    const high = Math.max(halfCell, boundary.heatTransferWm2K);
    equivalent = low / (1 + low / high);
  }
  const conductanceWK = finite(equivalent * area);
  if (conductanceWK <= 0) throw new RangeError("Unrepresentable surface conductance.");
  return {
    conductanceWK,
    targetK:
      boundary.kind === "temperature" ? boundary.temperatureK : boundary.exteriorTemperatureK,
    fixedPowerW: 0,
  };
}

function boundaryFaceSurface(axis: Axis, minusCell: number | null): ThermalSurface {
  if (axis === "x") return minusCell === null ? "xMin" : "xMax";
  if (axis === "y") return minusCell === null ? "yMin" : "yMax";
  return minusCell === null ? "zMin" : "zMax";
}

function facePower(face: BoundaryFace, field: Float64Array): number {
  return finite(
    face.law.fixedPowerW + face.law.conductanceWK * (face.law.targetK - field[face.cell]!),
  );
}

/** Conservative explicit diffusion with impermeable, independently thermal surfaces. */
export function createSealedBoundaryDiffusion(
  grid: SealedMacGrid,
  conductivityWmK: number,
  boundariesInput: unknown,
): SealedBoundaryDiffusion {
  const boundaries = inspectThermalBoundaries(boundariesInput);
  const diffusion = createSealedDiffusion(grid, conductivityWmK);
  const capacity = diffusion.cellHeatCapacityJK;
  const faces: BoundaryFace[] = [];
  const rowRates = new Float64Array(grid.cellCount);
  for (const [normal, axis] of AXES.entries()) {
    const area = grid.faceAreasM2[axis];
    const spacing = grid.spacingM[normal]!;
    const rate =
      grid.shape[normal] === 1 ? 0 : (diffusion.conductivityWmK * area) / spacing / capacity;
    const low = surfaceLaw(
      boundaries.surfaces[boundaryFaceSurface(axis, null)],
      diffusion.conductivityWmK,
      spacing,
      area,
    );
    const high = surfaceLaw(
      boundaries.surfaces[boundaryFaceSurface(axis, 0)],
      diffusion.conductivityWmK,
      spacing,
      area,
    );
    for (let i = 0; i < grid.faceCounts[axis]; i++) {
      const face = grid.faceInfo(axis, i);
      const m = face.minusCell;
      const p = face.plusCell;
      if (m !== null && p !== null) {
        rowRates[m] = finite(rowRates[m]! + rate);
        rowRates[p] = finite(rowRates[p]! + rate);
        continue;
      }
      const cell = m ?? p;
      if (cell === null) throw new RangeError("Invalid boundary face.");
      const law = m === null ? low : high;
      if (law.conductanceWK === 0 && law.fixedPowerW === 0) continue;
      const boundaryRate = finite(law.conductanceWK / capacity);
      if (law.conductanceWK > 0 && boundaryRate === 0) {
        throw new RangeError("Unrepresentable boundary diffusion rate.");
      }
      rowRates[cell] = finite(rowRates[cell]! + boundaryRate);
      faces.push({ cell, surface: boundaryFaceSurface(axis, m), law });
    }
  }
  let maxRowRate = 0;
  for (const rate of rowRates) maxRowRate = Math.max(maxRowRate, rate);
  let cap = maxRowRate === 0 ? Infinity : 1 / maxRowRate;
  if (maxRowRate > 0 && cap * maxRowRate > 1) cap *= 1 - Number.EPSILON;
  const maxStableStepS = Math.min(cap, diffusion.maxStableStepS);
  if (maxStableStepS <= 0) throw new RangeError("Unrepresentable boundary diffusion step.");

  function power(field: Float64Array, dtS: number, delta?: Float64Array): SurfaceThermalValues {
    const values = zeros();
    const corrections = zeros();
    for (const face of faces) {
      const watts = facePower(face, field);
      const s = face.surface;
      const term = finite(watts - corrections[s]);
      const updated = finite(values[s] + term);
      corrections[s] = finite(updated - values[s] - term);
      values[s] = updated;
      if (delta !== undefined) {
        const change = finite((dtS * watts) / capacity);
        delta[face.cell] = finite(delta[face.cell]! + change);
      }
    }
    return Object.freeze(values);
  }

  function diagnose(field: Float64Array): BoundaryDiffusionDiagnostics {
    const thermal = diffusion.diagnose(field);
    const surfaceThermalPowerW = power(field, 0);
    return Object.freeze({
      ...thermal,
      surfaceThermalPowerW,
      boundaryThermalPowerW: sum(surfaceThermalPowerW),
    });
  }

  return Object.freeze({
    grid,
    boundaries,
    conductivityWmK: diffusion.conductivityWmK,
    cellHeatCapacityJK: capacity,
    maxStableStepS,
    diagnose,
    step(field: Float64Array, dtS: number): BoundaryDiffusionStep {
      if (!Number.isFinite(dtS) || dtS < 0 || dtS > maxStableStepS) {
        throw new RangeError("Invalid or unstable boundary diffusion time step.");
      }
      const interior = diffusion.step(field, dtS);
      const temperatureK = interior.temperatureK;
      const delta = dtS > 0 && faces.length > 0 ? new Float64Array(grid.cellCount) : undefined;
      // Evaluate all exchanges from the OLD field, not the already diffused field.
      const appliedSurfacePowerW = power(field, dtS, delta);
      if (delta !== undefined) {
        for (let i = 0; i < temperatureK.length; i++) {
          temperatureK[i] = finite(temperatureK[i]! + delta[i]!);
        }
      }
      const surfaceEnergy = zeros();
      let absoluteExchange = 0;
      for (const surface of THERMAL_SURFACES) {
        surfaceEnergy[surface] = finite(dtS * appliedSurfacePowerW[surface]);
        absoluteExchange = finite(absoluteExchange + Math.abs(surfaceEnergy[surface]));
      }
      const surfaceEnergyJ = Object.freeze(surfaceEnergy);
      const boundaryEnergyJ = sum(surfaceEnergyJ);
      const diagnostics = diagnose(temperatureK);
      const before = diffusion.diagnose(field).internalEnergyJ;
      const energyErrorJ = finite(diagnostics.internalEnergyJ - before - boundaryEnergyJ);
      const scale = Math.max(before, diagnostics.internalEnergyJ, absoluteExchange);
      if (Math.abs(energyErrorJ) > ENERGY_TOLERANCE * scale) {
        throw new RangeError("Boundary diffusion energy balance failed.");
      }
      return Object.freeze({
        temperatureK,
        diagnostics,
        dtS: dtS === 0 ? 0 : dtS,
        maxStableStepS,
        appliedSurfacePowerW,
        surfaceEnergyJ,
        boundaryEnergyJ,
        energyErrorJ,
        relativeEnergyError: energyErrorJ / before,
      });
    },
  });
}
