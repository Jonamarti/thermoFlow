import type { SealedConvectionSimulation } from "../../simulation/src/index.js";

export interface XWallPowerEstimate {
  /** Power into the air, not the conservative solver boundary flux. */
  readonly xMinW: number;
  readonly xMaxW: number;
}

function finite(value: number): number {
  if (!Number.isFinite(value)) throw new RangeError("Nonfinite wall reconstruction.");
  return value === 0 ? 0 : value;
}

/**
 * Diagnostic quadratic reconstruction from the first two cell averages inward
 * from each isothermal x wall. Never use as a boundary update or energy ledger.
 */
export function estimateIsothermalXWallPower(
  grid: SealedConvectionSimulation["grid"],
  temperatureK: Float64Array,
  conductivityWmK: number,
  xMinTemperatureK: number,
  xMaxTemperatureK: number,
): XWallPowerEstimate {
  const [nx, ny, nz] = grid.shape;
  if (nx < 2) throw new RangeError("Wall reconstruction requires two cells along x.");
  if (!(temperatureK instanceof Float64Array) || temperatureK.length !== grid.cellCount) {
    throw new RangeError("Invalid wall reconstruction field.");
  }
  if (
    !Number.isFinite(conductivityWmK) ||
    conductivityWmK < 0 ||
    !Number.isFinite(xMinTemperatureK) ||
    xMinTemperatureK <= 0 ||
    !Number.isFinite(xMaxTemperatureK) ||
    xMaxTemperatureK <= 0
  ) {
    throw new RangeError("Invalid wall reconstruction parameters.");
  }
  for (const value of temperatureK) {
    if (!Number.isFinite(value) || value <= 0) {
      throw new RangeError("Invalid wall reconstruction temperature.");
    }
  }
  const factor = finite((conductivityWmK * grid.faceAreasM2.x) / (2 * grid.spacingM[0]));
  function wall(minimum: boolean, tw: number): number {
    let sum = 0;
    let correction = 0;
    for (let k = 0; k < nz; k++) {
      for (let j = 0; j < ny; j++) {
        const first = temperatureK[grid.cellIndex(minimum ? 0 : nx - 1, j, k)]!;
        const second = temperatureK[grid.cellIndex(minimum ? 1 : nx - 2, j, k)]!;
        // Inward coordinate: q_in = -k * (7*(T1-Tw)-(T2-Tw))/(2*h).
        const watts = finite(factor * (7 * (tw - first) - (tw - second)));
        const adjusted = finite(watts - correction);
        const updated = finite(sum + adjusted);
        correction = finite(updated - sum - adjusted);
        sum = updated;
      }
    }
    return sum;
  }
  return Object.freeze({
    xMinW: wall(true, xMinTemperatureK),
    xMaxW: wall(false, xMaxTemperatureK),
  });
}
