import type { SealedMacGrid } from "../../mesh/src/index.js";
import { createSealedMacOperators, type MacFaceField } from "./sealed-mac-operators.js";

const AXES = ["x", "y", "z"] as const;
export const MAX_BOUSSINESQ_DENSITY_ANOMALY = 0.1;
const WORK_RELATIVE_TOLERANCE = 1e-10;

export interface BuoyancyOptions {
  readonly referenceTemperatureK: number;
  readonly densityKgM3: number;
  readonly thermalExpansionPerK: number;
  readonly gravityMps2: number;
}

export interface BuoyancySource {
  readonly accelerationMps2: MacFaceField;
  readonly maxAbsDensityAnomaly: number;
  readonly maxAbsAccelerationMps2: number;
}

export interface BuoyancyDiagnostics {
  readonly dtS: number;
  readonly maxAbsDensityAnomaly: number;
  readonly maxAbsAccelerationMps2: number;
  readonly initialMaxDivergencePerS: number;
  readonly finalMaxDivergencePerS: number;
  readonly initialKineticEnergyJ: number;
  readonly finalKineticEnergyJ: number;
  readonly kineticEnergyChangeJ: number;
  readonly forceWorkJ: number;
  readonly workErrorJ: number;
}

export interface BuoyancyStep {
  readonly velocity: MacFaceField;
  readonly diagnostics: BuoyancyDiagnostics;
}

export interface SealedBuoyancy {
  readonly grid: SealedMacGrid;
  readonly options: BuoyancyOptions;
  acceleration(temperatureK: Float64Array): BuoyancySource;
  step(velocity: MacFaceField, temperatureK: Float64Array, dtS: number): BuoyancyStep;
}

function finite(value: number): number {
  if (!Number.isFinite(value)) throw new RangeError("Nonfinite buoyancy arithmetic.");
  return value === 0 ? 0 : value;
}

function positive(value: number, label: string): number {
  if (!Number.isFinite(value) || value <= 0) throw new RangeError("Invalid " + label + ".");
  return value;
}

function nonnegative(value: number, label: string): number {
  if (!Number.isFinite(value) || value < 0) throw new RangeError("Invalid " + label + ".");
  return value === 0 ? 0 : value;
}

function maxAbs(values: Float64Array): number {
  let maximum = 0;
  for (const value of values) maximum = Math.max(maximum, Math.abs(finite(value)));
  return maximum;
}

function energy(field: MacFaceField, mass: number): number {
  let sum = 0;
  let correction = 0;
  for (const axis of AXES) {
    for (const value of field[axis]) {
      const term = finite(value * value) - correction;
      const updated = finite(sum + term);
      correction = updated - sum - term;
      sum = updated;
    }
  }
  return finite(0.5 * mass * sum);
}

/** Frozen-temperature Boussinesq momentum predictor; pressure projection is separate. */
export function createSealedBuoyancy(
  grid: SealedMacGrid,
  optionsInput: BuoyancyOptions,
): SealedBuoyancy {
  const options = Object.freeze({
    referenceTemperatureK: positive(optionsInput.referenceTemperatureK, "reference temperature"),
    densityKgM3: positive(optionsInput.densityKgM3, "reference density"),
    thermalExpansionPerK: nonnegative(optionsInput.thermalExpansionPerK, "thermal expansion"),
    gravityMps2: nonnegative(optionsInput.gravityMps2, "gravity magnitude"),
  });
  const mass = positive(options.densityKgM3 * grid.cellVolumeM3, "cell mass");
  const active = options.gravityMps2 > 0 && options.thermalExpansionPerK > 0;
  const mac = createSealedMacOperators(grid);

  function acceleration(temperatureK: Float64Array): BuoyancySource {
    if (!(temperatureK instanceof Float64Array) || temperatureK.length !== grid.cellCount) {
      throw new RangeError("Expected one Float64 temperature per cell.");
    }
    const anomaly = new Float64Array(grid.cellCount);
    let maxAbsDensityAnomaly = 0;
    for (let i = 0; i < temperatureK.length; i++) {
      const t = positive(temperatureK[i]!, "cell temperature in K");
      if (!active) continue;
      const value = finite(options.thermalExpansionPerK * (t - options.referenceTemperatureK));
      if (Math.abs(value) > MAX_BOUSSINESQ_DENSITY_ANOMALY) {
        throw new RangeError("Temperature outside Boussinesq density-anomaly domain.");
      }
      anomaly[i] = value;
      maxAbsDensityAnomaly = Math.max(maxAbsDensityAnomaly, Math.abs(value));
    }
    const field = mac.zeroFaceField();
    let maxAbsAccelerationMps2 = 0;
    if (active) {
      for (let i = 0; i < field.z.length; i++) {
        const { minusCell: m, plusCell: p } = grid.faceInfo("z", i);
        if (m === null || p === null) continue;
        const value = finite(options.gravityMps2 * (0.5 * anomaly[m]! + 0.5 * anomaly[p]!));
        field.z[i] = value;
        maxAbsAccelerationMps2 = Math.max(maxAbsAccelerationMps2, Math.abs(value));
      }
    }
    return Object.freeze({
      accelerationMps2: field,
      maxAbsDensityAnomaly,
      maxAbsAccelerationMps2,
    });
  }

  return Object.freeze({
    grid,
    options,
    acceleration,
    step(velocity: MacFaceField, temperatureK: Float64Array, dtS: number): BuoyancyStep {
      const dt = nonnegative(dtS, "buoyancy time step");
      const initialMaxDivergencePerS = maxAbs(mac.divergence(velocity));
      const before = energy(velocity, mass);
      const source = acceleration(temperatureK);
      const next = Object.freeze({
        x: new Float64Array(velocity.x),
        y: new Float64Array(velocity.y),
        z: new Float64Array(velocity.z),
      });
      let work = 0;
      let correction = 0;
      if (dt > 0 && source.maxAbsAccelerationMps2 > 0) {
        for (let i = 0; i < next.z.length; i++) {
          const increment = finite(dt * source.accelerationMps2.z[i]!);
          if (increment === 0) continue;
          const previous = velocity.z[i]!;
          next.z[i] = finite(previous + increment);
          const term = finite(mass * increment * (previous + 0.5 * increment)) - correction;
          const updated = finite(work + term);
          correction = updated - work - term;
          work = updated;
        }
      }
      const finalMaxDivergencePerS = maxAbs(mac.divergence(next));
      const after = energy(next, mass);
      const change = finite(after - before);
      const error = finite(change - work);
      if (Math.abs(error) > WORK_RELATIVE_TOLERANCE * Math.max(before, after, Math.abs(work))) {
        throw new RangeError("Buoyancy failed discrete work verification.");
      }
      const diagnostics: BuoyancyDiagnostics = Object.freeze({
        dtS: dt,
        maxAbsDensityAnomaly: source.maxAbsDensityAnomaly,
        maxAbsAccelerationMps2: source.maxAbsAccelerationMps2,
        initialMaxDivergencePerS,
        finalMaxDivergencePerS,
        initialKineticEnergyJ: before,
        finalKineticEnergyJ: after,
        kineticEnergyChangeJ: change,
        forceWorkJ: work,
        workErrorJ: error,
      });
      return Object.freeze({ velocity: next, diagnostics });
    },
  });
}
