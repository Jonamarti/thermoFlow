export interface DiffusionBenchmarkConfig {
  readonly schemaVersion: 1;
  readonly conductivityWmK: number;
  readonly meanTemperatureK: number;
  readonly amplitudeK: number;
  readonly exteriorTemperatureK: number;
  readonly durationS: number;
  readonly uniformCellSizeM: number;
  readonly uniformSteps: number;
  readonly spatialCoarseCells: number;
  readonly temporalCells: number;
  readonly temporalCoarseSteps: number;
}

const FIELDS = [
  "schemaVersion",
  "conductivityWmK",
  "meanTemperatureK",
  "amplitudeK",
  "exteriorTemperatureK",
  "durationS",
  "uniformCellSizeM",
  "uniformSteps",
  "spatialCoarseCells",
  "temporalCells",
  "temporalCoarseSteps",
] as const;

function bounded(value: unknown, min: number, max: number, name: string): number {
  if (typeof value !== "number" || !Number.isFinite(value) || value < min || value > max) {
    throw new RangeError("Invalid benchmark " + name + ".");
  }
  return value;
}

function choice(value: unknown, allowed: readonly number[], name: string): number {
  if (typeof value !== "number" || !allowed.includes(value)) {
    throw new RangeError("Invalid benchmark " + name + ".");
  }
  return value;
}

function even(value: unknown, max: number, name: string): number {
  const count = bounded(value, 2, max, name);
  if (!Number.isInteger(count) || count % 2 !== 0) {
    throw new RangeError("Benchmark step count must be an even integer.");
  }
  return count;
}

/** Bounded, versioned synthetic benchmark input; no solver-specific tolerances can be supplied. */
export function parseDiffusionBenchmarkConfig(input: unknown): DiffusionBenchmarkConfig {
  if (input === null || typeof input !== "object" || Array.isArray(input)) {
    throw new TypeError("Benchmark configuration must be an object.");
  }
  const v = input as Record<string, unknown>;
  if (Object.keys(v).length !== FIELDS.length || FIELDS.some((key) => !Object.hasOwn(v, key))) {
    throw new RangeError("Unknown or missing benchmark configuration fields.");
  }
  if (v.schemaVersion !== 1) throw new RangeError("Unsupported benchmark schema version.");
  const mean = bounded(v.meanTemperatureK, 1, 1000, "meanTemperatureK");
  const config: DiffusionBenchmarkConfig = {
    schemaVersion: 1,
    conductivityWmK: bounded(v.conductivityWmK, 1e-6, 100, "conductivityWmK"),
    meanTemperatureK: mean,
    amplitudeK: bounded(v.amplitudeK, 0.001, mean / 2, "amplitudeK"),
    exteriorTemperatureK: bounded(v.exteriorTemperatureK, 1, 1000, "exteriorTemperatureK"),
    durationS: bounded(v.durationS, 0.01, 10, "durationS"),
    uniformCellSizeM: bounded(v.uniformCellSizeM, 0.1, 10, "uniformCellSizeM"),
    uniformSteps: even(v.uniformSteps, 1000, "uniformSteps"),
    spatialCoarseCells: choice(v.spatialCoarseCells, [4, 8, 16], "spatialCoarseCells"),
    temporalCells: choice(v.temporalCells, [4, 8, 16, 32, 64], "temporalCells"),
    temporalCoarseSteps: even(v.temporalCoarseSteps, 256, "temporalCoarseSteps"),
  };
  return Object.freeze(config);
}
