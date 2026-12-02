import { inspectScenario } from "../../domain/src/index.js";
import { createSealedMacGrid, type Axis } from "../../mesh/src/index.js";
import { SealedDiffusionSimulation } from "./sealed-diffusion-simulation.js";

/** A synthetic Neumann cosine mode; exact cell averages, not a heat source. */
export function createSealedDiffusionCosineCase(
  building: unknown,
  scenario: unknown,
  conductivityWmK: number,
  axis: Axis,
  amplitudeK: number,
): SealedDiffusionSimulation {
  if (axis !== "x" && axis !== "y" && axis !== "z") {
    throw new RangeError("Invalid cosine axis.");
  }
  const validated = inspectScenario(scenario, building);
  const grid = createSealedMacGrid(building, validated);
  const mean = validated.roomTemperatures[0]!.temperatureK;
  if (!Number.isFinite(amplitudeK) || amplitudeK < 0 || amplitudeK >= mean) {
    throw new RangeError("Invalid cosine amplitude in K.");
  }
  if (amplitudeK === 0) {
    return new SealedDiffusionSimulation(building, validated, conductivityWmK);
  }
  const a = axis === "x" ? 0 : axis === "y" ? 1 : 2;
  const n = grid.shape[a];
  const angle = Math.PI / (2 * n);
  const averagedAmplitude = amplitudeK * (Math.sin(angle) / angle);
  const field = Float64Array.from(
    { length: grid.cellCount },
    (_, index) =>
      mean + averagedAmplitude * Math.cos((Math.PI * (grid.cellCoordinates(index)[a] + 0.5)) / n),
  );
  return new SealedDiffusionSimulation(building, validated, conductivityWmK, field);
}
