import type { SealedMacGrid, Vector3 } from "../../mesh/src/index.js";
import {
  createSealedMomentumAdvection,
  createSealedViscosity,
  DRY_AIR_DENSITY_KG_M3,
  type MomentumMixingDiagnostics,
} from "../../physics/src/index.js";
import type { ConvectionSnapshot } from "./sealed-convection-simulation.js";

const AXES = ["x", "y", "z"] as const;

export interface VelocityDissipationDiagnostics {
  readonly interpretation: "isolated-frozen-snapshot";
  readonly elapsedS: number;
  readonly momentum: MomentumMixingDiagnostics;
  readonly viscosityProbeDtS: number;
  readonly viscousKineticEnergyRateW: Vector3;
  readonly totalViscousKineticEnergyRateW: number;
  readonly viscousProbeEnergyChangeJ: number;
  readonly numericalToViscousDissipation: readonly [number | null, number | null, number | null];
  readonly totalNumericalToViscousDissipation: number | null;
}

function finite(value: number): number {
  if (!Number.isFinite(value)) throw new RangeError("Nonfinite velocity dissipation arithmetic.");
  return value === 0 ? 0 : value;
}

function ratio(numerical: number, viscousRate: number): number | null {
  return viscousRate < 0 ? finite(numerical / -viscousRate) : null;
}

/** Isolated operator observations on the same field, never an accepted coupled step. */
export function diagnoseConvectionVelocityDissipation(
  grid: SealedMacGrid,
  snapshot: ConvectionSnapshot,
): VelocityDissipationDiagnostics {
  const density = DRY_AIR_DENSITY_KG_M3;
  const field = snapshot.velocity;
  const momentum = createSealedMomentumAdvection(grid, field, density).diagnoseNumericalMixing(
    field,
  );
  const viscosity = createSealedViscosity(grid, snapshot.configuration.viscosityM2S, density);
  const dt = Math.min(snapshot.requestedMaxStepS, viscosity.maxStableStepS);
  if (!Number.isFinite(dt) || dt <= 0) throw new RangeError("Invalid viscosity diagnostic step.");
  const probe = viscosity.step(field, dt);
  const mass = density * grid.cellVolumeM3;
  const rates: [number, number, number] = [0, 0, 0];
  const ratios: [number | null, number | null, number | null] = [null, null, null];
  for (const [component, axis] of AXES.entries()) {
    let sum = 0;
    let correction = 0;
    for (let i = 0; i < field[axis].length; i++) {
      const value = field[axis][i]!;
      const derivative = finite((probe.velocity[axis][i]! - value) / dt);
      const power = finite(mass * value * derivative);
      const adjusted = finite(power - correction);
      const updated = finite(sum + adjusted);
      correction = finite(updated - sum - adjusted);
      sum = updated;
    }
    rates[component] = sum;
    ratios[component] = ratio(
      momentum.interiorDissipationW[component]! +
        momentum.constraintAdjacentDissipationW[component]!,
      sum,
    );
  }
  const total = finite(rates[0] + rates[1] + rates[2]);
  return Object.freeze({
    interpretation: "isolated-frozen-snapshot",
    elapsedS: snapshot.elapsedS,
    momentum,
    viscosityProbeDtS: dt,
    viscousKineticEnergyRateW: Object.freeze(rates),
    totalViscousKineticEnergyRateW: total,
    viscousProbeEnergyChangeJ: probe.diagnostics.kineticEnergyChangeJ,
    numericalToViscousDissipation: Object.freeze(ratios),
    totalNumericalToViscousDissipation: ratio(
      momentum.totalInteriorDissipationW + momentum.totalConstraintAdjacentDissipationW,
      total,
    ),
  });
}
