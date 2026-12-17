import type { FixedMultiApertureMacGrid } from "../../mesh/src/index.js";
import { DRY_AIR_DENSITY_KG_M3 } from "../../physics/src/index.js";
import type {
  FixedMultiApertureConvectionStepDiagnostics,
  OpeningStepBalance,
} from "./fixed-aperture-convection-step.js";

const RHO = DRY_AIR_DENSITY_KG_M3;
const RELATIVE_TOLERANCE = 1e-10;
const KEYS = [
  "grossInflowM3",
  "grossOutflowM3",
  "netOutwardM3",
  "netOutwardKg",
  "apertureThermalEnergyJ",
  "grossInflowThermalEnergyJ",
  "grossOutflowThermalEnergyJ",
] as const;
type Key = (typeof KEYS)[number];
type Totals = Record<Key, number>;
type Sum = readonly [number, number];

interface Entry {
  readonly openingId: string;
  readonly values: Readonly<Totals>;
  readonly corrections: Readonly<Totals>;
}

export interface OpeningLedger {
  readonly entries: readonly Entry[];
  readonly globalInflowHeat: Sum;
  readonly globalOutflowHeat: Sum;
}

export interface OpeningClockBalance extends OpeningStepBalance {
  readonly grossInflowKg: number;
  readonly grossOutflowKg: number;
  readonly grossInflowThermalEnergyJ: number;
  readonly grossOutflowThermalEnergyJ: number;
}

type GlobalBalance = Omit<OpeningStepBalance, "openingId"> & {
  readonly volumeRoundoffToleranceM3: number;
};

function finite(value: number): number {
  if (!Number.isFinite(value)) throw new RangeError("Nonfinite opening clock arithmetic.");
  return value === 0 ? 0 : value;
}

function zeros(): Totals {
  return Object.fromEntries(KEYS.map((key) => [key, 0])) as Totals;
}

function sumAdd(sum: number, correction: number, value: number): Sum {
  const term = finite(value - correction);
  const updated = finite(sum + term);
  return [updated, finite(updated - sum - term)];
}

function sumEntries(entries: readonly Entry[], key: Key): number {
  let sum = 0;
  let correction = 0;
  for (const entry of entries) {
    [sum, correction] = sumAdd(sum, correction, entry.values[key]);
  }
  return sum;
}

export function emptyOpeningLedger(grid: FixedMultiApertureMacGrid): OpeningLedger {
  return Object.freeze({
    entries: Object.freeze(
      grid.apertures.map(({ openingId }) =>
        Object.freeze({
          openingId,
          values: Object.freeze(zeros()),
          corrections: Object.freeze(zeros()),
        }),
      ),
    ),
    globalInflowHeat: Object.freeze([0, 0] as const),
    globalOutflowHeat: Object.freeze([0, 0] as const),
  });
}

export function openingBalances(ledger: OpeningLedger): readonly OpeningClockBalance[] {
  return Object.freeze(
    ledger.entries.map(({ openingId, values }) =>
      Object.freeze({
        openingId,
        ...values,
        grossInflowKg: finite(RHO * values.grossInflowM3),
        grossOutflowKg: finite(RHO * values.grossOutflowM3),
      }),
    ),
  );
}

function verify(ledger: OpeningLedger, global: GlobalBalance): void {
  const { entries, globalInflowHeat, globalOutflowHeat } = ledger;
  const volumeTolerance = global.volumeRoundoffToleranceM3;
  const heatScale = Math.max(globalInflowHeat[0], globalOutflowHeat[0]);
  for (const entry of entries) {
    const v = entry.values;
    const localHeatScale = Math.max(v.grossInflowThermalEnergyJ, v.grossOutflowThermalEnergyJ);
    if (
      Math.abs(finite(v.grossOutflowM3 - v.grossInflowM3 - v.netOutwardM3)) > volumeTolerance ||
      Math.abs(finite(v.netOutwardKg - RHO * v.netOutwardM3)) > RHO * volumeTolerance ||
      Math.abs(
        finite(
          v.grossInflowThermalEnergyJ - v.grossOutflowThermalEnergyJ - v.apertureThermalEnergyJ,
        ),
      ) >
        RELATIVE_TOLERANCE * localHeatScale
    ) {
      throw new RangeError("Cumulative individual opening balance failed.");
    }
  }
  for (const key of ["grossInflowM3", "grossOutflowM3", "netOutwardM3"] as const) {
    if (Math.abs(finite(sumEntries(entries, key) - global[key])) > volumeTolerance) {
      throw new RangeError("Cumulative grouped opening volume balance failed.");
    }
  }
  if (
    Math.abs(finite(sumEntries(entries, "netOutwardKg") - global.netOutwardKg)) >
    RHO * volumeTolerance
  ) {
    throw new RangeError("Cumulative grouped opening mass balance failed.");
  }
  if (
    Math.abs(
      finite(sumEntries(entries, "apertureThermalEnergyJ") - global.apertureThermalEnergyJ),
    ) >
      RELATIVE_TOLERANCE * heatScale ||
    Math.abs(finite(sumEntries(entries, "grossInflowThermalEnergyJ") - globalInflowHeat[0])) >
      RELATIVE_TOLERANCE * heatScale ||
    Math.abs(finite(sumEntries(entries, "grossOutflowThermalEnergyJ") - globalOutflowHeat[0])) >
      RELATIVE_TOLERANCE * heatScale ||
    Math.abs(finite(globalInflowHeat[0] - globalOutflowHeat[0] - global.apertureThermalEnergyJ)) >
      RELATIVE_TOLERANCE * heatScale
  ) {
    throw new RangeError("Cumulative grouped opening thermal balance failed.");
  }
}

/** Called only for accepted local candidates; old entries and sums are never mutated. */
export function addOpeningLedger(
  old: OpeningLedger,
  d: FixedMultiApertureConvectionStepDiagnostics,
  global: GlobalBalance,
): OpeningLedger {
  const steps = d.balanceByOpening;
  const heat = d.thermalAdvection.thermalEnergyByOpening;
  if (steps.length !== old.entries.length || heat.length !== old.entries.length) {
    throw new Error("Opening clock ledger size mismatch.");
  }
  const entries = old.entries.map((entry, i) => {
    const step = steps[i]!;
    const powers = heat[i]!;
    if (entry.openingId !== step.openingId || step.openingId !== powers.openingId) {
      throw new Error("Opening clock ledger ID mismatch.");
    }
    const increments: Totals = {
      grossInflowM3: step.grossInflowM3,
      grossOutflowM3: step.grossOutflowM3,
      netOutwardM3: step.netOutwardM3,
      netOutwardKg: step.netOutwardKg,
      apertureThermalEnergyJ: step.apertureThermalEnergyJ,
      grossInflowThermalEnergyJ: finite(d.dtS * powers.grossInflowThermalPowerW),
      grossOutflowThermalEnergyJ: finite(d.dtS * powers.grossOutflowThermalPowerW),
    };
    const values = zeros();
    const corrections = zeros();
    for (const key of KEYS) {
      [values[key], corrections[key]] = sumAdd(
        entry.values[key],
        entry.corrections[key],
        increments[key],
      );
    }
    return Object.freeze({
      openingId: entry.openingId,
      values: Object.freeze(values),
      corrections: Object.freeze(corrections),
    });
  });
  const result = Object.freeze({
    entries: Object.freeze(entries),
    globalInflowHeat: Object.freeze(
      sumAdd(...old.globalInflowHeat, d.dtS * d.thermalAdvection.grossInflowThermalPowerW),
    ),
    globalOutflowHeat: Object.freeze(
      sumAdd(...old.globalOutflowHeat, d.dtS * d.thermalAdvection.grossOutflowThermalPowerW),
    ),
  });
  verify(result, global);
  return result;
}
