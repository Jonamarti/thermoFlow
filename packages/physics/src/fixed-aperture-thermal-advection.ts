import type {
  Axis,
  FixedApertureMacGrid,
  FixedMultiApertureMacGrid,
} from "../../mesh/src/index.js";
import { DRY_AIR_CV_J_KG_K, DRY_AIR_DENSITY_KG_M3 } from "./air-reference.js";
import {
  type ApertureVolumeFlow,
  createFixedApertureMacOperators,
  createFixedMultiApertureMacOperators,
  type MixedApertureMacOperators,
  type OpenMacGrid,
  type OpeningVolumeFlow,
} from "./fixed-aperture-mac-operators.js";
import type { MacFaceField } from "./sealed-mac-operators.js";

const AXES = ["x", "y", "z"] as const;
const VOLUMETRIC_HEAT_CAPACITY = DRY_AIR_DENSITY_KG_M3 * DRY_AIR_CV_J_KG_K;
// Same numerical acceptance limits as the sealed donor-cell reference.
const DIVERGENCE_ABSOLUTE_PER_S = 1e-10;
const DIVERGENCE_RELATIVE = 1e-10;
const MAX_VOLUME_IMBALANCE_FRACTION = 1e-10;
const ENERGY_RELATIVE_TOLERANCE = 1e-12;

export interface ApertureThermalPowers {
  readonly grossInflowThermalPowerW: number;
  readonly grossOutflowThermalPowerW: number;
  /** Positive into the room, using absolute-temperature internal energy. */
  readonly boundaryThermalPowerW: number;
  /** Positive into the room, relative to the exterior reservoir temperature. */
  readonly boundarySensiblePowerW: number;
}

export interface FixedApertureAdvectionDiagnostics extends ApertureThermalPowers {
  readonly dtS: number;
  readonly maxCourant: number;
  readonly maxDivergencePerS: number;
  readonly maxVolumeImbalanceFraction: number;
  readonly volumeFlow: ApertureVolumeFlow;
  readonly inflowKgS: number;
  readonly outflowKgS: number;
  readonly netOutwardKgS: number;
  readonly initialEnergyJ: number;
  readonly internalEnergyJ: number;
  readonly boundaryThermalEnergyJ: number;
  readonly energyErrorJ: number;
  readonly relativeEnergyError: number;
  readonly minTemperatureK: number;
  readonly maxTemperatureK: number;
}

export interface FixedApertureAdvectionStep {
  readonly temperatureK: Float64Array;
  readonly diagnostics: FixedApertureAdvectionDiagnostics;
}

interface MixedApertureThermalAdvection<Grid extends OpenMacGrid> {
  readonly grid: Grid;
  readonly exteriorTemperatureK: number;
  readonly volumeFlow: ApertureVolumeFlow;
  readonly maxOutgoingRatePerS: number;
  readonly maxDivergencePerS: number;
  readonly maxCflStepS: number;
  readonly maxAllowedStepS: number;
  /** Instantaneous donor-cell internal-energy flux in the positive axis direction. */
  energyFluxWm2(temperatureK: Float64Array): MacFaceField;
  boundaryThermalPowers(temperatureK: Float64Array): ApertureThermalPowers;
  step(temperatureK: Float64Array, dtS: number): FixedApertureAdvectionStep;
}

export type FixedApertureThermalAdvection = MixedApertureThermalAdvection<FixedApertureMacGrid>;

export interface OpeningThermalPowers extends ApertureThermalPowers {
  readonly openingId: string;
}

export interface OpeningThermalEnergy extends OpeningThermalPowers {
  /** Positive into the room, over the accepted step. */
  readonly boundaryThermalEnergyJ: number;
}

export interface FixedMultiApertureAdvectionDiagnostics extends FixedApertureAdvectionDiagnostics {
  readonly volumeFlowByOpening: readonly OpeningVolumeFlow[];
  readonly thermalEnergyByOpening: readonly OpeningThermalEnergy[];
}

export interface FixedMultiApertureAdvectionStep extends FixedApertureAdvectionStep {
  readonly diagnostics: FixedMultiApertureAdvectionDiagnostics;
}

export interface FixedMultiApertureThermalAdvection
  extends MixedApertureThermalAdvection<FixedMultiApertureMacGrid> {
  readonly volumeFlowByOpening: readonly OpeningVolumeFlow[];
  boundaryThermalPowersByOpening(temperatureK: Float64Array): readonly OpeningThermalPowers[];
  step(temperatureK: Float64Array, dtS: number): FixedMultiApertureAdvectionStep;
}

type BoundaryPowerVisitor = (
  axis: Axis,
  index: number,
  outward: number,
  thermal: number,
  sensible: number,
) => void;

function finite(value: number): number {
  if (!Number.isFinite(value)) throw new RangeError("Nonfinite open thermal advection arithmetic.");
  return value === 0 ? 0 : value;
}

function positiveTemperature(value: number): number {
  if (!Number.isFinite(value) || value <= 0) throw new RangeError("Invalid temperature in K.");
  return value;
}

function maximumAbs(values: Float64Array): number {
  let maximum = 0;
  for (const value of values) maximum = Math.max(maximum, Math.abs(finite(value)));
  return maximum;
}

function boundedStep(rate: number, bound: number): number {
  if (rate === 0) return Infinity;
  const step = bound / rate;
  return step * rate > bound ? step * (1 - Number.EPSILON) : step;
}

function sumAdd(sum: number, correction: number, value: number): [number, number] {
  const term = finite(value - correction);
  const updated = finite(sum + term);
  return [updated, finite(updated - sum - term)];
}

function newPowerAccumulator() {
  return {
    grossInflowThermalPowerW: 0,
    grossOutflowThermalPowerW: 0,
    boundaryThermalPowerW: 0,
    boundarySensiblePowerW: 0,
    inCorrection: 0,
    outCorrection: 0,
    netCorrection: 0,
    sensibleCorrection: 0,
  };
}

type PowerAccumulator = ReturnType<typeof newPowerAccumulator>;

function addBoundaryPower(
  total: PowerAccumulator,
  outward: number,
  thermal: number,
  sensible: number,
): void {
  [total.boundaryThermalPowerW, total.netCorrection] = sumAdd(
    total.boundaryThermalPowerW,
    total.netCorrection,
    -thermal,
  );
  [total.boundarySensiblePowerW, total.sensibleCorrection] = sumAdd(
    total.boundarySensiblePowerW,
    total.sensibleCorrection,
    -sensible,
  );
  if (outward < 0) {
    [total.grossInflowThermalPowerW, total.inCorrection] = sumAdd(
      total.grossInflowThermalPowerW,
      total.inCorrection,
      -thermal,
    );
  } else {
    [total.grossOutflowThermalPowerW, total.outCorrection] = sumAdd(
      total.grossOutflowThermalPowerW,
      total.outCorrection,
      thermal,
    );
  }
}

function finishPowers(
  total: PowerAccumulator,
  exteriorTemperatureK: number,
  volumeFlow: ApertureVolumeFlow,
): ApertureThermalPowers {
  const {
    grossInflowThermalPowerW,
    grossOutflowThermalPowerW,
    boundaryThermalPowerW,
    boundarySensiblePowerW,
  } = total;
  const referencePower = finite(
    VOLUMETRIC_HEAT_CAPACITY * exteriorTemperatureK * volumeFlow.netOutwardM3S,
  );
  const powerIdentityError = finite(
    boundaryThermalPowerW - boundarySensiblePowerW + referencePower,
  );
  if (
    Math.abs(powerIdentityError) >
    ENERGY_RELATIVE_TOLERANCE *
      Math.max(grossInflowThermalPowerW, grossOutflowThermalPowerW, Math.abs(referencePower))
  ) {
    throw new RangeError("Advection failed absolute/sensible power identity.");
  }
  return Object.freeze({
    grossInflowThermalPowerW,
    grossOutflowThermalPowerW,
    boundaryThermalPowerW,
    boundarySensiblePowerW,
  });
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
    positiveTemperature(value);
    minimum = Math.min(minimum, value);
    maximum = Math.max(maximum, value);
    [energy, correction] = sumAdd(energy, correction, finite(capacity * value));
  }
  if (energy <= 0) throw new RangeError("Unrepresentable thermal energy.");
  return { minimum, maximum, energy };
}

/** Common donor update on a frozen, near-solenoidal carrier. */
function createMixedApertureThermalAdvection<Grid extends OpenMacGrid>(
  grid: Grid,
  op: MixedApertureMacOperators<Grid>,
  velocity: MacFaceField,
  exteriorTemperatureK: number,
) {
  const maxDivergencePerS = maximumAbs(op.divergence(velocity));
  const volumeFlow = op.boundaryVolumeFlow(velocity);
  const rates = op.zeroFaceField();
  // Capture actual boundary volume flux independently of cell update rates.
  // Allocate only axes containing an aperture; no third vertical boundary array.
  const boundaryQ: Partial<Record<Axis, Float64Array>> = {};
  const outgoing = new Float64Array(grid.cellCount);
  for (const [normal, axis] of AXES.entries()) {
    const distance = grid.spacingM[normal]!;
    for (let index = 0; index < rates[axis].length; index++) {
      const face = grid.faceInfo(axis, index);
      if (face.boundary === "solid") continue;
      const speed = velocity[axis][index]!;
      const rate = finite(speed / distance);
      if (speed !== 0 && rate === 0) throw new RangeError("Unrepresentable advection rate.");
      rates[axis][index] = rate;
      if (face.boundary === "aperture") {
        const flow = finite(speed * face.areaM2);
        if (speed !== 0 && flow === 0) throw new RangeError("Unrepresentable aperture flux.");
        let axisQ = boundaryQ[axis];
        if (axisQ === undefined) {
          axisQ = new Float64Array(grid.faceCounts[axis]);
          boundaryQ[axis] = axisQ;
        }
        axisQ[index] = flow;
      }
      const donor = rate > 0 ? face.minusCell : face.plusCell;
      if (donor !== null) outgoing[donor] = finite(outgoing[donor]! + Math.abs(rate));
    }
  }
  const maxOutgoingRatePerS = maximumAbs(outgoing);
  if (maxDivergencePerS > DIVERGENCE_ABSOLUTE_PER_S + DIVERGENCE_RELATIVE * maxOutgoingRatePerS) {
    throw new RangeError("Advection requires a near-solenoidal aperture velocity.");
  }
  const maxCflStepS = boundedStep(maxOutgoingRatePerS, 1);
  const maxAllowedStepS = Math.min(
    maxCflStepS,
    boundedStep(maxDivergencePerS, MAX_VOLUME_IMBALANCE_FRACTION),
  );
  const capacity = finite(VOLUMETRIC_HEAT_CAPACITY * grid.cellVolumeM3);
  if (capacity <= 0 || maxAllowedStepS <= 0) {
    throw new RangeError("Unrepresentable advection capacity or time bound.");
  }
  const inflowKgS = finite(DRY_AIR_DENSITY_KG_M3 * volumeFlow.inflowM3S);
  const outflowKgS = finite(DRY_AIR_DENSITY_KG_M3 * volumeFlow.outflowM3S);
  const netOutwardKgS = finite(DRY_AIR_DENSITY_KG_M3 * volumeFlow.netOutwardM3S);

  function powers(field: Float64Array, visit?: BoundaryPowerVisitor): ApertureThermalPowers {
    const total = newPowerAccumulator();
    for (const axis of AXES) {
      const axisQ = boundaryQ[axis];
      if (axisQ === undefined) continue;
      for (let i = 0; i < axisQ.length; i++) {
        const flow = axisQ[i]!;
        if (flow === 0) continue;
        const face = grid.faceInfo(axis, i);
        const outward = finite(face.minusCell === null ? -flow : flow);
        const donor = outward > 0 ? (face.minusCell ?? face.plusCell) : null;
        const temperature = donor === null ? exteriorTemperatureK : field[donor]!;
        const thermal = finite(VOLUMETRIC_HEAT_CAPACITY * outward * temperature);
        const sensible = finite(
          VOLUMETRIC_HEAT_CAPACITY * outward * (temperature - exteriorTemperatureK),
        );
        addBoundaryPower(total, outward, thermal, sensible);
        visit?.(axis, i, outward, thermal, sensible);
      }
    }
    return finishPowers(total, exteriorTemperatureK, volumeFlow);
  }

  const advection: MixedApertureThermalAdvection<Grid> = Object.freeze({
    grid,
    exteriorTemperatureK,
    volumeFlow,
    maxOutgoingRatePerS,
    maxDivergencePerS,
    maxCflStepS,
    maxAllowedStepS,
    energyFluxWm2(field: Float64Array): MacFaceField {
      summarize(field, grid.cellCount, capacity);
      const flux = op.zeroFaceField();
      for (const axis of AXES) {
        for (let i = 0; i < rates[axis].length; i++) {
          const rate = rates[axis][i]!;
          if (rate === 0) continue;
          const face = grid.faceInfo(axis, i);
          const donor = rate > 0 ? face.minusCell : face.plusCell;
          const temperature = donor === null ? exteriorTemperatureK : field[donor]!;
          const q = face.boundary === "aperture" ? boundaryQ[axis]![i]! : rate * grid.cellVolumeM3;
          const powerW = finite(VOLUMETRIC_HEAT_CAPACITY * q * temperature);
          flux[axis][i] = finite(powerW / face.areaM2);
        }
      }
      return flux;
    },
    boundaryThermalPowers(field: Float64Array): ApertureThermalPowers {
      summarize(field, grid.cellCount, capacity);
      return powers(field);
    },
    step(field: Float64Array, dtS: number): FixedApertureAdvectionStep {
      if (!Number.isFinite(dtS) || dtS < 0 || dtS > maxAllowedStepS) {
        throw new RangeError("Invalid or unstable open advection time step.");
      }
      const maxCourant = finite(dtS * maxOutgoingRatePerS);
      const imbalance = finite(dtS * maxDivergencePerS);
      if (maxCourant > 1 || imbalance > MAX_VOLUME_IMBALANCE_FRACTION) {
        throw new RangeError("Advection CFL or volume imbalance exceeded.");
      }
      const before = summarize(field, grid.cellCount, capacity);
      const boundary = powers(field);
      const next = new Float64Array(field);
      if (dtS > 0) {
        for (let i = 0; i < next.length; i++) {
          const retained = 1 - dtS * outgoing[i]!;
          if (retained < 0) throw new RangeError("Negative advection retention weight.");
          next[i] = finite(retained * field[i]!);
        }
        for (const axis of AXES) {
          for (let i = 0; i < rates[axis].length; i++) {
            const rate = rates[axis][i]!;
            if (rate === 0) continue;
            const face = grid.faceInfo(axis, i);
            const donor = rate > 0 ? face.minusCell : face.plusCell;
            const receiver = rate > 0 ? face.plusCell : face.minusCell;
            if (receiver === null) continue;
            const temperature = donor === null ? exteriorTemperatureK : field[donor]!;
            const transfer = finite(dtS * Math.abs(rate) * temperature);
            next[receiver] = finite(next[receiver]! + transfer);
          }
        }
      }
      const after = summarize(next, grid.cellCount, capacity);
      const boundaryThermalEnergyJ = finite(dtS * boundary.boundaryThermalPowerW);
      const energyErrorJ = finite(after.energy - before.energy - boundaryThermalEnergyJ);
      const relativeEnergyError = finite(energyErrorJ / before.energy);
      const minimum =
        inflowKgS > 0 ? Math.min(before.minimum, exteriorTemperatureK) : before.minimum;
      const maximum =
        inflowKgS > 0 ? Math.max(before.maximum, exteriorTemperatureK) : before.maximum;
      const extremaMargin = finite((imbalance + 64 * Number.EPSILON) * maximum);
      if (
        Math.abs(relativeEnergyError) > ENERGY_RELATIVE_TOLERANCE ||
        minimum - after.minimum > extremaMargin ||
        after.maximum - maximum > extremaMargin
      ) {
        throw new RangeError("Open advection failed energy or extrema verification.");
      }
      const diagnostics: FixedApertureAdvectionDiagnostics = Object.freeze({
        ...boundary,
        dtS: dtS === 0 ? 0 : dtS,
        maxCourant,
        maxDivergencePerS,
        maxVolumeImbalanceFraction: imbalance,
        volumeFlow,
        inflowKgS,
        outflowKgS,
        netOutwardKgS,
        initialEnergyJ: before.energy,
        internalEnergyJ: after.energy,
        boundaryThermalEnergyJ,
        energyErrorJ,
        relativeEnergyError,
        minTemperatureK: after.minimum,
        maxTemperatureK: after.maximum,
      });
      return Object.freeze({ temperatureK: next, diagnostics });
    },
  });
  return {
    advection,
    visitBoundaryPowers(field: Float64Array, visit: BoundaryPowerVisitor): ApertureThermalPowers {
      summarize(field, grid.cellCount, capacity);
      return powers(field, visit);
    },
  };
}

/** Frozen, near-solenoidal carrier; first-order conservative transport, not wall diffusion. */
export function createFixedApertureThermalAdvection(
  grid: FixedApertureMacGrid,
  velocity: MacFaceField,
  exteriorTemperatureK: number,
): FixedApertureThermalAdvection {
  positiveTemperature(exteriorTemperatureK);
  const op = createFixedApertureMacOperators(grid);
  return createMixedApertureThermalAdvection(grid, op, velocity, exteriorTemperatureK).advection;
}

/** One common exterior temperature, with distinct per-window energy and volume ledgers. */
export function createFixedMultiApertureThermalAdvection(
  grid: FixedMultiApertureMacGrid,
  velocity: MacFaceField,
  exteriorTemperatureK: number,
): FixedMultiApertureThermalAdvection {
  positiveTemperature(exteriorTemperatureK);
  const op = createFixedMultiApertureMacOperators(grid);
  const volumeFlowByOpening = op.boundaryVolumeFlowByOpening(velocity);
  const base = createMixedApertureThermalAdvection(grid, op, velocity, exteriorTemperatureK);

  function boundaryThermalPowersByOpening(
    field: Float64Array,
  ): readonly OpeningThermalPowers[] {
    const totals = new Map(grid.apertures.map((a) => [a.openingId, newPowerAccumulator()]));
    const global = base.visitBoundaryPowers(field, (axis, index, outward, thermal, sensible) => {
      const owner = grid.apertureForFace(axis, index);
      const total = owner === null ? undefined : totals.get(owner.openingId);
      if (total === undefined) throw new Error("Missing aperture thermal owner.");
      addBoundaryPower(total, outward, thermal, sensible);
    });
    const reports = volumeFlowByOpening.map((flow) =>
      Object.freeze({
        openingId: flow.openingId,
        ...finishPowers(totals.get(flow.openingId)!, exteriorTemperatureK, flow),
      }),
    );
    // Independently accumulated whole-boundary powers must match grouped sums.
    for (const key of [
      "grossInflowThermalPowerW",
      "grossOutflowThermalPowerW",
      "boundaryThermalPowerW",
      "boundarySensiblePowerW",
    ] as const) {
      let sum = 0;
      let correction = 0;
      let scale = Math.max(global.grossInflowThermalPowerW, global.grossOutflowThermalPowerW);
      for (const report of reports) {
        [sum, correction] = sumAdd(sum, correction, report[key]);
        scale = Math.max(scale, Math.abs(report[key]));
      }
      if (Math.abs(finite(sum - global[key])) > ENERGY_RELATIVE_TOLERANCE * scale) {
        throw new RangeError("Advection failed per-opening thermal power balance.");
      }
    }
    return Object.freeze(reports);
  }

  return Object.freeze({
    ...base.advection,
    volumeFlowByOpening,
    boundaryThermalPowersByOpening,
    step(field: Float64Array, dtS: number): FixedMultiApertureAdvectionStep {
      const result = base.advection.step(field, dtS);
      const thermalEnergyByOpening = Object.freeze(
        boundaryThermalPowersByOpening(field).map((report) =>
          Object.freeze({
            ...report,
            boundaryThermalEnergyJ: finite(result.diagnostics.dtS * report.boundaryThermalPowerW),
          }),
        ),
      );
      return Object.freeze({
        ...result,
        diagnostics: Object.freeze({
          ...result.diagnostics,
          volumeFlowByOpening,
          thermalEnergyByOpening,
        }),
      });
    },
  });
}
