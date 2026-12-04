import { scenarioBuildingKey, type BuildingDocument } from "../../domain/src/index.js";
import {
  SealedConvectionSimulation,
  type ConvectionSnapshot,
  type SealedConvectionOptions,
} from "../../simulation/src/index.js";

type Grid = SealedConvectionSimulation["grid"];
type Triple = readonly [number, number, number];
type AxisIndex = 0 | 1 | 2;
const DIRECTIONS = [0, 1, 2] as const;
const AXES = ["x", "y", "z"] as const;
const RHO = 1.2;
const CV = 718;
const REFERENCE_K = 293.15;
const AMPLITUDE_K = 5;
const OPTIONS: SealedConvectionOptions = Object.freeze({
  conductivityWmK: 8.616,
  viscosityM2S: 0.01,
  referenceTemperatureK: REFERENCE_K,
  thermalExpansionPerK: 1 / REFERENCE_K,
  gravityMps2: 9.81,
});
const ENERGY_TOLERANCE = 1e-10;

interface Plan {
  readonly id: string;
  readonly dimensionsM: Triple;
  readonly shape: Triple;
  readonly cellSizeM: number;
  readonly durationS: number;
  readonly steps: number;
  readonly axis: AxisIndex;
  readonly amplitudeK: number;
  readonly meanK: number;
  readonly options: SealedConvectionOptions;
  readonly rest: boolean;
}

interface Observation {
  readonly temperatureK: Float64Array;
  readonly velocity: ConvectionSnapshot["velocity"];
}

function plans(): Plan[] {
  const box = {
    dimensionsM: [4, 3, 2.6] as const,
    shape: [6, 5, 4] as const,
    cellSizeM: 0.7,
    durationS: 1,
    steps: 8,
    axis: 0 as const,
    amplitudeK: AMPLITUDE_K,
    meanK: REFERENCE_K,
    options: OPTIONS,
    rest: false,
  };
  const result: Plan[] = [
    { ...box, id: "uniform-offset", meanK: REFERENCE_K + 5, amplitudeK: 0, rest: true },
    { ...box, id: "stable-stratification", axis: 2, amplitudeK: -5, rest: true },
    {
      ...box,
      id: "gravity-off",
      options: { ...OPTIONS, gravityMps2: 0 },
      rest: true,
    },
    {
      ...box,
      id: "reference-room",
      cellSizeM: 0.2,
      shape: [20, 15, 13],
      durationS: 0.125,
      steps: 2,
    },
  ];
  for (const n of [4, 8, 16]) {
    const cube = {
      ...box,
      dimensionsM: [1, 1, 1] as const,
      shape: [n, n, n] as const,
      cellSizeM: 1 / n,
    };
    result.push({
      ...cube,
      id: "initial-projection-" + n,
      durationS: 1 / 64,
      steps: 1,
      options: { ...OPTIONS, conductivityWmK: 0, viscosityM2S: 0 },
    });
    result.push({
      ...cube,
      id: "transient-space-" + n,
      durationS: 0.125,
      steps: 8,
    });
  }
  for (const steps of [8, 16, 32, 64, 128]) {
    result.push({ ...box, id: "transient-time-" + steps, steps });
  }
  return result;
}

function initialField(plan: Plan): Float64Array {
  const [nx, ny, nz] = plan.shape;
  const n = plan.shape[plan.axis];
  const angle = Math.PI / (2 * n);
  const amplitude = plan.amplitudeK * (Math.sin(angle) / angle);
  return Float64Array.from({ length: nx * ny * nz }, (_, i) => {
    const coordinate =
      plan.axis === 0
        ? i % nx
        : plan.axis === 1
          ? Math.floor(i / nx) % ny
          : Math.floor(i / (nx * ny));
    return plan.meanK + amplitude * Math.cos((Math.PI * (coordinate + 0.5)) / n);
  });
}

function requireCase(condition: boolean, plan: Plan, message: string): void {
  if (!condition) throw new Error(plan.id + ": " + message);
}

function checkState(plan: Plan, grid: Grid, s: ConvectionSnapshot, index: number) {
  const volume = plan.dimensionsM[0] * plan.dimensionsM[1] * plan.dimensionsM[2];
  const energy = RHO * CV * volume * plan.meanK;
  const dt = plan.durationS / plan.steps;
  const last = s.lastStep;
  requireCase(
    s.elapsedS === index * dt &&
      s.work.accepted === index &&
      s.work.attempts === index &&
      (index === 0 ? last === null : last?.dtS === dt),
    plan,
    "Physical schedule or unexpected retry.",
  );
  requireCase(
    s.massFlowKgS === 0 &&
      s.boundaryThermalPowerW === 0 &&
      Math.abs(s.massKg / (RHO * volume) - 1) <= ENERGY_TOLERANCE &&
      Math.abs(s.internalEnergyJ / energy - 1) <= ENERGY_TOLERANCE &&
      Math.abs(s.relativeEnergyError) <= ENERGY_TOLERANCE,
    plan,
    "Sealed mass or thermal energy balance.",
  );
  const b = s.mechanicalBalance;
  requireCase(
    Math.abs(b.errorJ) <=
      ENERGY_TOLERANCE * Math.max(b.initialKineticEnergyJ, s.kineticEnergyJ, b.absoluteExchangeJ),
    plan,
    "Mechanical energy accounting.",
  );
  // Worst-case accumulation of the admitted per-step scalar volume defect.
  const margin = (plan.meanK + Math.abs(plan.amplitudeK)) * index * 1e-10 + 1e-10;
  requireCase(
    s.minTemperatureK >= plan.meanK - Math.abs(plan.amplitudeK) - margin &&
      s.maxTemperatureK <= plan.meanK + Math.abs(plan.amplitudeK) + margin,
    plan,
    "Temperature extrema.",
  );
  if (last !== null) {
    requireCase(
      last.projection.finalMaxDivergencePerS <= 5e-11 &&
        last.maxFinalDualDivergencePerS <= 1e-10 &&
        last.momentum.maxCourant <= 1 &&
        last.thermalAdvection.maxCourant <= 1,
      plan,
      "Divergence or stability bound.",
    );
  }
  if (plan.rest) requireCase(s.maxAbsComponentMps <= 1e-10, plan, "Spurious motion.");
  let warmRiseMps = 0;
  let coldDescentMps = 0;
  for (const axis of AXES) {
    for (let i = 0; i < grid.faceCounts[axis]; i++) {
      const f = grid.faceInfo(axis, i);
      const value = s.velocity[axis][i]!;
      requireCase(Number.isFinite(value), plan, "Nonfinite velocity.");
      if (f.boundary === "sealed") requireCase(value === 0, plan, "Wall leakage.");
      if (axis === "z" && f.boundary === "interior") {
        if (f.centerM[0] < plan.dimensionsM[0] / 2) warmRiseMps = Math.max(warmRiseMps, value);
        else coldDescentMps = Math.min(coldDescentMps, value);
      }
    }
  }
  if (plan.options.pressureMethod === "separable-dct") {
    requireCase(
      s.work.pressureIterations === 0 &&
        s.work.pressureTransformTerms !== undefined &&
        s.lastAdvance.pressureTransformTerms !== undefined &&
        (index === 0 || last?.projection.transformTerms === s.lastAdvance.pressureTransformTerms),
      plan,
      "Direct pressure work accounting.",
    );
  }
  if (plan.options.pressureMethod === "separable-fft") {
    requireCase(
      s.work.pressureIterations === 0 &&
        s.work.pressureTransformTerms === undefined &&
        s.work.pressureFftWorkUnits !== undefined &&
        s.lastAdvance.pressureFftWorkUnits !== undefined &&
        (index === 0 || last?.projection.fftWorkUnits === s.lastAdvance.pressureFftWorkUnits),
      plan,
      "Fast pressure work accounting.",
    );
  }
  return {
    caseId: plan.id,
    cells: grid.cellCount,
    elapsedS: s.elapsedS,
    dtS: last?.dtS ?? 0,
    steps: s.work.accepted,
    minTemperatureK: s.minTemperatureK,
    maxTemperatureK: s.maxTemperatureK,
    meanTemperatureK: s.meanTemperatureK,
    energyErrorJ: s.energyErrorJ,
    relativeEnergyError: s.relativeEnergyError,
    kineticEnergyJ: s.kineticEnergyJ,
    mechanicalErrorJ: b.errorJ,
    maxComponentMps: s.maxAbsComponentMps,
    warmRiseMps,
    coldDescentMps,
    maxDivergencePerS: last?.projection.finalMaxDivergencePerS ?? 0,
    maxDualDivergencePerS: last?.maxFinalDualDivergencePerS ?? 0,
    maxCourant: Math.max(last?.momentum.maxCourant ?? 0, last?.thermalAdvection.maxCourant ?? 0),
    pressureIterations: s.work.pressureIterations,
    pressureFaceVisits: s.work.pressureFaceVisits,
    ...(s.work.pressureTransformTerms === undefined
      ? {}
      : { pressureTransformTerms: s.work.pressureTransformTerms }),
    ...(s.work.pressureFftWorkUnits === undefined
      ? {}
      : { pressureFftWorkUnits: s.work.pressureFftWorkUnits }),
  };
}

function runCase(plan: Plan, onSample?: (completedSteps: number) => void) {
  const [widthM, depthM, heightM] = plan.dimensionsM;
  const building: BuildingDocument = {
    schemaVersion: 1,
    id: "convection-benchmark",
    heightM,
    rooms: [{ id: "room", xM: 0, yM: 0, widthM, depthM }],
    openings: [],
  };
  const dtS = plan.durationS / plan.steps;
  const scenario = {
    schemaVersion: 1,
    buildingId: building.id,
    buildingKey: scenarioBuildingKey(building),
    roomTemperatures: [{ roomId: "room", temperatureK: plan.meanK }],
    exteriorTemperatureK: 278.15,
    openingStates: [],
    mesh: { cellSizeM: plan.cellSizeM },
    time: { durationS: plan.durationS, maxStepS: dtS },
  };
  const simulation = new SealedConvectionSimulation(
    building,
    scenario,
    plan.options,
    initialField(plan),
  );
  const grid = simulation.grid;
  requireCase(
    grid.shape.every((n, i) => n === plan.shape[i]),
    plan,
    "Unexpected grid shape.",
  );
  const rows = [];
  let snapshot = simulation.snapshot();
  for (let i = 0; i <= plan.steps; i++) {
    simulation.advanceTo(i * dtS);
    snapshot = simulation.snapshot();
    rows.push(checkState(plan, grid, snapshot, i));
    onSample?.(i);
  }
  if (!plan.rest) {
    const last = rows.at(-1)!;
    requireCase(
      last.warmRiseMps > 0 && last.coldDescentMps < 0,
      plan,
      "Missing buoyant circulation.",
    );
  }
  return { plan, grid, snapshot, rows };
}

type Case = ReturnType<typeof runCase>;

/** Exact face-averaged impermeable Helmholtz projection of F cos(pi*x) e_z on the unit cube. */
function initialAccelerationError(c: Case): number {
  const { grid, snapshot } = c;
  const force = (9.81 * AMPLITUDE_K) / REFERENCE_K;
  const [dx, , dz] = grid.spacingM;
  const angleX = (Math.PI * dx) / 2;
  const angleZ = (Math.PI * dz) / 2;
  const denominator = Math.cosh(Math.PI / 2);
  let squares = 0;
  let count = 0;
  for (const axis of AXES) {
    for (let i = 0; i < grid.faceCounts[axis]; i++) {
      const f = grid.faceInfo(axis, i);
      if (f.boundary === "sealed") continue;
      const [x, , z] = f.centerM;
      let exact = 0;
      if (axis === "x") {
        exact =
          (force *
            Math.sin(Math.PI * x) *
            Math.sinh(Math.PI * (z - 0.5)) *
            (Math.sinh(angleZ) / angleZ)) /
          denominator;
      } else if (axis === "z") {
        exact =
          force *
          Math.cos(Math.PI * x) *
          (1 - Math.cosh(Math.PI * (z - 0.5)) / denominator) *
          (Math.sin(angleX) / angleX);
      }
      squares += (snapshot.velocity[axis][i]! / c.plan.durationS - exact) ** 2;
      count++;
    }
  }
  return Math.sqrt(squares / count);
}

/** Restrict cell averages by volume and normal MAC speeds by aligned face area. */
function restrict(c: Case, target: Grid): Observation {
  const fine = c.grid;
  const factor = DIRECTIONS.map((a) => fine.shape[a] / target.shape[a]) as [number, number, number];
  if (factor.some((n) => !Number.isInteger(n) || n < 1)) throw new Error("Non-nested grid.");
  const temperatureK = new Float64Array(target.cellCount);
  for (let i = 0; i < target.cellCount; i++) {
    const p = target.cellCoordinates(i);
    let sum = 0;
    for (let z = 0; z < factor[2]; z++) {
      for (let y = 0; y < factor[1]; y++) {
        for (let x = 0; x < factor[0]; x++) {
          const index = fine.cellIndex(
            p[0] * factor[0] + x,
            p[1] * factor[1] + y,
            p[2] * factor[2] + z,
          );
          sum += c.snapshot.temperatureK[index]!;
        }
      }
    }
    temperatureK[i] = sum / (factor[0] * factor[1] * factor[2]);
  }
  const velocity = {
    x: new Float64Array(target.faceCounts.x),
    y: new Float64Array(target.faceCounts.y),
    z: new Float64Array(target.faceCounts.z),
  };
  for (const normal of DIRECTIONS) {
    const axis = AXES[normal];
    const tangents = DIRECTIONS.filter((a) => a !== normal);
    const a = tangents[0]!;
    const b = tangents[1]!;
    for (let i = 0; i < target.faceCounts[axis]; i++) {
      const p = target.faceInfo(axis, i).coordinates;
      let sum = 0;
      for (let j = 0; j < factor[a]; j++) {
        for (let k = 0; k < factor[b]; k++) {
          const q: [number, number, number] = [
            p[0] * factor[0],
            p[1] * factor[1],
            p[2] * factor[2],
          ];
          q[a] += j;
          q[b] += k;
          sum += c.snapshot.velocity[axis][fine.faceIndex(axis, ...q)]!;
        }
      }
      velocity[axis][i] = sum / (factor[a] * factor[b]);
    }
  }
  return { temperatureK, velocity };
}

function difference(a: Observation, b: Observation) {
  let temperatureSquares = 0;
  let velocitySquares = 0;
  let count = 0;
  for (let i = 0; i < a.temperatureK.length; i++) {
    temperatureSquares += (a.temperatureK[i]! - b.temperatureK[i]!) ** 2;
  }
  for (const axis of AXES) {
    for (let i = 0; i < a.velocity[axis].length; i++) {
      velocitySquares += (a.velocity[axis][i]! - b.velocity[axis][i]!) ** 2;
      count++;
    }
  }
  return {
    temperatureRmsK: Math.sqrt(temperatureSquares / a.temperatureK.length),
    velocityRmsMps: Math.sqrt(velocitySquares / count),
  };
}

function checkedRatios(errors: readonly number[], low: number, high: number, label: string) {
  const ratios = errors.slice(1).map((error, i) => errors[i]! / error);
  if (ratios.some((r) => !Number.isFinite(r) || r < low || r > high)) {
    throw new Error(label + " convergence regression: " + JSON.stringify({ errors, ratios }));
  }
  return ratios;
}

/** Fixed, versioned, bounded CPU verification suite. No I/O or wall-clock dependencies. */
export function runConvectionBenchmark() {
  const cases = plans().map((plan) => runCase(plan));
  const rows = cases.flatMap((c) => c.rows);
  const analytic = cases.filter((c) => c.plan.id.startsWith("initial-projection-"));
  const accelerationErrors = analytic.map(initialAccelerationError);
  const accelerationRatios = checkedRatios(accelerationErrors, 3.5, 4.5, "Initial projection");
  const temporal = cases.filter((c) => c.plan.id.startsWith("transient-time-"));
  const steps = temporal.map((c) => c.plan.steps);
  const temporalDifferences = temporal
    .slice(1)
    .map((c, i) => difference(temporal[i]!.snapshot, c.snapshot));
  const temperatureRatios = checkedRatios(
    temporalDifferences.map((d) => d.temperatureRmsK),
    1.8,
    2.2,
    "Transient temperature time",
  );
  const velocityRatios = checkedRatios(
    temporalDifferences.map((d) => d.velocityRmsMps),
    1.8,
    2.2,
    "Transient velocity time",
  );
  const spatial = cases.filter((c) => c.plan.id.startsWith("transient-space-"));
  const observations = spatial.map((c) => restrict(c, spatial[0]!.grid));
  const spatialDifferences = observations.slice(1).map((c, i) => difference(observations[i]!, c));
  const spatialTemperatureRatio =
    spatialDifferences[0]!.temperatureRmsK / spatialDifferences[1]!.temperatureRmsK;
  const spatialVelocityRatio =
    spatialDifferences[0]!.velocityRmsMps / spatialDifferences[1]!.velocityRmsMps;
  if (![spatialTemperatureRatio, spatialVelocityRatio].every(Number.isFinite)) {
    throw new Error("Invalid spatial diagnostic.");
  }
  return {
    schemaVersion: 1,
    model: "sealed-convection-boussinesq",
    metrics: {
      cases: cases.length,
      samples: rows.length,
      totalSubsteps: cases.reduce((sum, c) => sum + c.snapshot.work.accepted, 0),
      maxAbsRelativeEnergyError: Math.max(...rows.map((r) => Math.abs(r.relativeEnergyError))),
      maxDivergencePerS: Math.max(...rows.map((r) => r.maxDivergencePerS)),
      maxDualDivergencePerS: Math.max(...rows.map((r) => r.maxDualDivergencePerS)),
      maxCourant: Math.max(...rows.map((r) => r.maxCourant)),
      initialProjection: {
        cellsPerAxis: [4, 8, 16],
        accelerationErrorsMps2: accelerationErrors,
        accelerationRatios,
      },
      temporal: { steps, differences: temporalDifferences, temperatureRatios, velocityRatios },
      spatialTransient: {
        cellsPerAxis: [4, 8, 16],
        observationCellsPerAxis: 4,
        differences: spatialDifferences,
        spatialTemperatureRatio,
        spatialVelocityRatio,
        velocityTrend: spatialVelocityRatio > 1 ? "decreasing-differences" : "not-demonstrated",
        // No physical validation claim follows from self-refinement on three coarse grids.
        acceptance: "diagnostic-only",
      },
    },
    cases: cases.map((c) => ({ plan: c.plan, rows: c.rows })),
  };
}

export type TransientVelocitySuite = "baseline" | "matrix";

function positiveRatio(a: number, b: number): number | null {
  const ratio = a / b;
  return b > 0 && Number.isFinite(ratio) ? ratio : null;
}

function regionalVelocityDifferences(grid: Grid, observations: readonly Observation[]) {
  const [coarse, medium, fine] = observations;
  if (!coarse || !medium || !fine) throw new Error("Missing refinement observation.");
  return DIRECTIONS.flatMap((normal) => {
    const axis = AXES[normal];
    return [true, false].map((wallAdjacent) => {
      let count = 0;
      let firstSquares = 0;
      let secondSquares = 0;
      let dot = 0;
      for (let i = 0; i < grid.faceCounts[axis]; i++) {
        const face = grid.faceInfo(axis, i);
        if (face.boundary === "sealed") continue;
        const p = face.coordinates;
        const near = DIRECTIONS.some((a) =>
          a === normal
            ? p[a] === 1 || p[a] === grid.shape[a] - 1
            : p[a] === 0 || p[a] === grid.shape[a] - 1,
        );
        if (near !== wallAdjacent) continue;
        const first = medium.velocity[axis][i]! - coarse.velocity[axis][i]!;
        const second = fine.velocity[axis][i]! - medium.velocity[axis][i]!;
        firstSquares += first ** 2;
        secondSquares += second ** 2;
        dot += first * second;
        count++;
      }
      const firstRms = Math.sqrt(firstSquares / count);
      const secondRms = Math.sqrt(secondSquares / count);
      return {
        axis,
        region: wallAdjacent ? "wall-adjacent" : "interior",
        count,
        firstRmsMps: count === 0 ? null : firstRms,
        secondRmsMps: count === 0 ? null : secondRms,
        ratio: positiveRatio(firstRms, secondRms),
        differenceCosine: positiveRatio(dot, Math.sqrt(firstSquares * secondSquares)),
      };
    });
  });
}

/** Diagnostic-only self-refinement; preserve the original benchmark and all physical gates. */
export function runTransientVelocityRefinement(suite: TransientVelocitySuite = "matrix") {
  if (suite !== "baseline" && suite !== "matrix") {
    throw new RangeError("Unsupported transient velocity diagnostic suite.");
  }
  const specs = (["donor-cell", "fct-ssprk2"] as const).flatMap((scheme) =>
    [0.01, 0].flatMap((viscosityM2S) => [8, 16].map((steps) => ({ scheme, viscosityM2S, steps }))),
  );
  const families = (suite === "baseline" ? specs.slice(0, 1) : specs).map((spec) => {
    const cases = [4, 8, 16].map((n) =>
      runCase({
        id: [spec.scheme, spec.viscosityM2S, spec.steps, n].join("-"),
        dimensionsM: [1, 1, 1],
        shape: [n, n, n],
        cellSizeM: 1 / n,
        durationS: 0.125,
        steps: spec.steps,
        axis: 0,
        amplitudeK: AMPLITUDE_K,
        meanK: REFERENCE_K,
        options: {
          ...OPTIONS,
          viscosityM2S: spec.viscosityM2S,
          thermalAdvectionScheme: spec.scheme,
        },
        rest: false,
      }),
    );
    const grid = cases[0]!.grid;
    const observations = cases.map((c) => restrict(c, grid));
    const differences = observations.slice(1).map((c, i) => difference(observations[i]!, c));
    const first = differences[0]!;
    const second = differences[1]!;
    return {
      spec,
      observations,
      report: {
        ...spec,
        dtS: 0.125 / spec.steps,
        differences,
        temperatureRatio: positiveRatio(first.temperatureRmsK, second.temperatureRmsK),
        velocityRatio: positiveRatio(first.velocityRmsMps, second.velocityRmsMps),
        regions: regionalVelocityDifferences(grid, observations),
        cases: cases.map((c) => ({ plan: c.plan, rows: c.rows })),
      },
    };
  });
  const temporalChanges = families
    .filter((f) => f.spec.steps === 8)
    .flatMap((f) => {
      const finer = families.find(
        (candidate) =>
          candidate.spec.steps === 16 &&
          candidate.spec.scheme === f.spec.scheme &&
          candidate.spec.viscosityM2S === f.spec.viscosityM2S,
      );
      if (!finer) return [];
      return [4, 8, 16].map((cellsPerAxis, i) => ({
        scheme: f.spec.scheme,
        viscosityM2S: f.spec.viscosityM2S,
        cellsPerAxis,
        ...difference(f.observations[i]!, finer.observations[i]!),
      }));
    });
  return {
    schemaVersion: 1,
    model: "sealed-transient-velocity-refinement",
    acceptance: "diagnostic-only",
    suite,
    cellsPerAxis: [4, 8, 16],
    observationCellsPerAxis: 4,
    durationS: 0.125,
    families: families.map((f) => f.report),
    temporalChanges,
  };
}

export type FineTransientVelocitySuite = "smoke" | "spatial" | "direct-smoke" | "direct-spatial";

/** Bounded fine-grid pilot; all original physical checks and work limits remain active. */
export function runFineTransientVelocityPilot(suite: FineTransientVelocitySuite = "spatial") {
  if (
    suite !== "smoke" &&
    suite !== "spatial" &&
    suite !== "direct-smoke" &&
    suite !== "direct-spatial"
  ) {
    throw new RangeError("Unsupported fine transient velocity suite.");
  }
  const direct = suite === "direct-smoke" || suite === "direct-spatial";
  const spatial = suite === "spatial" || suite === "direct-spatial";
  const cellsPerAxis = spatial ? [4, 8, 16, 32] : [4, 8, 16];
  const steps = 32;
  const durationS = 0.125;
  const run = (n: number, requestedSteps: number) => {
    try {
      return runCase({
        id: direct
          ? ["fine-transient-dct", n, requestedSteps].join("-")
          : "fine-transient-fct-" + n,
        dimensionsM: [1, 1, 1],
        shape: [n, n, n],
        cellSizeM: 1 / n,
        durationS,
        steps: requestedSteps,
        axis: 0,
        amplitudeK: AMPLITUDE_K,
        meanK: REFERENCE_K,
        options: {
          ...OPTIONS,
          thermalAdvectionScheme: "fct-ssprk2",
          ...(direct ? { pressureMethod: "separable-dct" as const } : {}),
        },
        rest: false,
      });
    } catch (reason) {
      throw new Error(
        "Fine transient velocity pilot failed at n=" +
          n +
          ", steps=" +
          requestedSteps +
          ": " +
          String(reason),
        { cause: reason },
      );
    }
  };
  const cases = cellsPerAxis.map((n) => run(n, steps));
  const summarize = (group: readonly Case[], target: Grid) => {
    const observations = group.map((c) => restrict(c, target));
    const differences = observations.slice(1).map((c, i) => difference(observations[i]!, c));
    const first = differences[0]!;
    const second = differences[1]!;
    return {
      observationCellsPerAxis: target.shape[0],
      cellsPerAxis: group.map((c) => c.grid.shape[0]),
      differences,
      temperatureRatio: positiveRatio(first.temperatureRmsK, second.temperatureRmsK),
      velocityRatio: positiveRatio(first.velocityRmsMps, second.velocityRmsMps),
      regions: regionalVelocityDifferences(target, observations),
    };
  };
  const series = [summarize(cases.slice(0, 3), cases[0]!.grid)];
  if (spatial) {
    series.push(summarize(cases.slice(1), cases[0]!.grid));
    series.push(summarize(cases.slice(1), cases[1]!.grid));
  }
  const refined = suite === "direct-spatial" ? run(32, 64) : null;
  const temporalChanges =
    refined === null
      ? []
      : [cases[0]!.grid, cases[1]!.grid, cases[3]!.grid].map((target) => {
          const base = restrict(cases[3]!, target);
          const temporal = difference(base, restrict(refined, target));
          const spatialReference =
            target.shape[0] === 32 ? null : difference(restrict(cases[2]!, target), base);
          return {
            cellsPerAxis: 32,
            observationCellsPerAxis: target.shape[0],
            coarseDtS: durationS / steps,
            fineDtS: durationS / 64,
            ...temporal,
            spatial16To32: spatialReference,
            temporalToSpatialVelocityRatio:
              spatialReference === null
                ? null
                : positiveRatio(temporal.velocityRmsMps, spatialReference.velocityRmsMps),
          };
        });
  const observations = refined === null ? cases : [...cases, refined];
  return {
    schemaVersion: 1,
    model: "sealed-fine-transient-velocity-pilot",
    acceptance: "diagnostic-only",
    suite,
    cellsPerAxis,
    durationS,
    dtS: durationS / steps,
    steps,
    scheme: "fct-ssprk2",
    pressureMethod: direct ? "separable-dct" : "cg",
    viscosityM2S: OPTIONS.viscosityM2S,
    diffusionLengthM: Math.sqrt(0.01 * durationS),
    series,
    temporalChanges,
    cases: observations.map((c) => ({ plan: c.plan, rows: c.rows })),
  };
}

export type FastTransientVelocitySuite = "smoke" | "spatial";

export interface FastTransientProgress {
  readonly caseId: string;
  readonly completedSteps: number;
  readonly totalSteps: number;
}

/** Bounded n64 follow-up; identical physical coefficients and common binary step. */
export function runFastTransientVelocityCampaign(
  suite: FastTransientVelocitySuite = "spatial",
  onProgress?: (progress: FastTransientProgress) => void,
) {
  if (suite !== "smoke" && suite !== "spatial") {
    throw new RangeError("Unsupported fast transient velocity suite.");
  }
  const cellsPerAxis = suite === "smoke" ? [4, 8, 16] : [8, 16, 32, 64];
  const steps = suite === "smoke" ? 8 : 64;
  const dtS = 1 / 512;
  const durationS = steps * dtS;
  const run = (n: number, pressureMethod: "separable-fft" | "separable-dct") => {
    const id = ["fast-transient", pressureMethod, n, steps].join("-");
    let completed = 0;
    try {
      return runCase(
        {
          id,
          dimensionsM: [1, 1, 1],
          shape: [n, n, n],
          cellSizeM: 1 / n,
          durationS,
          steps,
          axis: 0,
          amplitudeK: AMPLITUDE_K,
          meanK: REFERENCE_K,
          options: { ...OPTIONS, thermalAdvectionScheme: "fct-ssprk2", pressureMethod },
          rest: false,
        },
        (completedSteps) => {
          completed = completedSteps;
          onProgress?.({ caseId: id, completedSteps, totalSteps: steps });
        },
      );
    } catch (reason) {
      throw new Error(id + " failed after " + completed + " checked steps: " + String(reason), {
        cause: reason,
      });
    }
  };

  // Complete the matched control before the expensive finest-grid case.
  const mediumN = suite === "smoke" ? 8 : 32;
  const dense = run(mediumN, "separable-dct");
  const cases = cellsPerAxis.map((n) => run(n, "separable-fft"));
  const fast = cases.find((c) => c.grid.shape[0] === mediumN)!;
  const matched = difference(dense.snapshot, fast.snapshot);
  // This is agreement between two implementations of the same discrete operator,
  // not a spatial convergence acceptance threshold.
  requireCase(
    matched.temperatureRmsK <= 1e-8 && matched.velocityRmsMps <= 1e-10,
    fast.plan,
    "Dense and FFT matched discrete fields differ.",
  );
  const summarize = (group: readonly Case[], target: Grid) => {
    const observations = group.map((c) => restrict(c, target));
    const differences = observations.slice(1).map((c, i) => difference(observations[i]!, c));
    return {
      observationCellsPerAxis: target.shape[0],
      cellsPerAxis: group.map((c) => c.grid.shape[0]),
      differences,
      temperatureRatio: positiveRatio(
        differences[0]!.temperatureRmsK,
        differences[1]!.temperatureRmsK,
      ),
      velocityRatio: positiveRatio(differences[0]!.velocityRmsMps, differences[1]!.velocityRmsMps),
      regions: regionalVelocityDifferences(target, observations),
    };
  };
  const series = [summarize(cases.slice(0, 3), cases[0]!.grid)];
  if (suite === "spatial") {
    series.push(summarize(cases.slice(1), cases[0]!.grid));
    series.push(summarize(cases.slice(1), cases[1]!.grid));
  }
  const all = [dense, ...cases];
  return {
    schemaVersion: 1,
    model: "sealed-fast-transient-velocity-campaign",
    acceptance: "diagnostic-only",
    suite,
    cellsPerAxis,
    durationS,
    dtS,
    steps,
    scheme: "fct-ssprk2",
    pressureMethod: "separable-fft",
    viscosityM2S: OPTIONS.viscosityM2S,
    diffusionLengthM: Math.sqrt(OPTIONS.viscosityM2S * durationS),
    series,
    matchedPressureMethods: { cellsPerAxis: mediumN, ...matched },
    metrics: {
      requestedSteps: all.length * steps,
      acceptedSteps: all.reduce((sum, c) => sum + c.snapshot.work.accepted, 0),
      maxDivergencePerS: Math.max(...all.flatMap((c) => c.rows.map((r) => r.maxDivergencePerS))),
      maxDualDivergencePerS: Math.max(
        ...all.flatMap((c) => c.rows.map((r) => r.maxDualDivergencePerS)),
      ),
      maxAbsRelativeEnergyError: Math.max(
        ...all.flatMap((c) => c.rows.map((r) => Math.abs(r.relativeEnergyError))),
      ),
    },
    cases: all.map((c) => ({ plan: c.plan, rows: c.rows })),
  };
}

export type FastTemporalVelocitySuite = "smoke" | "temporal";

/** Two common time steps, four nested grids; no imposed convergence rate. */
export function runFastTemporalVelocitySensitivity(
  suite: FastTemporalVelocitySuite = "temporal",
  onProgress?: (progress: FastTransientProgress) => void,
) {
  if (suite !== "smoke" && suite !== "temporal") {
    throw new RangeError("Unsupported fast temporal sensitivity suite.");
  }
  const cellsPerAxis = suite === "smoke" ? [4, 8, 16] : [8, 16, 32, 64];
  const coarseSteps = suite === "smoke" ? 4 : 64;
  const fineSteps = 2 * coarseSteps;
  const coarseDtS = 1 / 512;
  const fineDtS = coarseDtS / 2;
  const durationS = coarseSteps * coarseDtS;

  const run = (n: number, steps: number) => {
    const id = ["fast-temporal", n, steps].join("-");
    let completed = 0;
    try {
      return runCase(
        {
          id,
          dimensionsM: [1, 1, 1],
          shape: [n, n, n],
          cellSizeM: 1 / n,
          durationS,
          steps,
          axis: 0,
          amplitudeK: AMPLITUDE_K,
          meanK: REFERENCE_K,
          options: {
            ...OPTIONS,
            thermalAdvectionScheme: "fct-ssprk2",
            pressureMethod: "separable-fft",
          },
          rest: false,
        },
        (completedSteps) => {
          completed = completedSteps;
          onProgress?.({ caseId: id, completedSteps, totalSteps: steps });
        },
      );
    } catch (reason) {
      throw new Error(id + " failed after " + completed + " checked steps: " + String(reason), {
        cause: reason,
      });
    }
  };

  const paired = cellsPerAxis.map((n) => ({
    coarse: run(n, coarseSteps),
    fine: run(n, fineSteps),
  }));
  const finest = paired.at(-1)!;
  const next = paired.at(-2)!;
  // Common lower-resolution supports plus the native finest grid.
  const supports = [
    ...paired.slice(0, -1).map((pair) => pair.coarse.grid),
    finest.coarse.grid,
  ];
  const temporalChanges = paired.flatMap(({ coarse, fine }) =>
    supports
      .filter((target) => target.shape[0] <= coarse.grid.shape[0])
      .map((target) => ({
        cellsPerAxis: coarse.grid.shape[0],
        observationCellsPerAxis: target.shape[0],
        ...difference(restrict(coarse, target), restrict(fine, target)),
      })),
  );
  const spatialChanges = supports
    .filter((target) => target.shape[0] <= next.coarse.grid.shape[0])
    .map((target) => {
      const low = restrict(next.coarse, target);
      const high = restrict(finest.coarse, target);
      const lowFine = restrict(next.fine, target);
      const highFine = restrict(finest.fine, target);
      const coarseSpatial = difference(low, high);
      const fineSpatial = difference(lowFine, highFine);
      const highTemporal = difference(high, highFine);
      const lowTemporal = difference(low, lowFine);
      return {
        cellsPerAxis: [next.coarse.grid.shape[0], finest.coarse.grid.shape[0]],
        observationCellsPerAxis: target.shape[0],
        coarseSpatial,
        fineSpatial,
        highTemporal,
        lowTemporal,
        highTemporalToCoarseSpatialVelocityRatio: positiveRatio(
          highTemporal.velocityRmsMps,
          coarseSpatial.velocityRmsMps,
        ),
        highTemporalToCoarseSpatialTemperatureRatio: positiveRatio(
          highTemporal.temperatureRmsK,
          coarseSpatial.temperatureRmsK,
        ),
        fineToCoarseSpatialVelocityRatio: positiveRatio(
          fineSpatial.velocityRmsMps,
          coarseSpatial.velocityRmsMps,
        ),
        fineToCoarseSpatialTemperatureRatio: positiveRatio(
          fineSpatial.temperatureRmsK,
          coarseSpatial.temperatureRmsK,
        ),
      };
    });

  const spatialSeries = [
    { dtS: coarseDtS, cases: paired.map((pair) => pair.coarse) },
    { dtS: fineDtS, cases: paired.map((pair) => pair.fine) },
  ].flatMap(({ dtS, cases }) => {
    const group = cases.slice(-3);
    return supports
      .filter((target) => target.shape[0] <= group[0]!.grid.shape[0])
      .map((target) => {
        const observations = group.map((c) => restrict(c, target));
        const first = difference(observations[0]!, observations[1]!);
        const second = difference(observations[1]!, observations[2]!);
        return {
          dtS,
          observationCellsPerAxis: target.shape[0],
          cellsPerAxis: group.map((c) => c.grid.shape[0]),
          differences: [first, second],
          temperatureRatio: positiveRatio(first.temperatureRmsK, second.temperatureRmsK),
          velocityRatio: positiveRatio(first.velocityRmsMps, second.velocityRmsMps),
          regions: regionalVelocityDifferences(target, observations),
        };
      });
  });
  const all = paired.flatMap((pair) => [pair.coarse, pair.fine]);
  return {
    schemaVersion: 1,
    model: "sealed-fast-temporal-velocity-sensitivity",
    acceptance: "diagnostic-only",
    suite,
    cellsPerAxis,
    durationS,
    coarseDtS,
    fineDtS,
    coarseSteps,
    fineSteps,
    scheme: "fct-ssprk2",
    pressureMethod: "separable-fft",
    viscosityM2S: OPTIONS.viscosityM2S,
    temporalChanges,
    spatialChanges,
    spatialSeries,
    metrics: {
      requestedSteps: cellsPerAxis.length * (coarseSteps + fineSteps),
      acceptedSteps: all.reduce((sum, c) => sum + c.snapshot.work.accepted, 0),
      maxDivergencePerS: Math.max(...all.flatMap((c) => c.rows.map((r) => r.maxDivergencePerS))),
      maxDualDivergencePerS: Math.max(
        ...all.flatMap((c) => c.rows.map((r) => r.maxDualDivergencePerS)),
      ),
      maxAbsRelativeEnergyError: Math.max(
        ...all.flatMap((c) => c.rows.map((r) => Math.abs(r.relativeEnergyError))),
      ),
    },
    cases: all.map((c) => ({ plan: c.plan, rows: c.rows })),
  };
}
