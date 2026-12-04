import {
  ADIABATIC_THERMAL_BOUNDARIES,
  scenarioBuildingKey,
  THERMAL_SURFACES,
  type BuildingDocument,
  type ThermalBoundarySet,
} from "../../domain/src/index.js";
import {
  SealedConvectionSimulation,
  type ConvectionSnapshot,
  type ThermalAdvectionScheme,
} from "../../simulation/src/index.js";

const AXES = ["x", "y", "z"] as const;
const WIDTH = 4;
const DEPTH = 3;
const HEIGHT = 2.6;
const RHO = 1.2;
const CV = 718;
const K = 8.616;
const NU = 0.01;
const T0 = 293.15;
const EXTERIOR = 278.15;
const H = 3;
const GRAVITY = 9.81;
const ALPHA = K / (RHO * CV);
const MASS = RHO * WIDTH * DEPTH * HEIGHT;
const CAPACITY = MASS * CV;
const DURATION_S = 4;
const SAMPLE_S = 0.5;
const MESHES = [
  { id: "coarse", cellSizeM: 0.7, dtS: 1 / 16, cells: 120 },
  { id: "fine", cellSizeM: 0.35, dtS: 1 / 16, cells: 864 },
  { id: "fine-half-step", cellSizeM: 0.35, dtS: 1 / 32, cells: 864 },
] as const;

type Grid = SealedConvectionSimulation["grid"];
type Plan = (typeof MESHES)[number];
export type RobinCoolingSuite = "coarse" | "refinement";

function requireCase(condition: boolean, message: string): void {
  if (!condition) throw new Error("Robin cooling: " + message);
}

function close(value: number, expected: number, tolerance: number): boolean {
  return Number.isFinite(value) && Math.abs(value - expected) <= tolerance;
}

function conductance(grid: Grid): number {
  return 1 / (grid.spacingM[0] / (2 * K) + 1 / H);
}

/** Independent 1D cell-centered finite-volume recurrence with one Robin wall. */
function referenceStep(old: readonly number[], dx: number, dtS: number): number[] {
  const conductance = 1 / (dx / (2 * K) + 1 / H);
  return old.map((t, i) => {
    const low = i === 0 ? 0 : old[i - 1]! - t;
    const high = i === old.length - 1 ? 0 : old[i + 1]! - t;
    const wall = i === 0 ? (conductance * (EXTERIOR - t)) / (RHO * CV * dx) : 0;
    return t + dtS * ((ALPHA / dx ** 2) * (low + high) + wall);
  });
}

function observe(
  grid: Grid,
  s: ConvectionSnapshot,
  step: number,
  dtS: number,
  heatJ: number,
  gravityMps2: number,
  reference: readonly number[],
  referenceHeatJ: number,
) {
  requireCase(
    s.elapsedS === step * dtS && s.work.accepted === step && s.work.attempts === step,
    "Physical schedule.",
  );
  const last = s.lastStep;
  requireCase(step === 0 ? last === null : last?.dtS === dtS, "Actual step.");
  requireCase(
    s.massFlowKgS === 0 && close(s.massKg, MASS, 1e-10),
    "Mass or impermeability.",
  );
  requireCase(
    Math.abs(s.relativeEnergyError) <= 1e-10 &&
      close(s.internalEnergyJ - s.initialEnergyJ, heatJ, 1e-6) &&
      close(s.netBoundaryEnergyJ, heatJ, 1e-8) &&
      close(s.meanTemperatureK, T0 + heatJ / CAPACITY, 1e-8),
    "Heat accounting.",
  );
  const balance = s.mechanicalBalance;
  requireCase(
    Math.abs(balance.errorJ) <=
      1e-10 * Math.max(balance.initialKineticEnergyJ, s.kineticEnergyJ, balance.absoluteExchangeJ),
    "Mechanical balance.",
  );
  if (last !== null) {
    requireCase(
      last.projection.finalMaxDivergencePerS <= 5e-11 &&
        last.maxFinalDualDivergencePerS <= 1e-10 &&
        last.momentum.maxCourant <= 1 &&
        last.thermalAdvection.maxCourant <= 1,
      "Divergence or stability bound.",
    );
  }
  requireCase(
    s.surfacePowerW.xMin <= 0 &&
      s.surfaceEnergyJ.xMin <= 0 &&
      close(s.surfaceEnergyJ.xMin, heatJ, 1e-8),
    "Cooling sign or ledger.",
  );
  for (const surface of THERMAL_SURFACES) {
    if (surface === "xMin") continue;
    requireCase(
      s.surfacePowerW[surface] === 0 && s.surfaceEnergyJ[surface] === 0,
      "Adiabatic surface: " + surface,
    );
  }

  const [nx, ny, nz] = grid.shape;
  const profileK = Array<number>(nx).fill(0);
  let wallPowerW = 0;
  let maxReferenceTemperatureErrorK = 0;
  const area = grid.spacingM[1] * grid.spacingM[2];
  const g = conductance(grid);
  for (let i = 0; i < grid.cellCount; i++) {
    const t = s.temperatureK[i]!;
    const x = grid.cellCoordinates(i)[0];
    requireCase(
      Number.isFinite(t) && t >= EXTERIOR - 1e-6 && t <= T0 + 1e-6,
      "Temperature range.",
    );
    profileK[x] = profileK[x]! + t / (ny * nz);
    if (x === 0) wallPowerW += g * (EXTERIOR - t) * area;
    if (gravityMps2 === 0) {
      maxReferenceTemperatureErrorK = Math.max(
        maxReferenceTemperatureErrorK,
        Math.abs(t - reference[x]!),
      );
    }
  }
  requireCase(close(s.surfacePowerW.xMin, wallPowerW, 1e-8), "Independent Robin power.");
  if (gravityMps2 === 0) {
    requireCase(
      maxReferenceTemperatureErrorK <= 1e-8 &&
        close(s.netBoundaryEnergyJ, referenceHeatJ, 1e-6) &&
        s.maxAbsComponentMps <= 1e-10,
      "Independent 1D control.",
    );
  }

  let coldDescentMps = 0;
  let warmRiseMps = 0;
  for (const axis of AXES) {
    for (let i = 0; i < grid.faceCounts[axis]; i++) {
      const face = grid.faceInfo(axis, i);
      const value = s.velocity[axis][i]!;
      requireCase(Number.isFinite(value), "Nonfinite velocity.");
      if (face.boundary === "sealed") requireCase(value === 0, "Wall leakage.");
      if (axis === "z" && face.boundary === "interior") {
        if (face.centerM[0] < WIDTH / 2) coldDescentMps = Math.min(coldDescentMps, value);
        else warmRiseMps = Math.max(warmRiseMps, value);
      }
    }
  }

  return {
    elapsedS: s.elapsedS,
    cells: grid.cellCount,
    minTemperatureK: s.minTemperatureK,
    maxTemperatureK: s.maxTemperatureK,
    meanTemperatureK: s.meanTemperatureK,
    nearWallMeanK: profileK[0]!,
    farWallMeanK: profileK[nx - 1]!,
    profileK,
    maxComponentMps: s.maxAbsComponentMps,
    kineticEnergyJ: s.kineticEnergyJ,
    coldDescentMps,
    warmRiseMps,
    wallPowerW: s.surfacePowerW.xMin,
    independentWallPowerW: wallPowerW,
    netEnergyJ: s.netBoundaryEnergyJ,
    energyErrorJ: s.energyErrorJ,
    relativeEnergyError: s.relativeEnergyError,
    mechanicalErrorJ: balance.errorJ,
    massKg: s.massKg,
    massFlowKgS: s.massFlowKgS,
    maxDivergencePerS: last?.projection.finalMaxDivergencePerS ?? 0,
    maxDualDivergencePerS: last?.maxFinalDualDivergencePerS ?? 0,
    maxCourant: Math.max(last?.momentum.maxCourant ?? 0, last?.thermalAdvection.maxCourant ?? 0),
    accepted: s.work.accepted,
    attempts: s.work.attempts,
    pressureIterations: s.work.pressureIterations,
    pressureFaceVisits: s.work.pressureFaceVisits,
    referenceTemperatureErrorK: gravityMps2 === 0 ? maxReferenceTemperatureErrorK : null,
    referenceHeatErrorJ: gravityMps2 === 0 ? s.netBoundaryEnergyJ - referenceHeatJ : null,
  };
}

function runCase(plan: Plan, gravityMps2: number, thermalAdvectionScheme: ThermalAdvectionScheme) {
  const building: BuildingDocument = {
    schemaVersion: 1,
    id: "robin-cooling-room",
    heightM: HEIGHT,
    rooms: [{ id: "room", xM: 0, yM: 0, widthM: WIDTH, depthM: DEPTH }],
    openings: [],
  };
  const boundaries: ThermalBoundarySet = {
    schemaVersion: 1,
    surfaces: {
      ...ADIABATIC_THERMAL_BOUNDARIES.surfaces,
      xMin: { kind: "exchange", exteriorTemperatureK: EXTERIOR, coefficientWm2K: H },
    },
  };
  const scenario = {
    schemaVersion: 1,
    buildingId: building.id,
    buildingKey: scenarioBuildingKey(building),
    roomTemperatures: [{ roomId: "room", temperatureK: T0 }],
    exteriorTemperatureK: EXTERIOR,
    openingStates: [],
    mesh: { cellSizeM: plan.cellSizeM },
    time: { durationS: DURATION_S, maxStepS: plan.dtS },
  };
  const simulation = new SealedConvectionSimulation(
    building,
    scenario,
    {
      thermalAdvectionScheme,
      conductivityWmK: K,
      viscosityM2S: NU,
      referenceTemperatureK: T0,
      thermalExpansionPerK: 1 / T0,
      gravityMps2,
    },
    undefined,
    undefined,
    {},
    boundaries,
  );
  const grid = simulation.grid;
  requireCase(grid.cellCount === plan.cells, "Unexpected mesh.");
  let heatJ = 0;
  let referenceHeatJ = 0;
  let reference = Array<number>(grid.shape[0]).fill(T0);
  const rows = [];
  for (let i = 0; i <= DURATION_S / plan.dtS; i++) {
    simulation.advanceTo(i * plan.dtS);
    const snapshot = simulation.snapshot();
    const previousHeatJ = heatJ;
    heatJ += snapshot.lastStep?.surfaceEnergyJ.xMin ?? 0;
    requireCase(heatJ <= previousHeatJ, "Monotone extracted heat.");
    if (i > 0 && gravityMps2 === 0) {
      referenceHeatJ +=
        plan.dtS * conductance(grid) * DEPTH * HEIGHT * (EXTERIOR - reference[0]!);
      reference = referenceStep(reference, grid.spacingM[0], plan.dtS);
    }
    const row = observe(
      grid,
      snapshot,
      i,
      plan.dtS,
      heatJ,
      gravityMps2,
      reference,
      referenceHeatJ,
    );
    if (i % (SAMPLE_S / plan.dtS) === 0) rows.push(row);
  }
  const final = rows.at(-1)!;
  requireCase(
    final.netEnergyJ < 0 && final.nearWallMeanK < final.farWallMeanK,
    "Missing exterior cooling layer.",
  );
  if (gravityMps2 > 0) {
    requireCase(
      final.coldDescentMps < -1e-10 && final.warmRiseMps > 1e-10,
      "Missing natural circulation.",
    );
  }
  return { plan, gravityMps2, shape: grid.shape, spacingM: grid.spacingM, final, rows };
}

/** Fixed-horizon controlled room cooling; not calibrated building predictions. */
export function runRobinCoolingBenchmark(
  thermalAdvectionScheme: ThermalAdvectionScheme = "donor-cell",
  suite: RobinCoolingSuite = "refinement",
) {
  if (thermalAdvectionScheme !== "donor-cell" && thermalAdvectionScheme !== "fct-ssprk2") {
    throw new RangeError("Unsupported Robin cooling thermal scheme.");
  }
  if (suite !== "coarse" && suite !== "refinement") {
    throw new RangeError("Unsupported Robin cooling suite.");
  }
  const plans = suite === "coarse" ? MESHES.slice(0, 1) : MESHES;
  const cases = plans.flatMap((plan) =>
    [0, GRAVITY].map((gravity) => runCase(plan, gravity, thermalAdvectionScheme)),
  );
  return {
    schemaVersion: 1,
    model: "sealed-multicell-robin-cooling",
    comparisonStatus: "fixed-time-only",
    configuration: {
      thermalAdvectionScheme,
      suite,
      dimensionsM: [WIDTH, DEPTH, HEIGHT],
      densityKgM3: RHO,
      heatCapacityJKgK: CV,
      conductivityWmK: K,
      viscosityM2S: NU,
      diffusivityM2S: ALPHA,
      prandtl: NU / ALPHA,
      initialTemperatureK: T0,
      exteriorTemperatureK: EXTERIOR,
      exchangeCoefficientWm2K: H,
      cooledSurface: "xMin",
      durationS: DURATION_S,
      sampleIntervalS: SAMPLE_S,
      coefficients: "synthetic",
    },
    cases,
  };
}
