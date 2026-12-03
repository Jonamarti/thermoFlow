import {
  ADIABATIC_THERMAL_BOUNDARIES,
  scenarioBuildingKey,
  THERMAL_SURFACES,
  type BuildingDocument,
  type ThermalBoundarySet,
  type ThermalSurface,
} from "../../domain/src/index.js";
import {
  SealedConvectionSimulation,
  type ConvectionSnapshot,
  type SealedConvectionOptions,
} from "../../simulation/src/index.js";

const AXES = ["x", "y", "z"] as const;
const WIDTH = 4;
const DEPTH = 3;
const HEIGHT = 2.6;
const RHO = 1.2;
const CV = 718;
const REFERENCE = 293.15;
const DT = 1 / 16;
const K = 8.616;
const NU = 0.01;
const GRAVITY = 9.81;
const HOT = REFERENCE + 10;
const COLD = REFERENCE - 10;
const EXTERIOR = 278.15;
const H = 3;
const CAPACITY = RHO * CV * WIDTH * DEPTH * HEIGHT;
const ALPHA = K / (RHO * CV);

interface Plan {
  readonly id: string;
  readonly boundaries: ThermalBoundarySet;
  readonly gravityMps2: number;
  readonly steps: number;
  readonly oneCell?: boolean;
  readonly profile?: "stable" | "unstable";
}

function conditions(surfaces: Partial<ThermalBoundarySet["surfaces"]>): ThermalBoundarySet {
  return {
    schemaVersion: 1,
    surfaces: { ...ADIABATIC_THERMAL_BOUNDARIES.surfaces, ...surfaces },
  };
}

function plans(): readonly Plan[] {
  const lateral = conditions({
    xMin: { kind: "temperature", temperatureK: HOT },
    xMax: { kind: "temperature", temperatureK: COLD },
  });
  return [
    { id: "adiabatic", boundaries: conditions({}), gravityMps2: GRAVITY, steps: 32 },
    {
      id: "prescribed-flux",
      boundaries: conditions({
        floor: { kind: "flux", fluxWm2: 50 },
        ceiling: { kind: "flux", fluxWm2: -10 },
      }),
      gravityMps2: 0,
      steps: 32,
    },
    {
      id: "robin-one-cell",
      boundaries: conditions({
        xMin: { kind: "exchange", exteriorTemperatureK: EXTERIOR, coefficientWm2K: H },
      }),
      gravityMps2: 0,
      steps: 32,
      oneCell: true,
    },
    { id: "lateral-gravity-off", boundaries: lateral, gravityMps2: 0, steps: 32 },
    { id: "lateral-buoyant", boundaries: lateral, gravityMps2: GRAVITY, steps: 32 },
    {
      id: "vertical-stable",
      boundaries: conditions({
        floor: { kind: "temperature", temperatureK: COLD },
        ceiling: { kind: "temperature", temperatureK: HOT },
      }),
      gravityMps2: GRAVITY,
      steps: 64,
      profile: "stable",
    },
    {
      id: "vertical-unstable",
      boundaries: conditions({
        floor: { kind: "temperature", temperatureK: HOT },
        ceiling: { kind: "temperature", temperatureK: COLD },
      }),
      gravityMps2: GRAVITY,
      steps: 64,
      profile: "unstable",
    },
  ];
}

function requireCase(condition: boolean, plan: Plan, message: string): void {
  if (!condition) throw new Error(plan.id + ": " + message);
}

function close(value: number, expected: number, absoluteTolerance: number): boolean {
  return Number.isFinite(value) && Math.abs(value - expected) <= absoluteTolerance;
}

function zeroSurfaceValues(): Record<ThermalSurface, number> {
  return { xMin: 0, xMax: 0, yMin: 0, yMax: 0, floor: 0, ceiling: 0 };
}

type Grid = SealedConvectionSimulation["grid"];

function initialField(plan: Plan): Float64Array {
  const [nx, ny, nz] = plan.oneCell ? [1, 1, 1] : [6, 5, 4];
  return Float64Array.from({ length: nx! * ny! * nz! }, (_, i) => {
    if (plan.profile === undefined) return REFERENCE;
    const x = ((i % nx!) + 0.5) / nx!;
    const z = (Math.floor(i / (nx! * ny!)) + 0.5) / nz!;
    const slope = plan.profile === "stable" ? 1 : -1;
    return (
      REFERENCE + slope * 20 * (z - 0.5) + 0.05 * Math.cos(Math.PI * x) * Math.sin(Math.PI * z)
    );
  });
}

/** Independent one-dimensional finite-volume reference for the gravity-disabled lateral case. */
function lateralReference(old: readonly number[], dx: number): number[] {
  const coefficient = (DT * ALPHA) / (dx * dx);
  return old.map((t, i) => {
    const low = i === 0 ? 2 * (HOT - t) : old[i - 1]! - t;
    const high = i === old.length - 1 ? 2 * (COLD - t) : old[i + 1]! - t;
    return t + coefficient * (low + high);
  });
}

function checkState(
  plan: Plan,
  grid: Grid,
  s: ConvectionSnapshot,
  index: number,
  ledger: Record<ThermalSurface, number>,
) {
  const last = s.lastStep;
  requireCase(
    s.elapsedS === index * DT &&
      s.work.accepted === index &&
      s.work.attempts === index &&
      (index === 0 ? last === null : last?.dtS === DT),
    plan,
    "Physical schedule.",
  );
  requireCase(
    s.massFlowKgS === 0 &&
      close(s.massKg, RHO * WIDTH * DEPTH * HEIGHT, 1e-10) &&
      Math.abs(s.relativeEnergyError) <= 1e-10,
    plan,
    "Mass or thermal energy balance.",
  );
  const b = s.mechanicalBalance;
  requireCase(
    Math.abs(b.errorJ) <=
      1e-10 * Math.max(b.initialKineticEnergyJ, s.kineticEnergyJ, b.absoluteExchangeJ),
    plan,
    "Mechanical balance.",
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
  for (const surface of THERMAL_SURFACES) {
    ledger[surface] += last?.surfaceEnergyJ[surface] ?? 0;
    requireCase(
      Number.isFinite(s.surfacePowerW[surface]) &&
        close(s.surfaceEnergyJ[surface], ledger[surface], 1e-8),
      plan,
      "Surface ledger: " + surface,
    );
  }
  const net = THERMAL_SURFACES.reduce((sum, surface) => sum + ledger[surface], 0);
  requireCase(close(s.netBoundaryEnergyJ, net, 1e-8), plan, "Net heat ledger.");
  requireCase(
    close(s.internalEnergyJ - s.initialEnergyJ, net, 1e-6),
    plan,
    "Independent energy residual.",
  );
  let warmRiseMps = 0;
  let coldDescentMps = 0;
  for (const axis of AXES) {
    for (let i = 0; i < grid.faceCounts[axis]; i++) {
      const f = grid.faceInfo(axis, i);
      const value = s.velocity[axis][i]!;
      requireCase(Number.isFinite(value), plan, "Nonfinite velocity.");
      if (f.boundary === "sealed") requireCase(value === 0, plan, "Wall leakage.");
      if (axis === "z" && f.boundary === "interior") {
        if (f.centerM[0] < WIDTH / 2) warmRiseMps = Math.max(warmRiseMps, value);
        else coldDescentMps = Math.min(coldDescentMps, value);
      }
    }
  }
  const profileK = Array<number>(grid.shape[2]).fill(0);
  for (let i = 0; i < grid.cellCount; i++) {
    const t = s.temperatureK[i]!;
    requireCase(Number.isFinite(t) && t > 0, plan, "Invalid temperature.");
    const z = grid.cellCoordinates(i)[2];
    profileK[z] = profileK[z]! + t / (grid.shape[0] * grid.shape[1]);
  }
  if (plan.id === "adiabatic" || plan.gravityMps2 === 0) {
    requireCase(s.maxAbsComponentMps <= 1e-10, plan, "Spurious motion.");
  }
  if (plan.id === "adiabatic") {
    requireCase(
      close(s.meanTemperatureK, REFERENCE, 1e-10) && net === 0,
      plan,
      "Adiabatic invariant.",
    );
  }
  if (plan.id === "prescribed-flux") {
    requireCase(
      close(s.surfaceEnergyJ.floor, 600 * s.elapsedS, 1e-8) &&
        close(s.surfaceEnergyJ.ceiling, -120 * s.elapsedS, 1e-8) &&
        close(s.meanTemperatureK, REFERENCE + (480 * s.elapsedS) / CAPACITY, 1e-8),
      plan,
      "Independent imposed flux reference.",
    );
  }
  if (plan.id === "robin-one-cell") {
    const conductance = (DEPTH * HEIGHT) / (WIDTH / (2 * K) + 1 / H);
    const exact = EXTERIOR + (REFERENCE - EXTERIOR) * (1 - (DT * conductance) / CAPACITY) ** index;
    requireCase(close(s.temperatureK[0]!, exact, 1e-8), plan, "Independent Robin recurrence.");
    requireCase(
      close(s.netBoundaryEnergyJ, CAPACITY * (exact - REFERENCE), 1e-6),
      plan,
      "Independent Robin heat.",
    );
  }
  return {
    caseId: plan.id,
    elapsedS: s.elapsedS,
    cells: grid.cellCount,
    minTemperatureK: s.minTemperatureK,
    maxTemperatureK: s.maxTemperatureK,
    meanTemperatureK: s.meanTemperatureK,
    profileK,
    kineticEnergyJ: s.kineticEnergyJ,
    maxComponentMps: s.maxAbsComponentMps,
    warmRiseMps,
    coldDescentMps,
    netPowerW: s.boundaryThermalPowerW,
    netEnergyJ: s.netBoundaryEnergyJ,
    surfacePowerW: s.surfacePowerW,
    surfaceEnergyJ: s.surfaceEnergyJ,
    energyErrorJ: s.energyErrorJ,
    relativeEnergyError: s.relativeEnergyError,
    maxDivergencePerS: last?.projection.finalMaxDivergencePerS ?? 0,
    maxDualDivergencePerS: last?.maxFinalDualDivergencePerS ?? 0,
    maxCourant: Math.max(last?.momentum.maxCourant ?? 0, last?.thermalAdvection.maxCourant ?? 0),
  };
}

function runCase(plan: Plan) {
  const building: BuildingDocument = {
    schemaVersion: 1,
    id: "thermal-experiment-room",
    heightM: HEIGHT,
    rooms: [{ id: "room", xM: 0, yM: 0, widthM: WIDTH, depthM: DEPTH }],
    openings: [],
  };
  const options: SealedConvectionOptions = {
    conductivityWmK: K,
    viscosityM2S: NU,
    referenceTemperatureK: REFERENCE,
    thermalExpansionPerK: 1 / REFERENCE,
    gravityMps2: plan.gravityMps2,
  };
  const scenario = {
    schemaVersion: 1,
    buildingId: building.id,
    buildingKey: scenarioBuildingKey(building),
    roomTemperatures: [{ roomId: "room", temperatureK: REFERENCE }],
    exteriorTemperatureK: EXTERIOR,
    openingStates: [],
    mesh: { cellSizeM: plan.oneCell ? 4 : 0.7 },
    time: { durationS: plan.steps * DT, maxStepS: DT },
  };
  const simulation = new SealedConvectionSimulation(
    building,
    scenario,
    options,
    initialField(plan),
    undefined,
    {},
    plan.boundaries,
  );
  const grid = simulation.grid;
  requireCase(grid.cellCount === (plan.oneCell ? 1 : 120), plan, "Unexpected mesh.");
  const ledger = zeroSurfaceValues();
  let reference = Array<number>(grid.shape[0]).fill(REFERENCE);
  const rows = [];
  for (let i = 0; i <= plan.steps; i++) {
    simulation.advanceTo(i * DT);
    const snapshot = simulation.snapshot();
    rows.push(checkState(plan, grid, snapshot, i, ledger));
    if (plan.id === "lateral-gravity-off") {
      if (i > 0) reference = lateralReference(reference, grid.spacingM[0]);
      for (let c = 0; c < grid.cellCount; c++) {
        requireCase(
          close(snapshot.temperatureK[c]!, reference[grid.cellCoordinates(c)[0]]!, 1e-8),
          plan,
          "Independent lateral diffusion recurrence.",
        );
      }
    }
  }
  const final = rows.at(-1)!;
  if (plan.id === "lateral-buoyant") {
    requireCase(
      final.warmRiseMps > 1e-10 && final.coldDescentMps < -1e-10,
      plan,
      "Missing natural circulation.",
    );
  }
  return { plan, shape: grid.shape, rows };
}

/** Fixed CPU suite: independent discrete references plus diagnostic-only vertical comparisons. */
export function runThermalBoundaryBenchmark() {
  const cases = plans().map(runCase);
  const rows = cases.flatMap((c) => c.rows);
  return {
    schemaVersion: 1,
    model: "sealed-thermal-boundary-convection",
    configuration: {
      dimensionsM: [WIDTH, DEPTH, HEIGHT],
      densityKgM3: RHO,
      heatCapacityJKgK: CV,
      conductivityWmK: K,
      viscosityM2S: NU,
      referenceTemperatureK: REFERENCE,
      gravityMps2: GRAVITY,
      dtS: DT,
      prandtl: NU / ALPHA,
      verticalRayleigh: (GRAVITY * 20 * HEIGHT ** 3) / (REFERENCE * NU * ALPHA),
      coefficients: "synthetic",
    },
    metrics: {
      cases: cases.length,
      samples: rows.length,
      totalSubsteps: cases.reduce((sum, c) => sum + c.plan.steps, 0),
      maxAbsEnergyErrorJ: Math.max(...rows.map((r) => Math.abs(r.energyErrorJ))),
      maxAbsRelativeEnergyError: Math.max(...rows.map((r) => Math.abs(r.relativeEnergyError))),
      maxDivergencePerS: Math.max(...rows.map((r) => r.maxDivergencePerS)),
      maxDualDivergencePerS: Math.max(...rows.map((r) => r.maxDualDivergencePerS)),
      maxCourant: Math.max(...rows.map((r) => r.maxCourant)),
      verticalComparison: "diagnostic-only",
    },
    cases,
  };
}
