import { scenarioBuildingKey } from "../../domain/src/index.js";
import { createSealedMacGrid } from "../../mesh/src/index.js";
import {
  createSealedMacOperators,
  createSealedViscosity,
  projectSealedVelocityFastSeparable,
} from "../../physics/src/index.js";

type Profile = "linear-wall" | "curved-wall";
const AXES = ["x", "y", "z"] as const;
const DIRECTIONS = [0, 1, 2] as const;
const NU = 0.01;
const RHO = 1.2;
const AMPLITUDE = 0.05;
const DT = 1 / 512;
const PI = Math.PI;

function f(x: number): number {
  return Math.sin(PI * x) ** 4;
}

function fSecond(x: number): number {
  return 2 * PI ** 2 * (Math.cos(2 * PI * x) - Math.cos(4 * PI * x));
}

function gIntegral(y: number, profile: Profile): number {
  return profile === "linear-wall"
    ? -Math.cos(PI * y) / PI
    : y / 2 - Math.sin(2 * PI * y) / (4 * PI);
}

function gPrime(y: number, profile: Profile): number {
  return profile === "linear-wall" ? PI * Math.cos(PI * y) : PI * Math.sin(2 * PI * y);
}

function meanDifference(fn: (x: number) => number, j: number, h: number): number {
  return (fn((j + 1) * h) - fn(j * h)) / h;
}

function gridFor(n: number) {
  const building = {
    schemaVersion: 1,
    id: "manufactured-wall-viscosity",
    heightM: 1,
    rooms: [{ id: "room", xM: 0, yM: 0, widthM: 1, depthM: 1 }],
    openings: [],
  };
  return createSealedMacGrid(building, {
    schemaVersion: 1,
    buildingId: building.id,
    buildingKey: scenarioBuildingKey(building),
    roomTemperatures: [{ roomId: "room", temperatureK: 293.15 }],
    exteriorTemperatureK: 278.15,
    openingStates: [],
    mesh: { cellSizeM: 1 / n },
    time: { durationS: DT, maxStepS: DT },
  });
}

function stats() {
  return { count: 0, squares: 0, max: 0 };
}

function add(s: ReturnType<typeof stats>, error: number): void {
  if (!Number.isFinite(error)) throw new Error("Nonfinite manufactured viscosity error.");
  s.count++;
  s.squares += error ** 2;
  s.max = Math.max(s.max, Math.abs(error));
}

function summary(s: ReturnType<typeof stats>) {
  return {
    count: s.count,
    rmsMps2: s.count === 0 ? null : Math.sqrt(s.squares / s.count),
    maxMps2: s.max,
  };
}

function maxAbs(values: Float64Array): number {
  let maximum = 0;
  for (const v of values) maximum = Math.max(maximum, Math.abs(v));
  return maximum;
}

/** Analytic instantaneous viscous derivative, not a time-integrated CFD solution. */
function run(n: number, profile: Profile) {
  const grid = gridFor(n);
  const mac = createSealedMacOperators(grid);
  const u = mac.zeroFaceField();
  const exact = mac.zeroFaceField();
  const h = 1 / n;
  for (const axis of ["x", "z"] as const) {
    for (let i = 0; i < u[axis].length; i++) {
      const face = grid.faceInfo(axis, i);
      if (face.boundary === "sealed") continue;
      const [x, y, z] = face.coordinates;
      const normal = axis === "x" ? x : z;
      const tangent = axis === "x" ? z : x;
      const sign = axis === "x" ? 1 : -1;
      const fn = f(normal * h);
      const f2 = fSecond(normal * h);
      const d = meanDifference(f, tangent, h);
      const d2 = meanDifference(fSecond, tangent, h);
      const g = meanDifference((v) => gIntegral(v, profile), y, h);
      const g2 = meanDifference((v) => gPrime(v, profile), y, h);
      u[axis][i] = sign * AMPLITUDE * fn * d * g;
      exact[axis][i] = sign * AMPLITUDE * NU * (f2 * d * g + fn * d2 * g + fn * d * g2);
    }
  }
  const inputDivergencePerS = maxAbs(mac.divergence(u));
  const exactDerivativeDivergencePerS2 = maxAbs(mac.divergence(exact));
  if (inputDivergencePerS > 5e-11 || exactDerivativeDivergencePerS2 > 5e-11) {
    throw new Error("Manufactured face averages failed their independent divergence check.");
  }
  const viscosity = createSealedViscosity(grid, NU, RHO);
  const predicted = viscosity.step(u, DT);
  const projected = projectSealedVelocityFastSeparable(grid, predicted.velocity, DT, RHO, {
    absoluteToleranceCapPerS: 5e-11,
  });
  const globalRaw = stats();
  const globalProjected = stats();
  const regions = AXES.flatMap((axis, normal) =>
    (["y-wall", "other-wall", "interior"] as const).map((region) => {
      const raw = stats();
      const corrected = stats();
      for (let i = 0; i < u[axis].length; i++) {
        const face = grid.faceInfo(axis, i);
        if (face.boundary === "sealed") {
          if (predicted.velocity[axis][i] !== 0 || projected.velocity[axis][i] !== 0) {
            throw new Error("Manufactured viscosity leaked through a wall.");
          }
          continue;
        }
        const p = face.coordinates;
        const adjacent = (a: number) =>
          a === normal
            ? p[a]! === 1 || p[a]! === n - 1
            : p[a]! === 0 || p[a]! === n - 1;
        const category = adjacent(1)
          ? "y-wall"
          : DIRECTIONS.some(adjacent)
            ? "other-wall"
            : "interior";
        if (category !== region) continue;
        const reference = exact[axis][i]!;
        const eRaw = (predicted.velocity[axis][i]! - u[axis][i]!) / DT - reference;
        const eProjected = (projected.velocity[axis][i]! - u[axis][i]!) / DT - reference;
        add(raw, eRaw);
        add(corrected, eProjected);
        add(globalRaw, eRaw);
        add(globalProjected, eProjected);
      }
      return { axis, region, raw: summary(raw), projected: summary(corrected) };
    }),
  );
  return {
    profile,
    cellsPerAxis: n,
    cellSizeM: h,
    inputDivergencePerS,
    exactDerivativeDivergencePerS2,
    predictorDivergencePerS: predicted.diagnostics.maxFinalDivergencePerS,
    correctedDivergencePerS: projected.diagnostics.finalMaxDivergencePerS,
    residualPerS: projected.diagnostics.maxTrueResidualPerS,
    fftWorkUnits: projected.fftWorkUnits,
    raw: summary(globalRaw),
    projected: summary(globalProjected),
    regions,
  };
}

/** A controlled smooth-vs-curved tangential wall comparison, with no operator changes. */
export function runManufacturedWallViscosity() {
  const cellsPerAxis = [8, 16, 32] as const;
  const cases = (["linear-wall", "curved-wall"] as const).flatMap((profile) =>
    cellsPerAxis.map((n) => run(n, profile)),
  );
  return {
    schemaVersion: 1,
    model: "sealed-manufactured-wall-viscosity",
    acceptance: "diagnostic-only",
    viscosityM2S: NU,
    dtS: DT,
    cellsPerAxis,
    cases,
  };
}
