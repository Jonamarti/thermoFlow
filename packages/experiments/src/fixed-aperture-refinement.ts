import { scenarioBuildingKey } from "../../domain/src/index.js";
import {
  diagnoseFixedMultiApertureHeightProfiles,
  FixedApertureConvectionSimulation,
  FixedMultiApertureConvectionSimulation,
  type FixedApertureConvectionSnapshot,
  type FixedMultiApertureConvectionSnapshot,
  type FixedMultiApertureConvectionStepper,
} from "../../simulation/src/index.js";

type Grid = FixedApertureConvectionSimulation["grid"];
type MultiGrid = FixedMultiApertureConvectionStepper["grid"];
type OpenGrid = Grid | MultiGrid;
type Fields = Pick<FixedApertureConvectionSnapshot, "temperatureK" | "velocity">;
type Axis = "x" | "y" | "z";
const AXES = ["x", "y", "z"] as const;
const OPTIONS = Object.freeze({
  conductivityWmK: 8.616,
  viscosityM2S: 0.05,
  thermalExpansionPerK: 0.01,
  gravityMps2: 10,
});
const STEPS = [1 / 64, 1 / 128] as const;
const ROOM_M = [2, 1, 2] as const;

function finite(value: number): number {
  if (!Number.isFinite(value)) throw new RangeError("Nonfinite aperture refinement metric.");
  return value === 0 ? 0 : value;
}

function requireCase(condition: boolean, message: string): void {
  if (!condition) throw new RangeError(message);
}

function checkArray(field: Float64Array, count: number): void {
  requireCase(
    field instanceof Float64Array && field.length === count,
    "Invalid refinement field shape.",
  );
  for (const value of field) finite(value);
}

function apertures(grid: OpenGrid) {
  return "apertures" in grid ? grid.apertures : [grid.aperture];
}

function openingId(grid: OpenGrid, axis: Axis, index: number): string | undefined {
  if ("apertures" in grid) return grid.apertureForFace(axis, index)?.openingId;
  return grid.aperture.openingId;
}

function nestedRatios(support: OpenGrid, source: OpenGrid): [number, number, number] {
  const coarseOpenings = apertures(support);
  const fineOpenings = apertures(source);
  requireCase(
    support.buildingKey === source.buildingKey &&
      support.roomId === source.roomId &&
      coarseOpenings.length === fineOpenings.length &&
      coarseOpenings.every((a, i) => {
        const b = fineOpenings[i]!;
        return (
          a.openingId === b.openingId &&
          a.wallId === b.wallId &&
          a.axis === b.axis &&
          a.tangentAxis === b.tangentAxis &&
          a.outwardSign === b.outwardSign
        );
      }) &&
      support.lengthsM.every((value, i) => value === source.lengthsM[i]) &&
      support.originM.every((value, i) => value === source.originM[i]),
    "Refinement requires identical geometry and aperture ownership.",
  );
  const r: [number, number, number] = [
    source.shape[0] / support.shape[0],
    source.shape[1] / support.shape[1],
    source.shape[2] / support.shape[2],
  ];
  requireCase(
    r.every((value) => Number.isSafeInteger(value) && value >= 1),
    "Refinement requires nested integer grids.",
  );
  for (const [i, a] of coarseOpenings.entries()) {
    const b = fineOpenings[i]!;
    const normal = a.axis === "x" ? 0 : 1;
    const tangent = 1 - normal;
    requireCase(
      a.facePlaneIndex * r[normal] === b.facePlaneIndex &&
        a.tangentStartIndex * r[tangent]! === b.tangentStartIndex &&
        a.tangentEndIndex * r[tangent]! === b.tangentEndIndex &&
        a.zStartIndex * r[2] === b.zStartIndex &&
        a.zEndIndex * r[2] === b.zEndIndex,
      "Refinement aperture masks do not align.",
    );
  }
  return r;
}

function restrictAlignedFields(support: OpenGrid, source: OpenGrid, field: Fields): Fields {
  const r = nestedRatios(support, source);
  checkArray(field.temperatureK, source.cellCount);
  for (const axis of AXES) checkArray(field.velocity[axis], source.faceCounts[axis]);
  const temperatureK = new Float64Array(support.cellCount);
  for (let c = 0; c < temperatureK.length; c++) {
    const [i, j, k] = support.cellCoordinates(c);
    let sum = 0;
    for (let z = 0; z < r[2]; z++) {
      for (let y = 0; y < r[1]; y++) {
        for (let x = 0; x < r[0]; x++) {
          const index = source.cellIndex(i * r[0] + x, j * r[1] + y, k * r[2] + z);
          sum = finite(sum + field.temperatureK[index]!);
        }
      }
    }
    temperatureK[c] = finite(sum / (r[0] * r[1] * r[2]));
  }
  const velocity = {
    x: new Float64Array(support.faceCounts.x),
    y: new Float64Array(support.faceCounts.y),
    z: new Float64Array(support.faceCounts.z),
  };
  for (const [normal, axis] of AXES.entries()) {
    const extent = r.map((value, a) => (a === normal ? 1 : value));
    for (let c = 0; c < velocity[axis].length; c++) {
      const face = support.faceInfo(axis, c);
      const [i, j, k] = face.coordinates;
      let sum = 0;
      for (let z = 0; z < extent[2]!; z++) {
        for (let y = 0; y < extent[1]!; y++) {
          for (let x = 0; x < extent[0]!; x++) {
            const index = source.faceIndex(axis, i * r[0] + x, j * r[1] + y, k * r[2] + z);
            const fineFace = source.faceInfo(axis, index);
            const value = field.velocity[axis][index]!;
            requireCase(
              fineFace.boundary === face.boundary && (face.boundary !== "solid" || value === 0),
              "Refinement face masks or solid normals disagree.",
            );
            if (face.boundary === "aperture") {
              const owner = openingId(support, axis, c);
              requireCase(
                owner !== undefined && owner === openingId(source, axis, index),
                "Refinement aperture face ownership disagrees.",
              );
            }
            sum = finite(sum + value);
          }
        }
      }
      velocity[axis][c] = finite(sum / (extent[0]! * extent[1]! * extent[2]!));
    }
  }
  return { temperatureK, velocity };
}

/** Volume averages of cells and area averages of coincident staggered normal faces. */
export function restrictFixedApertureFields(support: Grid, source: Grid, field: Fields): Fields {
  return restrictAlignedFields(support, source, field);
}

/** Same restriction, with exactly aligned masks and matching owner IDs for every opening. */
export function restrictFixedMultiApertureFields(
  support: MultiGrid,
  source: MultiGrid,
  field: Fields,
): Fields {
  return restrictAlignedFields(support, source, field);
}

// Fixed physical regions, independent of the source mesh. Distance is to the
// closest point on an opening rectangle, not merely to its supporting wall.
function apertureDistanceM(grid: OpenGrid, point: readonly number[]): number {
  let distance = Infinity;
  for (const opening of apertures(grid)) {
    const normal = opening.axis === "x" ? 0 : 1;
    const tangent = 1 - normal;
    const coordinates = [normal, tangent, 2];
    const starts = [opening.facePlaneIndex, opening.tangentStartIndex, opening.zStartIndex];
    const ends = [opening.facePlaneIndex, opening.tangentEndIndex, opening.zEndIndex];
    let squared = 0;
    for (const [i, axis] of coordinates.entries()) {
      const low = grid.originM[axis]! + starts[i]! * grid.spacingM[axis]!;
      const high = grid.originM[axis]! + ends[i]! * grid.spacingM[axis]!;
      const delta = Math.max(low - point[axis]!, 0, point[axis]! - high);
      squared += delta ** 2;
    }
    distance = Math.min(distance, Math.sqrt(squared));
  }
  return finite(distance);
}

function regionalDifferences(support: OpenGrid, a: Fields, b: Fields) {
  const regions = Array.from({ length: 2 }, () => ({
    temperatureSquare: 0,
    temperatureWeight: 0,
    velocitySquare: 0,
    velocityWeight: 0,
  }));
  const region = (point: readonly number[]) =>
    regions[apertureDistanceM(support, point) <= 0.5 ? 0 : 1]!;
  for (let i = 0; i < support.cellCount; i++) {
    const row = region(support.cellCenterM(i));
    row.temperatureSquare += support.cellVolumeM3 * (a.temperatureK[i]! - b.temperatureK[i]!) ** 2;
    row.temperatureWeight += support.cellVolumeM3;
  }
  for (const axis of AXES) {
    for (let i = 0; i < support.faceCounts[axis]; i++) {
      const face = support.faceInfo(axis, i);
      if (face.boundary === "solid") continue;
      const weight = support.cellVolumeM3 * (face.boundary === "aperture" ? 0.5 : 1);
      const row = region(face.centerM);
      row.velocitySquare += weight * (a.velocity[axis][i]! - b.velocity[axis][i]!) ** 2;
      row.velocityWeight += weight;
    }
  }
  return regions.map((row, i) => ({
    region: i === 0 ? "near" : "bulk",
    temperatureWeightM3: row.temperatureWeight,
    velocityWeightM3: row.velocityWeight,
    temperatureSquareK2M3: finite(row.temperatureSquare),
    velocitySquareM5S2: finite(row.velocitySquare),
    temperatureRmsK:
      row.temperatureWeight === 0
        ? null
        : finite(Math.sqrt(row.temperatureSquare / row.temperatureWeight)),
    velocityRmsMps:
      row.velocityWeight === 0 ? null : finite(Math.sqrt(row.velocitySquare / row.velocityWeight)),
  }));
}

function differences(support: OpenGrid, a: Fields, b: Fields) {
  let temperatureSquare = 0;
  for (let i = 0; i < support.cellCount; i++) {
    temperatureSquare += (a.temperatureK[i]! - b.temperatureK[i]!) ** 2;
  }
  let square = 0;
  let weight = 0;
  const components: Record<Axis, number> = { x: 0, y: 0, z: 0 };
  for (const axis of AXES) {
    let componentSquare = 0;
    let componentWeight = 0;
    for (let i = 0; i < support.faceCounts[axis]; i++) {
      const boundary = support.faceInfo(axis, i).boundary;
      if (boundary === "solid") continue;
      const volume = support.cellVolumeM3 * (boundary === "aperture" ? 0.5 : 1);
      componentSquare += volume * (a.velocity[axis][i]! - b.velocity[axis][i]!) ** 2;
      componentWeight += volume;
    }
    components[axis] =
      componentWeight === 0 ? 0 : finite(Math.sqrt(componentSquare / componentWeight));
    square += componentSquare;
    weight += componentWeight;
  }
  return Object.freeze({
    temperatureRmsK: finite(Math.sqrt(temperatureSquare / support.cellCount)),
    velocityRmsMps: finite(Math.sqrt(square / weight)),
    componentRmsMps: Object.freeze(components),
    ...("apertures" in support ? { regions: regionalDifferences(support, a, b) } : {}),
  });
}

function createCase(h: number, dt: number, durationS: number) {
  const building = {
    schemaVersion: 1,
    id: "aligned-aperture-refinement",
    heightM: ROOM_M[2],
    rooms: [{ id: "room", xM: 0, yM: 0, widthM: ROOM_M[0], depthM: ROOM_M[1] }],
    openings: [
      {
        id: "window",
        wallId: "x:2000:0:1000",
        kind: "window",
        offsetM: 0,
        widthM: 0.5,
        sillM: 0.5,
        heightM: 1,
        operation: "casement",
        hinge: "start",
        swing: "positive",
        shutter: false,
      },
    ],
  };
  const scenario = {
    schemaVersion: 1,
    buildingId: building.id,
    buildingKey: scenarioBuildingKey(building),
    roomTemperatures: [{ roomId: "room", temperatureK: 305 }],
    exteriorTemperatureK: 300,
    openingStates: [
      { openingId: "window", mode: "casement", angleRad: Math.PI / 2, shutter: null },
    ],
    mesh: { cellSizeM: h },
    time: { durationS, maxStepS: dt },
  };
  return new FixedApertureConvectionSimulation(building, scenario, OPTIONS);
}

function observe(grid: Grid, s: FixedApertureConvectionSnapshot) {
  let temperatureSum = 0;
  for (const value of s.temperatureK) temperatureSum = finite(temperatureSum + value);
  const heightProfile = Array.from({ length: grid.shape[2] }, (_, k) => ({
    zLowM: k * grid.spacingM[2],
    zHighM: (k + 1) * grid.spacingM[2],
    inflowM3S: 0,
    outflowM3S: 0,
    netOutwardM3S: 0,
  }));
  let inflowM3S = 0;
  let outflowM3S = 0;
  let netOutwardM3S = 0;
  const axis = grid.aperture.axis;
  for (const a of AXES) {
    for (let i = 0; i < grid.faceCounts[a]; i++) {
      const face = grid.faceInfo(a, i);
      const value = finite(s.velocity[a][i]!);
      if (face.boundary === "solid") requireCase(value === 0, "Solid face leakage.");
      if (face.boundary !== "aperture") continue;
      requireCase(a === axis, "Unexpected aperture axis.");
      const outward = finite(value * face.areaM2 * grid.aperture.outwardSign);
      const row = heightProfile[face.coordinates[2]]!;
      const incoming = Math.max(0, -outward);
      const outgoing = Math.max(0, outward);
      row.inflowM3S += incoming;
      row.outflowM3S += outgoing;
      row.netOutwardM3S += outward;
      inflowM3S += incoming;
      outflowM3S += outgoing;
      netOutwardM3S += outward;
    }
  }
  if (s.lastStep !== null) {
    const p = s.lastStep.projection;
    const roundoff = 64 * Number.EPSILON * (inflowM3S + outflowM3S);
    requireCase(
      Math.abs(inflowM3S - p.finalVolumeFlow.inflowM3S) <= roundoff &&
        Math.abs(outflowM3S - p.finalVolumeFlow.outflowM3S) <= roundoff &&
        Math.abs(netOutwardM3S - p.finalVolumeFlow.netOutwardM3S) <= roundoff,
      "Independent instantaneous aperture profile disagrees with projection.",
    );
  }
  return Object.freeze({
    elapsedS: s.elapsedS,
    meanTemperatureK: finite(temperatureSum / grid.cellCount),
    minTemperatureK: s.minTemperatureK,
    maxTemperatureK: s.maxTemperatureK,
    kineticEnergyJ: s.kineticEnergyJ,
    inflowM3S,
    outflowM3S,
    netOutwardM3S,
    heightProfile: Object.freeze(
      heightProfile.filter((row) => row.zLowM >= 0.5 && row.zHighM <= 1.5),
    ),
    balance: s.balance,
    work: s.work,
  });
}

const MULTI_OPENINGS = [
  { id: "low", wallId: "x:0:0:1000", offsetM: 0, sillM: 0 },
  { id: "high", wallId: "x:2000:0:1000", offsetM: 0, sillM: 1.5 },
] as const;

function createMultiCase(h: number, dt: number, durationS: number) {
  const building = {
    schemaVersion: 1,
    id: "aligned-multi-aperture-refinement",
    heightM: ROOM_M[2],
    rooms: [{ id: "room", xM: 0, yM: 0, widthM: ROOM_M[0], depthM: ROOM_M[1] }],
    openings: MULTI_OPENINGS.map((opening) => ({
      ...opening,
      kind: "window",
      widthM: 0.5,
      heightM: 0.5,
      operation: "casement",
      hinge: "start",
      swing: "positive",
      shutter: false,
    })),
  };
  const scenario = {
    schemaVersion: 1,
    buildingId: building.id,
    buildingKey: scenarioBuildingKey(building),
    roomTemperatures: [{ roomId: "room", temperatureK: 305 }],
    exteriorTemperatureK: 300,
    openingStates: MULTI_OPENINGS.map(({ id }) => ({
      openingId: id,
      mode: "casement",
      angleRad: Math.PI / 2,
      shutter: null,
    })),
    mesh: { cellSizeM: h },
    time: { durationS, maxStepS: dt },
  };
  const sim = new FixedMultiApertureConvectionSimulation(building, scenario, OPTIONS);
  requireCase(
    sim.grid.apertures.length === 2 && sim.grid.apertures.every((a) => a.areaM2 === 0.25),
    "Unexpected multi-opening refinement geometry.",
  );
  return sim;
}

function observeMulti(grid: MultiGrid, s: FixedMultiApertureConvectionSnapshot) {
  let temperatureSum = 0;
  for (const value of s.temperatureK) temperatureSum = finite(temperatureSum + value);
  const heightProfiles = diagnoseFixedMultiApertureHeightProfiles(grid, s.velocity);
  const keys = ["inflowM3S", "outflowM3S", "netOutwardM3S"] as const;
  const total = { inflowM3S: 0, outflowM3S: 0, netOutwardM3S: 0 };
  for (const [i, profile] of heightProfiles.entries()) {
    const opening = grid.apertures[i]!;
    const cumulative = s.balanceByOpening[i];
    requireCase(
      profile.openingId === opening.openingId && cumulative?.openingId === opening.openingId,
      "Native profile or cumulative opening ledger order mismatch.",
    );
    for (const key of keys) total[key] = finite(total[key] + profile[key]);
    if (s.lastStep !== null) {
      const expected = s.lastStep.projection.finalVolumeFlowByOpening[i]!;
      const tolerance =
        64 * Number.EPSILON * opening.faceCount * (expected.inflowM3S + expected.outflowM3S);
      requireCase(
        profile.openingId === expected.openingId &&
          keys.every((key) => Math.abs(profile[key] - expected[key]) <= tolerance),
        "Native opening profile disagrees with last projection.",
      );
    }
  }
  if (s.lastStep !== null) {
    const expected = s.lastStep.projection.finalVolumeFlow;
    const tolerance =
      64 * Number.EPSILON * grid.apertureFaceCount * (expected.inflowM3S + expected.outflowM3S);
    requireCase(
      keys.every((key) => Math.abs(total[key] - expected[key]) <= tolerance),
      "Native aggregate opening profile disagrees with last projection.",
    );
  }
  return Object.freeze({
    elapsedS: s.elapsedS,
    meanTemperatureK: finite(temperatureSum / grid.cellCount),
    minTemperatureK: s.minTemperatureK,
    maxTemperatureK: s.maxTemperatureK,
    kineticEnergyJ: s.kineticEnergyJ,
    ...total,
    heightProfiles,
    balance: s.balance,
    balanceByOpening: s.balanceByOpening,
    work: s.work,
  });
}

function runAlignedCase<G extends OpenGrid, S extends FixedApertureConvectionSnapshot, Row>(
  sim: { readonly grid: G; advanceTo(targetS: number): void; snapshot(): S },
  h: number,
  dt: number,
  durationS: number,
  observationStepS: number,
  observeRow: (grid: G, s: S) => Row,
) {
  const grid = sim.grid;
  const openingList = apertures(grid);
  const apertureAreaM2 = openingList.reduce((sum, a) => sum + a.areaM2, 0);
  requireCase(
    grid.spacingM.every((value) => value === h) && apertureAreaM2 === 0.5,
    "Unexpected refinement geometry.",
  );
  const observations = [sim.snapshot()];
  let maxDivergencePerS = 0;
  let maxDualDivergencePerS = 0;
  let maxTrueResidualPerS = 0;
  let maxThermalRelativeError = 0;
  let maxMechanicalErrorJ = 0;
  const steps = durationS / dt;
  const stride = observationStepS / dt;
  requireCase(Number.isSafeInteger(steps) && Number.isSafeInteger(stride), "Invalid fixed clock.");
  for (let step = 1; step <= steps; step++) {
    sim.advanceTo(step * dt);
    const s = sim.snapshot();
    requireCase(
      s.elapsedS === step * dt &&
        s.lastAdvance.accepted === 1 &&
        s.lastAdvance.attempts === 1 &&
        s.work.accepted === step &&
        s.lastStep?.dtS === dt,
      "Refinement experiment required an adaptive or incorrect physical step.",
    );
    const d = s.lastStep!;
    maxDivergencePerS = Math.max(maxDivergencePerS, d.projection.finalMaxDivergencePerS);
    maxDualDivergencePerS = Math.max(maxDualDivergencePerS, d.finalMaxDualDivergencePerS);
    maxTrueResidualPerS = Math.max(maxTrueResidualPerS, d.projection.maxTrueResidualPerS);
    maxThermalRelativeError = Math.max(
      maxThermalRelativeError,
      Math.abs(s.balance.thermalRelativeError),
    );
    maxMechanicalErrorJ = Math.max(maxMechanicalErrorJ, Math.abs(s.balance.mechanicalErrorJ));
    if (step % stride === 0) observations.push(s);
  }
  requireCase(observations.at(-1)?.elapsedS === durationS, "Missing final observation.");
  return {
    grid,
    observations,
    summary: Object.freeze({
      h,
      dt,
      shape: grid.shape,
      cellCount: grid.cellCount,
      faceCount: grid.totalFaceCount,
      apertureFaces: openingList.reduce((sum, a) => sum + a.faceCount, 0),
      apertureAreaM2,
      steps,
      maxDivergencePerS,
      maxDualDivergencePerS,
      maxTrueResidualPerS,
      maxThermalRelativeError,
      maxMechanicalErrorJ,
      rows: observations.map((s) => observeRow(grid, s)),
    }),
  };
}

type CaseSummary = { readonly h: number; readonly dt: number };
interface ComparableCase<Summary extends CaseSummary = CaseSummary> {
  readonly grid: OpenGrid;
  readonly observations: readonly (Fields & { readonly elapsedS: number })[];
  readonly summary: Summary;
}

function compare(kind: "space" | "time", support: OpenGrid, a: ComparableCase, b: ComparableCase) {
  requireCase(a.observations.length === b.observations.length, "Mismatched observations.");
  const rows = a.observations.map((left, i) => {
    const right = b.observations[i]!;
    requireCase(left.elapsedS === right.elapsedS, "Mismatched physical sample clocks.");
    return {
      elapsedS: left.elapsedS,
      ...differences(
        support,
        restrictAlignedFields(support, a.grid, left),
        restrictAlignedFields(support, b.grid, right),
      ),
    };
  });
  return Object.freeze({
    kind,
    supportH: support.requestedCellSizeM,
    a: { h: a.summary.h, dt: a.summary.dt },
    b: { h: b.summary.h, dt: b.summary.dt },
    rows,
  });
}

function ratio(numerator: number, denominator: number): number | null {
  return denominator === 0 ? null : finite(numerator / denominator);
}

type RefinementMode = "smoke" | "full";

interface PairedRefinementSchedule {
  readonly meshes: readonly number[];
  readonly steps: readonly [number, number];
  readonly durationS: number;
  readonly observationStepS: number;
}

function runPairedRefinement<Summary extends CaseSummary>(
  mode: RefinementMode,
  runCase: (h: number, dt: number, durationS: number, strideS: number) => ComparableCase<Summary>,
  schedule?: PairedRefinementSchedule,
) {
  requireCase(mode === "smoke" || mode === "full", "Unknown aperture refinement mode.");
  const meshes = schedule?.meshes ?? (mode === "full" ? [0.5, 0.25, 0.125] : [0.5, 0.25]);
  const steps = schedule?.steps ?? STEPS;
  const durationS = schedule?.durationS ?? (mode === "full" ? 0.5 : 1 / 32);
  const observationStepS = schedule?.observationStepS ?? (mode === "full" ? 0.125 : 1 / 64);
  const cases = meshes.flatMap((h) =>
    steps.map((dt) => runCase(h, dt, durationS, observationStepS)),
  );
  const find = (h: number, dt: number) => {
    const result = cases.find((c) => c.summary.h === h && c.summary.dt === dt);
    if (!result) throw new Error("Missing refinement case.");
    return result;
  };
  const support = cases[0]!.grid;
  const spatial = steps.map((dt) =>
    meshes.slice(1).map((h, i) => compare("space", support, find(meshes[i]!, dt), find(h, dt))),
  );
  const temporal = meshes.map((h) =>
    compare("time", support, find(h, steps[0]), find(h, steps[1])),
  );
  const nativeTemporal = meshes
    .slice(1)
    .map((h) => compare("time", find(h, steps[0]).grid, find(h, steps[0]), find(h, steps[1])));
  const middleSpatial =
    meshes.length === 3
      ? steps.map((dt) => {
          const middle = find(meshes[1]!, dt);
          return compare("space", middle.grid, middle, find(meshes[2]!, dt));
        })
      : [];
  const ratios = spatial.map((pairs, index) => ({
    dt: steps[index],
    rows:
      pairs.length === 2
        ? pairs[0]!.rows.map((a, i) => ({
            elapsedS: a.elapsedS,
            temperatureRatio: ratio(a.temperatureRmsK, pairs[1]!.rows[i]!.temperatureRmsK),
            velocityRatio: ratio(a.velocityRmsMps, pairs[1]!.rows[i]!.velocityRmsMps),
          }))
        : [],
  }));
  const contamination = spatial[1]!.map((pair, index) => ({
    aH: pair.a.h,
    bH: pair.b.h,
    supportH: pair.supportH,
    rows: pair.rows.map((row, i) => {
      const a = temporal[index]!.rows[i]!;
      const b = temporal[index + 1]!.rows[i]!;
      return {
        elapsedS: row.elapsedS,
        temperatureRatio: ratio(
          Math.max(a.temperatureRmsK, b.temperatureRmsK),
          row.temperatureRmsK,
        ),
        velocityRatio: ratio(Math.max(a.velocityRmsMps, b.velocityRmsMps), row.velocityRmsMps),
      };
    }),
  }));
  return {
    mode,
    roomM: ROOM_M,
    initialTemperatureK: 305,
    exteriorTemperatureK: 300,
    options: OPTIONS,
    durationS,
    observationStepS,
    supportConvention: "cell volume and coincident normal face area averages; active dual weights",
    cases: cases.map((c) => c.summary),
    comparisons: [...spatial.flat(), ...temporal, ...nativeTemporal, ...middleSpatial],
    spatialRatios: ratios,
    temporalToSpatialRatios: contamination,
  };
}

export function runFixedApertureRefinement(mode: RefinementMode = "full") {
  return {
    ...runPairedRefinement(mode, (h, dt, durationS, strideS) =>
      runAlignedCase(createCase(h, dt, durationS), h, dt, durationS, strideS, observe),
    ),
    aperture: { widthM: 0.5, heightM: 1, sillM: 0.5, offsetM: 0, wall: "xMax" },
  };
}

export function runFixedMultiApertureRefinement(mode: RefinementMode = "full") {
  return {
    ...runPairedRefinement(mode, (h, dt, durationS, strideS) =>
      runAlignedCase(createMultiCase(h, dt, durationS), h, dt, durationS, strideS, observeMulti),
    ),
    openings: MULTI_OPENINGS.map((opening) => ({ ...opening, widthM: 0.5, heightM: 0.5 })),
  };
}

/** Bounded fourth-mesh pilot; not a replacement for the paired full campaign. */
export function runFixedMultiApertureFinePilot(mode: RefinementMode = "full") {
  requireCase(mode === "smoke" || mode === "full", "Unknown fine aperture pilot mode.");
  const meshes = [0.25, 0.125, 0.0625];
  const dt = 1 / 256;
  const durationS = mode === "full" ? 0.125 : dt;
  const observationStepS = mode === "full" ? 1 / 32 : dt;
  const cases = meshes.map((h) =>
    runAlignedCase(
      createMultiCase(h, dt, durationS),
      h,
      dt,
      durationS,
      observationStepS,
      observeMulti,
    ),
  );
  const support = cases[0]!.grid;
  const coarse = compare("space", support, cases[0]!, cases[1]!);
  const fine = compare("space", support, cases[1]!, cases[2]!);
  const nativeFine = compare("space", cases[1]!.grid, cases[1]!, cases[2]!);
  return {
    mode,
    roomM: ROOM_M,
    options: OPTIONS,
    initialTemperatureK: 305,
    exteriorTemperatureK: 300,
    openings: MULTI_OPENINGS.map((opening) => ({ ...opening, widthM: 0.5, heightM: 0.5 })),
    durationS,
    observationStepS,
    cases: cases.map((c) => c.summary),
    comparisons: [coarse, fine, nativeFine],
    spatialRatios: coarse.rows.map((row, index) => ({
      elapsedS: row.elapsedS,
      temperatureRatio: ratio(row.temperatureRmsK, fine.rows[index]!.temperatureRmsK),
      velocityRatio: ratio(row.velocityRmsMps, fine.rows[index]!.velocityRmsMps),
    })),
  };
}

/** Same fourth-mesh geometry, with matched clocks at two smaller time steps. */
export function runFixedMultiApertureFineTemporalPilot(mode: RefinementMode = "full") {
  return {
    ...runPairedRefinement(
      mode,
      (h, dt, durationS, strideS) =>
        runAlignedCase(createMultiCase(h, dt, durationS), h, dt, durationS, strideS, observeMulti),
      {
        meshes: [0.25, 0.125, 0.0625],
        steps: [1 / 256, 1 / 512],
        durationS: mode === "full" ? 0.125 : 1 / 256,
        observationStepS: mode === "full" ? 1 / 32 : 1 / 256,
      },
    ),
    openings: MULTI_OPENINGS.map((opening) => ({ ...opening, widthM: 0.5, heightM: 0.5 })),
  };
}
