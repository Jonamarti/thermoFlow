import type {
  FixedApertureMacGrid,
  FixedMultiApertureMacGrid,
  Vector3,
} from "../../mesh/src/index.js";
import {
  type ClippedDualInterface,
  createFixedApertureDualCarrier,
  createFixedMultiApertureDualCarrier,
  type FixedApertureDualCarrier,
  type FixedMultiApertureDualCarrier,
} from "./fixed-aperture-dual-carrier.js";
import {
  createFixedApertureMacOperators,
  createFixedMultiApertureMacOperators,
  type MixedApertureMacOperators,
  type OpenMacGrid,
} from "./fixed-aperture-mac-operators.js";
import type { MacFaceField } from "./sealed-mac-operators.js";

const AXES = ["x", "y", "z"] as const;
const DIRECTIONS = [0, 1, 2] as const;
const ENERGY_RELATIVE_TOLERANCE = 1e-10;
const MOMENTUM_RELATIVE_TOLERANCE = 1e-12;

export interface FixedApertureViscosityDiagnostics {
  readonly dtS: number;
  readonly maxStableStepS: number;
  readonly maxInitialAbsComponentMps: number;
  readonly maxFinalAbsComponentMps: number;
  readonly maxInitialDivergencePerS: number;
  readonly maxFinalDivergencePerS: number;
  readonly initialMomentumKgMps: Vector3;
  readonly finalMomentumKgMps: Vector3;
  readonly constraintImpulseKgMps: Vector3;
  readonly solidWallImpulseKgMps: Vector3;
  readonly momentumErrorKgMps: Vector3;
  readonly initialKineticEnergyJ: number;
  readonly finalKineticEnergyJ: number;
  readonly kineticEnergyChangeJ: number;
  readonly interiorDissipationW: number;
  readonly constraintDissipationW: number;
  readonly solidWallDissipationW: number;
  readonly totalDissipationW: number;
  readonly directKineticEnergyRateW: number;
  readonly kineticRateIdentityErrorW: number;
  readonly eulerCorrectionEnergyJ: number;
  readonly energyIdentityErrorJ: number;
}

export interface FixedApertureViscosityStep {
  readonly velocity: MacFaceField;
  readonly diagnostics: FixedApertureViscosityDiagnostics;
}

interface MixedApertureViscosity<Grid extends OpenMacGrid> {
  readonly grid: Grid;
  readonly viscosityM2S: number;
  readonly densityKgM3: number;
  readonly maxRowSumPerS: number;
  readonly maxStableStepS: number;
  step(field: MacFaceField, dtS: number): FixedApertureViscosityStep;
}

export type FixedApertureViscosity = MixedApertureViscosity<FixedApertureMacGrid>;
export type FixedMultiApertureViscosity = MixedApertureViscosity<FixedMultiApertureMacGrid>;

interface Sum {
  value: number;
  correction: number;
}

type Triple = [Sum, Sum, Sum];

function finite(value: number): number {
  if (!Number.isFinite(value)) throw new RangeError("Nonfinite open viscosity arithmetic.");
  return value === 0 ? 0 : value;
}

function positive(value: number): number {
  if (!Number.isFinite(value) || value <= 0) {
    throw new RangeError("Unrepresentable viscosity conductance or mass.");
  }
  return value;
}

function sum(): Sum {
  return { value: 0, correction: 0 };
}

function add(s: Sum, value: number): void {
  const term = finite(value - s.correction);
  const updated = finite(s.value + term);
  s.correction = finite(updated - s.value - term);
  s.value = updated;
}

function vectorSums(): Triple {
  return [sum(), sum(), sum()];
}

function tuple(s: Triple): Vector3 {
  return Object.freeze([s[0].value, s[1].value, s[2].value] as const);
}

function maxAbs(values: Float64Array): number {
  let maximum = 0;
  for (const value of values) maximum = Math.max(maximum, Math.abs(finite(value)));
  return maximum;
}

function summarize(grid: OpenMacGrid, field: MacFaceField, density: number) {
  const momentum = vectorSums();
  const absoluteMomentum = vectorSums();
  const energy = sum();
  let maximum = 0;
  for (const direction of DIRECTIONS) {
    const axis = AXES[direction];
    for (let i = 0; i < field[axis].length; i++) {
      const face = grid.faceInfo(axis, i);
      if (face.boundary === "solid") continue;
      const volume = grid.cellVolumeM3 * (face.boundary === "aperture" ? 0.5 : 1);
      const mass = positive(density * volume);
      const value = field[axis][i]!;
      const term = finite(mass * value);
      add(momentum[direction], term);
      add(absoluteMomentum[direction], Math.abs(term));
      add(energy, finite(0.5 * term * value));
      maximum = Math.max(maximum, Math.abs(value));
    }
  }
  return { momentum, absoluteMomentum, energy: energy.value, maximum };
}

/** Shared explicit update on either validated clipped dual topology. */
function createMixedApertureViscosity<Grid extends OpenMacGrid>(
  grid: Grid,
  viscosityM2S: number,
  densityKgM3: number,
  createMac: (grid: Grid) => MixedApertureMacOperators<Grid>,
  createCarrier: (
    grid: Grid,
    field: MacFaceField,
  ) => FixedApertureDualCarrier | FixedMultiApertureDualCarrier,
): MixedApertureViscosity<Grid> {
  if (!Number.isFinite(viscosityM2S) || viscosityM2S < 0) {
    throw new RangeError("Viscosity must be finite and nonnegative.");
  }
  if (!Number.isFinite(densityKgM3) || densityKgM3 <= 0) {
    throw new RangeError("Density must be finite and positive.");
  }
  const viscosity = viscosityM2S === 0 ? 0 : viscosityM2S;
  positive(densityKgM3 * (grid.cellVolumeM3 / 2));
  positive(densityKgM3 * grid.cellVolumeM3);
  const mac = createMac(grid);
  // Only geometry is used. No advective carrier or solenoidal-field requirement.
  const geometry = createCarrier(grid, mac.zeroFaceField());

  function conductance(face: ClippedDualInterface): number {
    if (viscosity === 0 || face.kind === "aperture") return 0;
    const spacing = grid.spacingM[AXES.indexOf(face.axis)]!;
    const distance = face.kind === "solid" ? spacing / 2 : spacing;
    return positive((viscosity * face.areaM2) / distance);
  }

  let maxRowSumPerS = 0;
  if (viscosity > 0) {
    for (const axis of AXES) {
      for (let i = 0; i < grid.faceCounts[axis]; i++) {
        if (grid.faceInfo(axis, i).boundary === "solid") continue;
        const cell = geometry.dualCell(axis, i);
        let row = 0;
        for (const face of cell.interfaces) {
          const g = conductance(face);
          if (g > 0) row = finite(row + positive(g / cell.volumeM3));
        }
        maxRowSumPerS = Math.max(maxRowSumPerS, row);
      }
    }
  }
  const rawStep = maxRowSumPerS === 0 ? Infinity : 1 / maxRowSumPerS;
  const maxStableStepS =
    maxRowSumPerS > 0 && rawStep * maxRowSumPerS > 1 ? rawStep * (1 - Number.EPSILON) : rawStep;
  if (maxStableStepS <= 0) throw new RangeError("Unrepresentable viscous time bound.");

  return Object.freeze({
    grid,
    viscosityM2S: viscosity,
    densityKgM3,
    maxRowSumPerS,
    maxStableStepS,
    step(field: MacFaceField, dtS: number): FixedApertureViscosityStep {
      if (!Number.isFinite(dtS) || dtS < 0 || dtS > maxStableStepS) {
        throw new RangeError("Invalid or unstable open viscosity step.");
      }
      const initialDivergence = maxAbs(mac.divergence(field));
      const before = summarize(grid, field, densityKgM3);
      const next = mac.zeroFaceField();
      const constraint = vectorSums();
      const solidWall = vectorSums();
      const absoluteImpulse = vectorSums();
      const interiorDissipation = sum();
      const constraintDissipation = sum();
      const wallDissipation = sum();
      const directRate = sum();
      const eulerCorrection = sum();
      for (const direction of DIRECTIONS) {
        const axis = AXES[direction];
        for (let i = 0; i < field[axis].length; i++) {
          if (grid.faceInfo(axis, i).boundary === "solid") continue;
          const value = field[axis][i]!;
          if (viscosity === 0) {
            next[axis][i] = value;
            continue;
          }
          const cell = geometry.dualCell(axis, i);
          const mass = positive(densityKgM3 * cell.volumeM3);
          let row = 0;
          let incoming = 0;
          const force = sum();
          for (const face of cell.interfaces) {
            const g = conductance(face);
            if (g === 0) continue;
            const rate = positive(g / cell.volumeM3);
            row = finite(row + rate);
            const neighbor = face.kind === "internal" ? field[axis][face.neighborIndex!]! : 0;
            incoming = finite(incoming + dtS * rate * neighbor);
            const delta = finite(neighbor - value);
            const dynamicG = positive(densityKgM3 * g);
            const term = finite(dynamicG * delta);
            add(force, term);
            const dissipation = finite(dynamicG * delta ** 2);
            if (face.kind === "internal") {
              if (i < face.neighborIndex!) add(interiorDissipation, dissipation);
            } else {
              const impulse = finite(dtS * term);
              add(absoluteImpulse[direction], Math.abs(impulse));
              if (face.kind === "constraint") {
                add(constraint[direction], impulse);
                add(constraintDissipation, dissipation);
              } else if (face.kind === "solid") {
                add(solidWall[direction], impulse);
                add(wallDissipation, dissipation);
              } else {
                throw new Error("Nonzero aperture conductance.");
              }
            }
          }
          const retention = finite(1 - dtS * row);
          if (retention < 0) throw new RangeError("Negative viscous retention weight.");
          const updated = finite(retention * value + incoming);
          next[axis][i] = updated;
          add(directRate, finite(value * force.value));
          add(eulerCorrection, finite(0.5 * mass * (updated - value) ** 2));
        }
      }
      const finalDivergence = maxAbs(mac.divergence(next));
      const after = summarize(grid, next, densityKgM3);
      const error = vectorSums();
      for (const direction of DIRECTIONS) {
        const imbalance = finite(
          after.momentum[direction].value -
            before.momentum[direction].value -
            constraint[direction].value -
            solidWall[direction].value,
        );
        add(error[direction], imbalance);
        const scale = Math.max(
          before.absoluteMomentum[direction].value,
          after.absoluteMomentum[direction].value,
          absoluteImpulse[direction].value,
        );
        if (Math.abs(imbalance) > MOMENTUM_RELATIVE_TOLERANCE * scale) {
          throw new RangeError("Open viscosity momentum balance failed.");
        }
      }
      const totalDissipationW = finite(
        interiorDissipation.value + constraintDissipation.value + wallDissipation.value,
      );
      const kineticRateIdentityErrorW = finite(directRate.value + totalDissipationW);
      const kineticEnergyChangeJ = finite(after.energy - before.energy);
      const energyIdentityErrorJ = finite(
        kineticEnergyChangeJ + dtS * totalDissipationW - eulerCorrection.value,
      );
      const powerScale = Math.max(
        Math.abs(directRate.value),
        totalDissipationW,
        finite(before.energy * maxRowSumPerS),
      );
      if (
        Math.abs(kineticRateIdentityErrorW) > ENERGY_RELATIVE_TOLERANCE * powerScale ||
        Math.abs(energyIdentityErrorJ) >
          ENERGY_RELATIVE_TOLERANCE *
            Math.max(before.energy, after.energy, dtS * totalDissipationW, eulerCorrection.value) ||
        kineticEnergyChangeJ > ENERGY_RELATIVE_TOLERANCE * before.energy ||
        after.maximum - before.maximum > 64 * Number.EPSILON * before.maximum
      ) {
        throw new RangeError("Open viscosity energy identity or component bound failed.");
      }
      return Object.freeze({
        velocity: next,
        diagnostics: Object.freeze({
          dtS: dtS === 0 ? 0 : dtS,
          maxStableStepS,
          maxInitialAbsComponentMps: before.maximum,
          maxFinalAbsComponentMps: after.maximum,
          maxInitialDivergencePerS: initialDivergence,
          maxFinalDivergencePerS: finalDivergence,
          initialMomentumKgMps: tuple(before.momentum),
          finalMomentumKgMps: tuple(after.momentum),
          constraintImpulseKgMps: tuple(constraint),
          solidWallImpulseKgMps: tuple(solidWall),
          momentumErrorKgMps: tuple(error),
          initialKineticEnergyJ: before.energy,
          finalKineticEnergyJ: after.energy,
          kineticEnergyChangeJ,
          interiorDissipationW: interiorDissipation.value,
          constraintDissipationW: constraintDissipation.value,
          solidWallDissipationW: wallDissipation.value,
          totalDissipationW,
          directKineticEnergyRateW: directRate.value,
          kineticRateIdentityErrorW,
          eulerCorrectionEnergyJ: eulerCorrection.value,
          energyIdentityErrorJ,
        }),
      });
    },
  });
}

/** Component-wise diffusion, stationary solid walls and zero gradient at the aperture. */
export function createFixedApertureViscosity(
  grid: FixedApertureMacGrid,
  viscosityM2S: number,
  densityKgM3: number,
): FixedApertureViscosity {
  return createMixedApertureViscosity(
    grid,
    viscosityM2S,
    densityKgM3,
    createFixedApertureMacOperators,
    createFixedApertureDualCarrier,
  );
}

/** Same viscous closure, preserving separately classified solid and open subfaces. */
export function createFixedMultiApertureViscosity(
  grid: FixedMultiApertureMacGrid,
  viscosityM2S: number,
  densityKgM3: number,
): FixedMultiApertureViscosity {
  return createMixedApertureViscosity(
    grid,
    viscosityM2S,
    densityKgM3,
    createFixedMultiApertureMacOperators,
    createFixedMultiApertureDualCarrier,
  );
}
