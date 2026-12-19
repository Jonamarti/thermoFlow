import type { createFixedInteriorCellGraph } from "../../mesh/src/index.js";
import { solveGroundedCholesky } from "./grounded-cholesky.js";

type Graph = ReturnType<typeof createFixedInteriorCellGraph>;

/** Dense diagnostic for up to 32 actual cells, closed exterior only.
 * Solve Lp=s with outward volumetric source s [m³/s], using
 * g=(dt/rho)*A/h [m³/(s Pa)] and one zero per actual cell component.
 * Does not read or write transient solver, velocity or temperature state. */
export function solveClosedInteriorCellPressure(
  mesh: Graph,
  sourceM3PerS: Float64Array,
  dtS: number,
  densityKgPerM3: number,
) {
  const count = mesh.cellCount;
  if (!Number.isSafeInteger(count) || count < 1 || count > 32 || sourceM3PerS.length !== count)
    throw new RangeError("Dense reference supports 1–32 cells and one source per cell.");
  if (
    !Number.isFinite(dtS) ||
    !(dtS > 0) ||
    !Number.isFinite(densityKgPerM3) ||
    !(densityKgPerM3 > 0)
  )
    throw new RangeError("Cell projection requires positive finite time and density.");
  if (!sourceM3PerS.every(Number.isFinite)) throw new RangeError("Nonfinite cell source.");
  const g = ((dtS / densityKgPerM3) * mesh.faceAreaM2) / mesh.centerDistanceM;
  if (!Number.isFinite(g) || !(g > 0)) throw new RangeError("Unrepresentable cell conductance.");

  const parent = Array.from({ length: count }, (_, i) => i);
  const root = (i: number) => {
    while (parent[i] !== i) i = parent[i]!;
    return i;
  };
  const edges = Array.from(mesh.edges());
  for (const { minusCell, plusCell } of edges) {
    const a = root(minusCell),
      b = root(plusCell);
    parent[Math.max(a, b)] = Math.min(a, b);
  }
  const members = new Map<number, number[]>();
  for (let i = 0; i < count; i++) {
    const id = root(i),
      cells = members.get(id) ?? [];
    cells.push(i);
    members.set(id, cells);
  }
  const pressurePa = new Float64Array(count);
  const compatibility = new Map<number, number>();
  for (const [anchor, cells] of members) {
    const sum = cells.reduce((n, i) => n + sourceM3PerS[i]!, 0);
    const l1 = cells.reduce((n, i) => n + Math.abs(sourceM3PerS[i]!), 0);
    const tolerance = cells.length === 1 ? 0 : 8 * cells.length * Number.EPSILON * l1;
    if (!Number.isFinite(l1) || Math.abs(sum) > tolerance)
      throw new RangeError("Unbalanced closed cell pressure component: " + anchor);
    compatibility.set(anchor, tolerance);
    const free = cells.slice(1);
    if (!free.length || free.every((i) => sourceM3PerS[i] === 0)) continue;
    const freeIndex = new Map(free.map((cell, i) => [cell, i]));
    const normal = free.map(() => new Float64Array(free.length));
    for (const { minusCell, plusCell } of edges) {
      // A grounded vertex contributes the adjacent free diagonal only.
      const a = freeIndex.get(minusCell),
        b = freeIndex.get(plusCell);
      if (a !== undefined) normal[a]![a]! += 1;
      if (b !== undefined) normal[b]![b]! += 1;
      if (a !== undefined && b !== undefined) {
        normal[a]![b]! -= 1;
        normal[b]![a]! -= 1;
      }
    }
    const rhs = free.map((i) => sourceM3PerS[i]! / g);
    if (!rhs.every(Number.isFinite))
      throw new RangeError("Unrepresentable normalized cell source.");
    const solved = solveGroundedCholesky(normal, rhs);
    for (const [j, i] of free.entries()) pressurePa[i] = solved[j]!;
  }
  const outwardM3PerS = new Float64Array(count);
  for (const { minusCell, plusCell } of edges) {
    const flux = g * (pressurePa[minusCell]! - pressurePa[plusCell]!);
    outwardM3PerS[minusCell]! += flux;
    outwardM3PerS[plusCell]! -= flux;
  }
  const components = Array.from(members, ([referenceCell, cells]) => {
    const maxSource = Math.max(...cells.map((i) => Math.abs(sourceM3PerS[i]!)));
    const residual = Math.max(...cells.map((i) => Math.abs(outwardM3PerS[i]! - sourceM3PerS[i]!)));
    const toleranceM3PerS =
      64 * cells.length * Number.EPSILON * maxSource + compatibility.get(referenceCell)!;
    if (!Number.isFinite(residual) || residual > toleranceM3PerS)
      throw new RangeError("Unresolved interior cell pressure residual: " + referenceCell);
    return { referenceCell, cellCount: cells.length, maxResidualM3PerS: residual, toleranceM3PerS };
  });
  return { pressurePa, outwardM3PerS, components };
}
