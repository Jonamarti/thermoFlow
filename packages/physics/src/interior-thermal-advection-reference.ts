import type { createFixedInteriorCellGraph } from "../../mesh/src/index.js";

type Graph = ReturnType<typeof createFixedInteriorCellGraph>;

const RELATIVE_TOLERANCE = 1e-10;
const ABSOLUTE_DIVERGENCE_PER_S = 1e-10;

/** One donor-cell step on the fixed, aligned, closed-exterior reference mesh.
 * Rates (m³/s) follow the real oriented edges; fixed uniform volume and
 * density/heat capacity make the sum of cell temperatures proportional to
 * total internal energy. No boundary sources or runtime state are used. */
export function advectClosedInteriorTemperatureReference(
  mesh: Graph,
  ratesM3PerS: Float64Array,
  temperatureK: Float64Array,
  dtS: number,
) {
  const count = mesh.cellCount;
  if (!Number.isSafeInteger(count) || count < 1 || count > 32)
    throw new RangeError("Dense reference supports 1–32 cells.");
  const volume = mesh.cellVolumeM3;
  if (!Number.isFinite(dtS) || dtS < 0 || !Number.isFinite(volume) || volume <= 0)
    throw new RangeError("Invalid thermal reference time or volume.");
  if (
    !(temperatureK instanceof Float64Array) ||
    temperatureK.length !== count ||
    !temperatureK.every((t) => Number.isFinite(t) && t > 0)
  )
    throw new RangeError("Expected one finite positive temperature per cell.");
  const edges = Array.from(mesh.edges());
  if (
    !(ratesM3PerS instanceof Float64Array) ||
    ratesM3PerS.length !== edges.length ||
    !ratesM3PerS.every(Number.isFinite)
  )
    throw new RangeError("Expected one finite volume rate per actual edge.");
  const outgoing = new Float64Array(count);
  const incoming = new Float64Array(count);
  const edgesWithTransfer = edges.map(({ minusCell, plusCell }, i) => {
    const rate = ratesM3PerS[i]!;
    const donor = rate >= 0 ? minusCell : plusCell;
    const receiver = rate >= 0 ? plusCell : minusCell;
    const perSecond = Math.abs(rate) / volume;
    if (!Number.isFinite(perSecond) || (rate !== 0 && perSecond === 0))
      throw new RangeError("Unrepresentable thermal advection rate.");
    outgoing[donor]! += perSecond;
    incoming[receiver]! += perSecond;
    return { donor, receiver, perSecond };
  });
  const resultK = new Float64Array(count);
  let maxCourant = 0;
  let maxImbalanceFraction = 0;
  for (const [i, out] of outgoing.entries()) {
    const inc = incoming[i]!;
    const divergence = Math.abs(out - inc);
    const courant = dtS * out,
      imbalance = dtS * divergence;
    if (
      !Number.isFinite(out) ||
      !Number.isFinite(inc) ||
      divergence > ABSOLUTE_DIVERGENCE_PER_S + RELATIVE_TOLERANCE * Math.max(out, inc) ||
      !Number.isFinite(imbalance) ||
      imbalance > RELATIVE_TOLERANCE
    )
      throw new RangeError("Thermal advection requires locally balanced carrier flow.");
    if (!Number.isFinite(courant) || courant > 1)
      throw new RangeError("Thermal advection CFL exceeded.");
    maxCourant = Math.max(maxCourant, courant);
    maxImbalanceFraction = Math.max(maxImbalanceFraction, imbalance);
    resultK[i] = temperatureK[i]! * (1 - courant);
  }
  for (const { donor, receiver, perSecond } of edgesWithTransfer)
    resultK[receiver]! += temperatureK[donor]! * (dtS * perSecond);
  const initial = temperatureK.reduce((a, b) => a + b, 0);
  const final = resultK.reduce((a, b) => a + b, 0);
  const lower = Math.min(...temperatureK),
    upper = Math.max(...temperatureK);
  const margin = upper * (maxImbalanceFraction + 64 * Number.EPSILON);
  if (
    !Number.isFinite(initial) ||
    !Number.isFinite(final) ||
    Math.abs(final - initial) / initial > 1e-12 ||
    !resultK.every((t) => Number.isFinite(t) && t > 0 && t >= lower - margin && t <= upper + margin)
  )
    throw new RangeError("Thermal step failed conservation or extrema verification.");
  return { temperatureK: resultK, maxCourant, maxImbalanceFraction };
}
