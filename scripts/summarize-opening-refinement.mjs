// Offline derived evidence only. Never changes the solver, inputs or existing checks.
const geometryToleranceM = 1e-10;
const aligned = (a, b) => Math.abs(a - b) <= geometryToleranceM;

function requireFact(ok, message) {
  if (!ok) throw new RangeError(message);
}

export function groupFluxBands(bands, supports) {
  requireFact(bands.length > 0 && supports.length > 0, "Opening support must not be empty.");
  let index = 0;
  let previousTop = supports[0].zLowM;
  const grouped = supports.map(({ zLowM, zHighM }) => {
    requireFact(aligned(zLowM, previousTop) && zHighM > zLowM, "Discontinuous opening support.");
    let z = zLowM;
    let inflowM3S = 0;
    let outflowM3S = 0;
    while (index < bands.length && z < zHighM - geometryToleranceM) {
      const row = bands[index++];
      requireFact(
        aligned(row.zLowM, z) && row.zHighM > z && row.zHighM <= zHighM + geometryToleranceM,
        "Opening band cannot be assigned without splitting.",
      );
      requireFact(
        [row.inflowM3S, row.outflowM3S].every((value) => Number.isFinite(value) && value >= 0),
        "Invalid gross flow.",
      );
      inflowM3S += row.inflowM3S;
      outflowM3S += row.outflowM3S;
      z = row.zHighM;
    }
    requireFact(aligned(z, zHighM), "Opening band coverage is incomplete.");
    previousTop = z;
    return { zLowM, zHighM, inflowM3S, outflowM3S };
  });
  requireFact(index === bands.length, "Unused opening bands.");
  return grouped;
}

function compareOpening(a, b) {
  const support = a.bands.length <= b.bands.length ? a.bands : b.bands;
  const coarseA = groupFluxBands(a.bands, support);
  const coarseB = groupFluxBands(b.bands, support);
  const bands = coarseA.map((row, i) => {
    const inflowDeltaM3S = coarseB[i].inflowM3S - row.inflowM3S;
    const outflowDeltaM3S = coarseB[i].outflowM3S - row.outflowM3S;
    return {
      zLowM: row.zLowM,
      zHighM: row.zHighM,
      inflowDeltaM3S,
      outflowDeltaM3S,
      grossMismatchM3S: Math.abs(inflowDeltaM3S) + Math.abs(outflowDeltaM3S),
    };
  });
  return {
    openingId: a.openingId,
    inflowDeltaM3S: bands.reduce((sum, row) => sum + row.inflowDeltaM3S, 0),
    outflowDeltaM3S: bands.reduce((sum, row) => sum + row.outflowDeltaM3S, 0),
    grossProfileMismatchM3S: bands.reduce((sum, row) => sum + row.grossMismatchM3S, 0),
    bands,
  };
}

export function compareNamedOpenings(a, b) {
  const index = new Map(b.map((profile) => [profile.openingId, profile]));
  requireFact(
    a.length === b.length &&
      index.size === b.length &&
      new Set(a.map((profile) => profile.openingId)).size === a.length,
    "Opening lists differ or contain duplicates.",
  );
  return a.map((profile) => {
    const other = index.get(profile.openingId);
    requireFact(other !== undefined, "Missing matching opening.");
    return compareOpening(profile, other);
  });
}

export function summarizeOpeningRefinement(result) {
  const getFinal = ({ h, dt }) => result.cases.find((c) => c.h === h && c.dt === dt)?.rows.at(-1);
  return result.comparisons
    .filter((pair) => pair.supportH === result.cases.reduce((h, c) => Math.max(h, c.h), 0))
    .map(({ a, b, kind, supportH }) => {
      const first = getFinal(a);
      const second = getFinal(b);
      requireFact(
        first && second && first.elapsedS === second.elapsedS,
        "Unpaired simulation times.",
      );
      return {
        kind,
        a,
        b,
        fieldComparisonSupportM: supportH,
        elapsedS: first.elapsedS,
        roomInflowDeltaM3S: second.inflowM3S - first.inflowM3S,
        roomOutflowDeltaM3S: second.outflowM3S - first.outflowM3S,
        roomApertureEnergyDeltaJ:
          second.balance.apertureThermalEnergyJ - first.balance.apertureThermalEnergyJ,
        openings: compareNamedOpenings(first.heightProfiles, second.heightProfiles),
      };
    });
}
