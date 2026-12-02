const DEFAULT_EXTERIORS = [-30, 0, 5, 20, 50];

function finite(value, label) {
  if (typeof value !== "string" || value.trim() === "" || !Number.isFinite(Number(value))) {
    throw new RangeError(label + " must be a finite number.");
  }
  return Number(value);
}

function bounded(value, label, min, max, integer = false) {
  const n = finite(value, label);
  if (n < min || n > max || (integer && !Number.isInteger(n))) {
    throw new RangeError(label + " out of range: " + min + "–" + max);
  }
  return n;
}

/** Pure parser. Defaults reproduce the original 125-sample baseline. */
export function parseExperimentConfig(env = {}) {
  const hours = bounded(env.EXPERIMENT_HOURS ?? "24", "hours", 1, 168, true);
  const stepS = bounded(env.EXPERIMENT_STEP_S ?? "3600", "stepS", 1, 3600, true);
  if (3600 % stepS !== 0) throw new RangeError("stepS must divide 3600 exactly.");
  const initialC = bounded(env.EXPERIMENT_INITIAL_C ?? "20", "initialC", -30, 50);
  const exteriorsC =
    env.EXPERIMENT_EXTERIORS_C === undefined
      ? [...DEFAULT_EXTERIORS]
      : env.EXPERIMENT_EXTERIORS_C.split(",").map((value) => bounded(value, "exteriorC", -30, 50));
  if (exteriorsC.length > 16 || new Set(exteriorsC).size !== exteriorsC.length) {
    throw new RangeError("Use 1–16 distinct exterior temperatures.");
  }
  const advances = ((hours * 3600) / stepS) * exteriorsC.length;
  if (advances > 2_000_000) throw new RangeError("Experiment exceeds 2 million advances.");
  return Object.freeze({ hours, stepS, initialC, exteriorsC: Object.freeze(exteriorsC), advances });
}
