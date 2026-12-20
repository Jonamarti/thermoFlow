const dot = (a, b) => a.reduce((s, x, i) => s + x * b[i], 0),
  inf = (a) => a.reduce((s, x) => Math.max(s, Math.abs(x)), 0);
function operator(N, edges) {
  const result = new Float64Array(N);
  return (q) => {
    result.fill(0);
    for (const [a, b] of edges) {
      const diff = q[a] - q[b];
      result[a] += diff;
      result[b] -= diff;
    }
    return result;
  };
}
// Diagnostic only. Work limits exclude a single topology scan and final reconstruction.
export function solveInteriorSparsePilot(
  graph,
  source,
  dt,
  rho,
  { maxIterations = 256, maxEdgeVisits = 1000000 } = {},
) {
  const maxIts = maxIterations;
  if (
    !Number.isSafeInteger(maxIts) ||
    maxIts < 1 ||
    maxIts > 256 ||
    !Number.isSafeInteger(maxEdgeVisits) ||
    maxEdgeVisits < 1 ||
    maxEdgeVisits > 1000000
  )
    throw RangeError("invalid bounded budget");
  if (!Number.isFinite(dt) || dt <= 0 || !Number.isFinite(rho) || rho <= 0)
    throw RangeError("time and density must be finite and positive");
  const N = graph.cellCount;
  if (
    !Number.isSafeInteger(N) ||
    N < 1 ||
    N > 256 ||
    !(source instanceof Float64Array) ||
    source.length !== N ||
    !source.every(Number.isFinite)
  )
    throw Error("bounded shape");
  const E = [],
    neighbors = Array.from({ length: N }, () => []),
    seenEdge = new Set();
  for (const { minusCell: a, plusCell: b } of graph.edges()) {
    if (
      !Number.isInteger(a) ||
      !Number.isInteger(b) ||
      a < 0 ||
      b < 0 ||
      a >= N ||
      b >= N ||
      a === b ||
      neighbors[a].length >= 6 ||
      neighbors[b].length >= 6
    )
      throw Error("invalid Cartesian edge");
    const key = Math.min(a, b) * N + Math.max(a, b);
    if (seenEdge.has(key)) throw Error("duplicate Cartesian edge");
    seenEdge.add(key);
    E.push([a, b]);
    neighbors[a].push(b);
    neighbors[b].push(a);
  }
  if (
    !Number.isFinite(graph.faceAreaM2) ||
    graph.faceAreaM2 <= 0 ||
    !Number.isFinite(graph.centerDistanceM) ||
    graph.centerDistanceM <= 0
  )
    throw RangeError("invalid Cartesian measures");
  const conductance = ((dt / rho) * graph.faceAreaM2) / graph.centerDistanceM;
  if (!Number.isFinite(conductance) || conductance <= 0)
    throw RangeError("unrepresentable conductance");
  const pressure = new Float64Array(N),
    scales = new Float64Array(N),
    seen = new Set(),
    components = [];
  let edgeVisits = 0;
  for (let anchor = 0; anchor < N; anchor++) {
    if (seen.has(anchor)) continue;
    const ids = [anchor];
    seen.add(anchor);
    for (const i of ids)
      for (const j of neighbors[i])
        if (!seen.has(j)) {
          seen.add(j);
          ids.push(j);
        }
    const idIndex = new Map(ids.map((id, i) => [id, i]));
    const edges = ids.flatMap((id, i) =>
      neighbors[id].filter((j) => id < j).map((j) => [i, idIndex.get(j)]),
    );
    const b = Float64Array.from(ids, (id) => source[id]);
    const scale = inf(b),
      sum = b.reduce((s, v) => s + v, 0),
      l1 = b.reduce((s, v) => s + Math.abs(v), 0);
    if (!Number.isFinite(l1) || Math.abs(sum) > 8 * ids.length * Number.EPSILON * l1)
      throw Error("incompatible component");
    if (scale === 0) {
      components.push({ anchor, iterations: 0, residual: 0 });
      continue;
    }
    const rhs = b.map((x) => x / scale),
      apply = operator(ids.length, edges),
      q = new Float64Array(ids.length),
      r = rhs.slice();
    r[0] = 0;
    let z = r.map((x, j) => (j ? x / neighbors[ids[j]].length : 0)),
      d = z.slice(),
      rz = dot(r, z),
      iterations = 0,
      residual = Infinity;
    for (;;) {
      if (iterations >= maxIts) throw Error("budget exhausted");
      edgeVisits += edges.length;
      if (edgeVisits > maxEdgeVisits) throw Error("edge budget exhausted");
      const ad = apply(d);
      ad[0] = 0;
      const den = dot(d, ad);
      if (!Number.isFinite(den) || !(den > 0) || !Number.isFinite(rz) || !(rz > 0))
        throw Error("numerical breakdown");
      const alpha = rz / den;
      for (let j = 1; j < q.length; j++) {
        q[j] += alpha * d[j];
        r[j] -= alpha * ad[j];
      }
      iterations++;
      if (inf(r) <= 1e-12) {
        edgeVisits += edges.length;
        if (edgeVisits > maxEdgeVisits) throw Error("edge budget exhausted");
        const checked = apply(q);
        residual = inf(rhs.map((x, j) => x - checked[j]));
        if (residual <= 1e-10) break;
        r.set(rhs.map((x, j) => x - checked[j]));
        r[0] = 0;
        z = r.map((x, j) => (j ? x / neighbors[ids[j]].length : 0));
        d = z.slice();
        rz = dot(r, z);
        continue;
      }
      z = r.map((x, j) => (j ? x / neighbors[ids[j]].length : 0));
      const next = dot(r, z),
        beta = next / rz;
      d = d.map((x, j) => z[j] + beta * x);
      rz = next;
    }
    for (const [i, id] of ids.entries()) {
      const value = (q[i] * scale) / conductance;
      if (!Number.isFinite(value) || (q[i] !== 0 && value === 0))
        throw Error("unrepresentable pressure");
      pressure[id] = value;
      scales[id] = scale;
    }
    components.push({ anchor, iterations, residual });
  }
  const physical = new Float64Array(N);
  for (const [a, b] of E) {
    const q = (pressure[a] - pressure[b]) * conductance;
    if (!Number.isFinite(q)) throw Error("unrepresentable reconstructed flow");
    physical[a] += q;
    physical[b] -= q;
  }
  for (let i = 0; i < N; i++)
    if (
      !Number.isFinite(physical[i]) ||
      (scales[i] && Math.abs((physical[i] - source[i]) / scales[i]) > 1e-10)
    )
      throw Error("physical flow fails reconstructed residual");
  return { pressure, components, edgeVisits };
}
