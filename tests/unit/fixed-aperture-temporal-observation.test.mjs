import test from "node:test";
import assert from "node:assert/strict";
import { scenarioBuildingKey } from "../../dist/packages/domain/src/index.js";
import { FixedMultiApertureConvectionSimulation } from "../../dist/packages/simulation/src/index.js";

const insulated = {
  conductivityWmK: 0,
  viscosityM2S: 0,
  thermalExpansionPerK: 0.01,
  gravityMps2: 10,
};
function near(actual, expected, tolerance = 1e-9) {
  assert.ok(Math.abs(actual - expected) <= tolerance, actual + " != " + expected);
}

function fixture(lengths, h, plans, active = plans.map((p) => p[0])) {
  const [widthM, depthM, heightM] = lengths;
  const building = {
    schemaVersion: 1,
    id: "multi-clock",
    heightM,
    rooms: [{ id: "room", xM: 0, yM: 0, widthM, depthM }],
    openings: plans.map(([id, wallId, offsetM, widthM, sillM, heightM]) => ({
      id,
      wallId,
      kind: "window",
      offsetM,
      widthM,
      sillM,
      heightM,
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
    roomTemperatures: [{ roomId: "room", temperatureK: 300 }],
    exteriorTemperatureK: 300,
    openingStates: plans.map(([id]) => ({
      openingId: id,
      mode: active.includes(id) ? "casement" : "closed",
      angleRad: active.includes(id) ? Math.PI / 2 : 0,
      shutter: null,
    })),
    mesh: { cellSizeM: h },
    time: { durationS: 1, maxStepS: 0.125 },
  };
  return { building, scenario };
}

function pair(active = ["low", "high"]) {
  const { building, scenario } = fixture(
    [1, 1, 2],
    1,
    [
      ["low", "x:0:0:1000", 0, 1, 0, 1],
      ["high", "x:1000:0:1000", 0, 1, 1, 1],
    ],
    active,
  );
  return { building, scenario };
}

// Laboratory: right-endpoint projected velocities from a committed one-step snapshot.
const finite = (x, label) => {
  if (!Number.isFinite(x)) throw new RangeError(label);
  return x;
};
const nonempty = (x) => typeof x === "string" && x.length > 0;
const positive = (x, label) => {
  if (!Number.isFinite(x) || x <= 0) throw new RangeError(label);
  return x;
};
function createTemporalFaceObserver(topology, input) {
  if (!nonempty(topology) || !Array.isArray(input) || input.length === 0)
    throw new TypeError("fixed topology and faces required");
  const ids = new Set();
  const faces = input.map(({ id, opening, area, sign }) => {
    if (!nonempty(id) || !nonempty(opening) || ids.has(id) || (sign !== 1 && sign !== -1))
      throw new TypeError("invalid face identity or outward sign");
    ids.add(id);
    return Object.freeze({
      id,
      opening,
      area: positive(area, "positive fixed area required"),
      sign,
    });
  });
  let done = 0,
    elapsed = 0;
  let buckets = faces.map(() => [0, 0]);
  function observe({
    topology: sampleTopology,
    elapsedS,
    dtS,
    totalAccepted,
    accepted,
    attempts,
    normalVelocities,
  }) {
    if (sampleTopology !== topology) throw new RangeError("fixed aperture topology changed");
    const step = positive(dtS, "positive physical step required");
    if (
      accepted !== 1 ||
      attempts !== 1 ||
      !Number.isSafeInteger(totalAccepted) ||
      totalAccepted !== done + 1
    )
      throw new RangeError("expected one consecutive committed step without retry");
    const stamp = positive(elapsedS, "positive committed time required");
    const delta = stamp - elapsed;
    // Floating subtraction may lose a few ulps for non-dyadic stamps. Never accept a duplicate/retrograde stamp.
    if (delta <= 0 || Math.abs(delta - step) > 4 * Number.EPSILON * Math.max(stamp, step))
      throw new RangeError("inconsistent committed time and physical step");
    if (!(normalVelocities instanceof Map) || normalVelocities.size !== faces.length)
      throw new RangeError("face identity/cardinality changed");
    const candidate = faces.map(({ id, area, sign }, i) => {
      const v = finite(normalVelocities.get(id), "finite velocity for each fixed face required");
      const vol = finite(step * finite(sign * area * v, "nonfinite flux"), "nonfinite step volume");
      const [out, inward] = buckets[i];
      return [
        finite(out + Math.max(0, vol), "nonfinite total"),
        finite(inward + Math.max(0, -vol), "nonfinite total"),
      ];
    });
    summarize(candidate, stamp); // Reject nonfinite aggregates before changing accepted observations.
    buckets = candidate;
    elapsed = stamp;
    done = totalAccepted;
  }
  function summarize(volumes, time) {
    const faceVolumes = faces.map((f, i) => ({
      id: f.id,
      opening: f.opening,
      outM3: volumes[i][0],
      inM3: volumes[i][1],
    }));
    const parts = new Map();
    for (const f of faceVolumes) {
      const sum = parts.get(f.opening) ?? [0, 0, 0, 0];
      sum[0] += f.outM3;
      sum[1] += f.inM3;
      sum[2] += Math.abs(f.outM3 - f.inM3);
      sum[3] += Math.min(f.outM3, f.inM3);
      parts.set(
        f.opening,
        sum.map((x) => finite(x, "nonfinite opening projection")),
      );
    }
    const rate = (value) => finite(value / time, "nonfinite volume rate");
    const byOpening = [...parts].map(([opening, [outM3, inM3, absNet, reversal]]) => ({
      opening,
      outM3,
      inM3,
      netOutM3: outM3 - inM3,
      meanInstantGrossM3S: rate(outM3) / 2 + rate(inM3) / 2,
      grossOfMeanM3S: rate(absNet / 2),
      gapM3S: rate(reversal),
    }));
    return { byOpening, faceVolumes };
  }
  function snapshot() {
    if (done === 0) return { accepted: 0, elapsedS: 0, byOpening: [], faceVolumes: [] };
    return { accepted: done, elapsedS: elapsed, ...summarize(buckets, elapsed) };
  }
  return { observe, snapshot };
}

const fs = [
  { id: "one", opening: "window", area: 2, sign: 1 },
  { id: "two", opening: "window", area: 1, sign: -1 },
];
const step = (dtS, elapsedS, totalAccepted, normalVelocities) => ({
  dtS,
  elapsedS,
  totalAccepted,
  normalVelocities: new Map(normalVelocities),
  topology: "room-A",
  accepted: 1,
  attempts: 1,
});
const dt = (d, t, n, v, w) =>
  step(d, t, n, [
    ["one", v],
    ["two", w],
  ]);
test("integrates uneven actual solver steps across sign reversals, not by frame", () => {
  const watch = createTemporalFaceObserver("room-A", fs);
  watch.observe(dt(0.25, 0.25, 1, 1, 2));
  watch.observe(
    step(0.75, 1, 2, [
      ["two", -2],
      ["one", -1],
    ]),
  );
  assert.deepEqual(watch.snapshot(), {
    accepted: 2,
    elapsedS: 1,
    byOpening: [
      {
        opening: "window",
        outM3: 2,
        inM3: 2,
        netOutM3: 0,
        meanInstantGrossM3S: 2,
        grossOfMeanM3S: 1,
        gapM3S: 1,
      },
    ],
    faceVolumes: [
      { id: "one", opening: "window", outM3: 0.5, inM3: 1.5 },
      { id: "two", opening: "window", outM3: 1.5, inM3: 0.5 },
    ],
  });
});
test("retains the difference hidden by identical unsigned band totals", () => {
  const hold = createTemporalFaceObserver("room-A", fs),
    switching = createTemporalFaceObserver("room-A", fs);
  for (const w of [hold, switching]) w.observe(dt(0.5, 0.5, 1, 1, 2));
  hold.observe(dt(0.5, 1, 2, 1, 2));
  switching.observe(dt(0.5, 1, 2, -1, -2));
  const h = hold.snapshot().byOpening[0],
    s = switching.snapshot().byOpening[0];
  for (const key of ["inM3", "outM3", "netOutM3", "meanInstantGrossM3S"])
    assert.equal(h[key], s[key]);
  assert.equal(h.grossOfMeanM3S, 2);
  assert.equal(s.grossOfMeanM3S, 0);
  assert.equal(s.gapM3S, 2);
});
test("rejects duplicate, multi-step, skipped, retry, topology, missing and nonfinite samples atomically", () => {
  const watch = createTemporalFaceObserver("room-A", fs);
  watch.observe(dt(0.125, 0.125, 1, 1, 2));
  const before = watch.snapshot(),
    next = dt(0.125, 0.25, 2, 1, 2);
  for (const [patch, re] of [
    [{ topology: "new" }, /topology/],
    [{ totalAccepted: 1 }, /consecutive/],
    [{ totalAccepted: 3 }, /consecutive/],
    [{ accepted: 2 }, /consecutive/],
    [{ attempts: 2 }, /consecutive/],
    [{ elapsedS: 0.125 }, /time/],
    [{ elapsedS: 0.29 }, /time/],
    [{ dtS: 0 }, /physical step/],
    [
      {
        normalVelocities: new Map([
          ["one", 1],
          ["foreign", 2],
        ]),
      },
      /velocity/,
    ],
    [
      {
        normalVelocities: new Map([
          ["one", 1],
          ["two", Infinity],
        ]),
      },
      /velocity/,
    ],
  ]) {
    assert.throws(() => watch.observe({ ...next, ...patch }), re);
    assert.deepEqual(watch.snapshot(), before);
  }
  watch.observe(next);
  assert.equal(watch.snapshot().accepted, 2);
});
test("checks descriptor validity and keeps openings separate even under global balance", () => {
  assert.throws(() => createTemporalFaceObserver("room-A", [fs[0], fs[0]]), /identity/);
  assert.throws(() => createTemporalFaceObserver("room-A", [{ ...fs[0], sign: 0 }]), /identity/);
  assert.throws(() => createTemporalFaceObserver("room-A", [{ ...fs[0], area: 0 }]), /area/);
  const watch = createTemporalFaceObserver("room-A", [fs[0], { ...fs[1], opening: "door" }]);
  watch.observe(dt(0.1, 0.1, 1, 1, 2));
  watch.observe(dt(0.2, 0.3, 2, 1, 2));
  const [win, door] = watch.snapshot().byOpening;
  assert.equal(win.netOutM3 + door.netOutM3, 0);
  assert(win.netOutM3 > 0);
  assert(door.netOutM3 < 0);
  assert.equal(win.meanInstantGrossM3S, win.grossOfMeanM3S);
  assert.equal(door.meanInstantGrossM3S, door.grossOfMeanM3S);
});
test("rejects a nonfinite sum of finite face volumes without retaining a partial sample", () => {
  const watch = createTemporalFaceObserver("room-A", [
    { id: "one", opening: "window", area: 1, sign: 1 },
    { id: "two", opening: "window", area: 1, sign: 1 },
  ]);
  const before = watch.snapshot();
  assert.throws(() => watch.observe(dt(1, 1, 1, 1e308, 1e308)), /nonfinite opening projection/);
  assert.deepEqual(watch.snapshot(), before);
  watch.observe(dt(1, 1, 1, 2, -3));
  assert.equal(watch.snapshot().byOpening[0].netOutM3, -1);
});

test("accepted right-endpoint face volumes match existing ledgers at unequal physical steps", () => {
  const { building, scenario } = pair();
  scenario.roomTemperatures[0].temperatureK = 305;
  const sim = new FixedMultiApertureConvectionSimulation(building, scenario, insulated);
  const grid = sim.grid;
  const faces = grid.apertures.flatMap((a) =>
    Array.from({ length: a.zEndIndex - a.zStartIndex }, (_, k) =>
      Array.from({ length: a.tangentEndIndex - a.tangentStartIndex }, (_, j) => {
        const h = a.zStartIndex + k,
          t = a.tangentStartIndex + j;
        const i =
          a.axis === "x"
            ? grid.faceIndex("x", a.facePlaneIndex, t, h)
            : grid.faceIndex("y", t, a.facePlaneIndex, h);
        return {
          id: a.openingId,
          axis: a.axis,
          index: i,
          mult: a.outwardSign * grid.faceInfo(a.axis, i).areaM2,
          plus: 0,
          minus: 0,
        };
      }),
    ).flat(),
  );
  const targets = [0.03125, 0.125, 0.1875, 0.3125];
  const watch = createTemporalFaceObserver(
    "fixture-v1",
    faces.map((f) => ({
      id: f.axis + ":" + f.index,
      opening: f.id,
      area: Math.abs(f.mult),
      sign: Math.sign(f.mult),
    })),
  );
  let prev = 0,
    count = 0;
  for (const time of targets) {
    sim.advanceTo(time);
    const s = sim.snapshot();
    assert.equal(s.lastAdvance.accepted, 1);
    assert.equal(s.work.accepted, ++count);
    const dt = s.lastStep.dtS;
    assert.equal(dt, time - prev);
    prev = time;
    watch.observe({
      topology: "fixture-v1",
      elapsedS: s.elapsedS,
      dtS: dt,
      totalAccepted: s.work.accepted,
      accepted: s.lastAdvance.accepted,
      attempts: s.lastAdvance.attempts,
      normalVelocities: new Map(
        faces.map((f) => [f.axis + ":" + f.index, s.velocity[f.axis][f.index]]),
      ),
    });
    for (const f of faces) {
      const q = f.mult * s.velocity[f.axis][f.index];
      f.plus += dt * Math.max(0, q);
      f.minus += dt * Math.max(0, -q);
    }
    for (const entry of s.balanceByOpening) {
      const fs = faces.filter((f) => f.id === entry.openingId);
      assert(fs.length > 0);
      const sum = (key) => fs.reduce((total, f) => total + f[key], 0);
      const observed = watch.snapshot().byOpening.find((x) => x.opening === entry.openingId);
      assert(observed);
      near(observed.outM3, entry.grossOutflowM3, 1e-14);
      near(observed.inM3, entry.grossInflowM3, 1e-14);
      near(observed.netOutM3, entry.netOutwardM3, 1e-14);
      near(observed.meanInstantGrossM3S - observed.grossOfMeanM3S, observed.gapM3S, 1e-14);
      near(sum("plus"), entry.grossOutflowM3, 1e-14);
      near(sum("minus"), entry.grossInflowM3, 1e-14);
      near(sum("plus") - sum("minus"), entry.netOutwardM3, 1e-14);
    }
  }
  assert(faces.some((f) => f.plus > 0));
  assert(faces.some((f) => f.minus > 0));
  const instant = faces.reduce((s, f) => s + f.plus + f.minus, 0) / (2 * prev);
  const mean = faces.reduce((s, f) => s + Math.abs(f.plus - f.minus), 0) / (2 * prev);
  const reversal = faces.reduce((s, f) => s + Math.min(f.plus, f.minus), 0) / prev;
  near(instant - mean, reversal, 1e-14);
});
test("a snapshot after a multi-step advance cannot represent all accepted samples", () => {
  const { building, scenario } = pair();
  const sim = new FixedMultiApertureConvectionSimulation(building, scenario, insulated);
  sim.advanceTo(0.25);
  const s = sim.snapshot();
  assert.equal(s.lastAdvance.accepted, 2);
  assert.equal(s.lastStep.dtS, 0.125);
  assert.equal(s.elapsedS, 0.25);
  const watch = createTemporalFaceObserver("fixture-v1", [
    { id: "only", opening: "room", area: 1, sign: 1 },
  ]);
  assert.throws(
    () =>
      watch.observe({
        topology: "fixture-v1",
        elapsedS: s.elapsedS,
        dtS: s.lastStep.dtS,
        totalAccepted: s.work.accepted,
        accepted: s.lastAdvance.accepted,
        attempts: s.lastAdvance.attempts,
        normalVelocities: new Map([["only", 0]]),
      }),
    /consecutive/,
  );
  assert.equal(watch.snapshot().accepted, 0);
});
