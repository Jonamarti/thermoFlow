import {
  createFixedInteriorCellGraph,
  type createFixedInteriorDoorTopology,
} from "../../mesh/src/index.js";
import { projectClosedInteriorFaceRatesReference } from "./interior-cell-pressure-reference.js";
import type { MacFaceField } from "./sealed-mac-operators.js";

type Topology = ReturnType<typeof createFixedInteriorDoorTopology>;
const axes = ["x", "y", "z"] as const;

export interface InteriorRoomMacVelocity {
  readonly roomId: string;
  readonly velocitiesMps: MacFaceField;
}

/** Fixed, aligned, closed-exterior diagnostic, at most 32 cells. Door aliases
 * use the same positive axis sign: one finite velocity, not an average of
 * two predictors. Input fields are read-only; outputs are detached. */
export function projectClosedInteriorMacVelocitiesReference(
  topology: Topology,
  fields: readonly InteriorRoomMacVelocity[],
  dtS: number,
  densityKgPerM3: number,
) {
  if (
    !Number.isSafeInteger(topology.cellCount) ||
    topology.cellCount < 1 ||
    topology.cellCount > 32
  )
    throw new RangeError("Dense reference supports 1–32 cells.");
  const byId = new Map(fields.map(({ roomId, velocitiesMps }) => [roomId, velocitiesMps]));
  if (byId.size !== fields.length || fields.length !== topology.rooms.length)
    throw new RangeError("Expected exactly one MAC field per room.");
  const output = new Map<string, MacFaceField>();
  for (const {
    id,
    shape: [nx, ny, nz],
  } of topology.rooms) {
    const field = byId.get(id);
    if (!field) throw new RangeError("Missing room MAC field: " + id);
    const counts = { x: (nx + 1) * ny * nz, y: nx * (ny + 1) * nz, z: nx * ny * (nz + 1) };
    for (const axis of axes) {
      if (
        !(field[axis] instanceof Float64Array) ||
        field[axis].length !== counts[axis] ||
        !field[axis].every(Number.isFinite)
      )
        throw new RangeError("Invalid room MAC field: " + id + ":" + axis);
    }
    output.set(id, {
      x: new Float64Array(counts.x),
      y: new Float64Array(counts.y),
      z: new Float64Array(counts.z),
    });
  }
  const graph = createFixedInteriorCellGraph(topology);
  const addresses = Array.from(graph.edgesWithMacAddresses());
  const used = new Set<string>();
  const key = (roomId: string, axis: string, index: number) =>
    JSON.stringify([roomId, axis, index]);
  const provisionalM3PerS = Float64Array.from(addresses, ({ aliases }) => {
    const first = aliases[0]!;
    const velocity = byId.get(first.roomId)![first.axis][first.index]!;
    for (const { roomId, axis, index } of aliases) {
      if (byId.get(roomId)![axis][index] !== velocity)
        throw new RangeError("Unequal shared door MAC aliases.");
      used.add(key(roomId, axis, index));
    }
    const rate = velocity * graph.faceAreaM2;
    if (!Number.isFinite(rate) || (rate === 0 && velocity !== 0))
      throw new RangeError("Unrepresentable provisional MAC volume rate.");
    return rate;
  });
  for (const [roomId, field] of byId) {
    for (const axis of axes) {
      for (const [index, velocity] of field[axis].entries()) {
        if (velocity !== 0 && !used.has(key(roomId, axis, index)))
          throw new RangeError("Nonzero velocity on a closed MAC face.");
      }
    }
  }
  const result = projectClosedInteriorFaceRatesReference(
    graph,
    provisionalM3PerS,
    dtS,
    densityKgPerM3,
  );
  for (const [i, { aliases }] of addresses.entries()) {
    const rate = result.correctedM3PerS[i]!;
    const velocity = rate / graph.faceAreaM2;
    if (!Number.isFinite(velocity) || (velocity === 0 && rate !== 0))
      throw new RangeError("Unrepresentable corrected MAC velocity.");
    for (const { roomId, axis, index } of aliases) output.get(roomId)![axis][index] = velocity;
  }
  return {
    ...result,
    rooms: Array.from(output, ([roomId, velocitiesMps]) => ({ roomId, velocitiesMps })),
  };
}
