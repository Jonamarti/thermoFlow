import type { createFixedInteriorDoorTopology } from "../../mesh/src/index.js";

type Topology = ReturnType<typeof createFixedInteriorDoorTopology>;
export interface InteriorDoorNormalVelocity {
  readonly openingId: string;
  /** m/s, positive from the low-side room to the high-side room. */
  readonly valuesMps: Float64Array;
}

const finite = (value: number): number => {
  if (!Number.isFinite(value)) throw new RangeError("Nonfinite interior door volume flux.");
  return value;
};

/** Door contributions only: stores one shared signed flux q=A*u and enters
 * +q in the minus cell, -q in the plus cell (outward convention). Does not
 * include room-interior faces, project pressure, or run a time step. */
export function accumulateInteriorDoorVolumeFlux(
  topology: Topology,
  velocities: readonly InteriorDoorNormalVelocity[],
) {
  const openingById = new Map(topology.doors.map((door) => [door.openingId, door]));
  const fields = new Map<string, Float64Array>();
  for (const { openingId, valuesMps } of velocities) {
    const door = openingById.get(openingId);
    if (
      !door ||
      fields.has(openingId) ||
      !(valuesMps instanceof Float64Array) ||
      valuesMps.length !== door.tangentCount * door.heightCount
    ) {
      throw new RangeError("Invalid interior door velocity ownership or length.");
    }
    for (const value of valuesMps) finite(value);
    fields.set(openingId, valuesMps);
  }
  if (fields.size !== topology.doors.length)
    throw new RangeError("Missing interior door velocity.");
  const byRoom = new Map(
    topology.rooms.map((room) => [
      room.id,
      {
        roomId: room.id,
        outwardM3PerSByCell: new Float64Array(room.cellCount),
        signedOutwardM3PerS: 0,
        incomingM3PerS: 0,
        outgoingM3PerS: 0,
      },
    ]),
  );
  const byOpening = [];
  for (const door of topology.doors) {
    const values = fields.get(door.openingId)!;
    const low = byRoom.get(door.minusRoomId)!;
    const high = byRoom.get(door.plusRoomId)!;
    let lowToHigh = 0,
      highToLow = 0;
    for (const [ordinal, velocity] of values.entries()) {
      if (velocity === 0) continue;
      const face = topology.interfaceAt(door.openingId, ordinal);
      const q = finite(velocity * face.areaM2);
      low.outwardM3PerSByCell[face.minusCellIndex] = finite(
        low.outwardM3PerSByCell[face.minusCellIndex]! + q,
      );
      high.outwardM3PerSByCell[face.plusCellIndex] = finite(
        high.outwardM3PerSByCell[face.plusCellIndex]! - q,
      );
      if (q > 0) lowToHigh = finite(lowToHigh + q);
      else highToLow = finite(highToLow - q);
    }
    byOpening.push(
      Object.freeze({
        openingId: door.openingId,
        lowToHighM3PerS: lowToHigh,
        highToLowM3PerS: highToLow,
        netLowToHighM3PerS: finite(lowToHigh - highToLow),
      }),
    );
    low.incomingM3PerS = finite(low.incomingM3PerS + highToLow);
    low.outgoingM3PerS = finite(low.outgoingM3PerS + lowToHigh);
    high.incomingM3PerS = finite(high.incomingM3PerS + lowToHigh);
    high.outgoingM3PerS = finite(high.outgoingM3PerS + highToLow);
  }
  for (const room of byRoom.values()) {
    // The local field is independent evidence; do not generate its sum from
    // totals of the signed door ledger. Roundoff may make the two differ.
    room.signedOutwardM3PerS = room.outwardM3PerSByCell.reduce((n, x) => finite(n + x), 0);
    Object.freeze(room);
  }
  const components = topology.components.map((roomIds) => {
    let netOutwardM3PerS = 0;
    for (const id of roomIds)
      netOutwardM3PerS = finite(netOutwardM3PerS + byRoom.get(id)!.signedOutwardM3PerS);
    return Object.freeze({ roomIds, netOutwardM3PerS });
  });
  return Object.freeze({
    rooms: Object.freeze([...byRoom.values()]),
    openings: Object.freeze(byOpening),
    components: Object.freeze(components),
  });
}
