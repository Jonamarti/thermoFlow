import type { createFixedInteriorDoorTopology } from "../../mesh/src/index.js";

type Topology = ReturnType<typeof createFixedInteriorDoorTopology>;

export interface InteriorRoomCellPressure {
  readonly roomId: string;
  /** Pa in the room's canonical x-fastest cell order. */
  readonly valuesPa: Float64Array;
}

const finite = (value: number): number => {
  if (!Number.isFinite(value)) throw new RangeError("Nonfinite interior door pressure field.");
  return value;
};

/** One pressure-gradient sample per oriented shared door face. Restricted to
 * the fixed aligned uniform topology: adjacent centres are one h apart.
 * Not a full gradient, a pressure solve, or an opening material model. */
export function sampleInteriorDoorPressureGradient(
  topology: Topology,
  fields: readonly InteriorRoomCellPressure[],
) {
  const rooms = new Map(topology.rooms.map((room) => [room.id, room.cellCount]));
  const pressures = new Map<string, Float64Array>();
  for (const { roomId, valuesPa } of fields) {
    if (
      pressures.has(roomId) ||
      !(valuesPa instanceof Float64Array) ||
      valuesPa.length !== rooms.get(roomId)
    ) {
      throw new RangeError("Invalid interior room pressure ownership or length.");
    }
    for (const value of valuesPa) finite(value);
    pressures.set(roomId, valuesPa);
  }
  if (pressures.size !== rooms.size) throw new RangeError("Missing interior room pressure.");
  const h = topology.cellSizeM;
  return Object.freeze(
    topology.doors.map((door) => {
      const minus = pressures.get(door.minusRoomId)!;
      const plus = pressures.get(door.plusRoomId)!;
      const normalPaPerM = new Float64Array(door.tangentCount * door.heightCount);
      for (let ordinal = 0; ordinal < normalPaPerM.length; ordinal++) {
        const f = topology.interfaceAt(door.openingId, ordinal);
        normalPaPerM[ordinal] = finite((plus[f.plusCellIndex]! - minus[f.minusCellIndex]!) / h);
      }
      return Object.freeze({ openingId: door.openingId, normalPaPerM });
    }),
  );
}
