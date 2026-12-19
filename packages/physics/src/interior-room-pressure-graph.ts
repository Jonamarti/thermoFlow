import type { createFixedInteriorDoorTopology } from "../../mesh/src/index.js";

type Topology = ReturnType<typeof createFixedInteriorDoorTopology>;
interface DoorConductance {
  readonly openingId: string;
  readonly conductanceM3PerSPa: number;
}
interface RoomValue {
  readonly roomId: string;
  readonly value: number;
}
const finite = (n: number): number => {
  if (!Number.isFinite(n)) throw new RangeError("Interior pressure graph requires finite values.");
  return n;
};

/** Reference room graph only, not a MAC pressure projection. Conductances
 * are explicit diagnostic inputs, not inferred physical door coefficients. */
export function createInteriorRoomPressureGraph(
  topology: Topology,
  conductances: readonly DoorConductance[],
) {
  const doorIds = new Set(topology.doors.map((door) => door.openingId));
  const supplied = new Map<string, number>();
  for (const { openingId, conductanceM3PerSPa: g } of conductances) {
    if (!doorIds.has(openingId) || supplied.has(openingId) || !Number.isFinite(g) || g <= 0) {
      throw new RangeError("Each open interior door needs one positive finite conductance.");
    }
    supplied.set(openingId, g);
  }
  if (supplied.size !== doorIds.size) throw new RangeError("Missing interior door conductance.");
  const roomIds = new Set(topology.rooms.map((room) => room.id));
  const references = Object.freeze(
    topology.components.map((roomIds) =>
      Object.freeze({
        roomIds,
        referenceRoomId: roomIds[0]!,
      }),
    ),
  );
  const edges = Object.freeze(
    topology.doors.map((door) =>
      Object.freeze({
        openingId: door.openingId,
        minusRoomId: door.minusRoomId,
        plusRoomId: door.plusRoomId,
        conductanceM3PerSPa: supplied.get(door.openingId)!,
      }),
    ),
  );
  function field(values: readonly RoomValue[]) {
    const byId = new Map<string, number>();
    for (const { roomId, value } of values) {
      if (!roomIds.has(roomId) || byId.has(roomId))
        throw new RangeError("Invalid pressure graph room field.");
      byId.set(roomId, finite(value));
    }
    if (byId.size !== roomIds.size) throw new RangeError("Incomplete pressure graph room field.");
    return byId;
  }
  return Object.freeze({
    edges,
    references,
    /** Set the lexically first room of every closed component to zero. */
    normalizePressure(pressurePa: readonly RoomValue[]) {
      const byId = field(pressurePa);
      for (const group of references) {
        const shift = byId.get(group.referenceRoomId)!;
        for (const id of group.roomIds) byId.set(id, finite(byId.get(id)! - shift));
      }
      return Object.freeze(
        topology.rooms.map((r) => Object.freeze({ roomId: r.id, value: byId.get(r.id)! })),
      );
    },
    /** Lp in outward volume-rate units. Each linear edge is entered once. */
    pressureResponse(pressurePa: readonly RoomValue[]) {
      const pressure = field(pressurePa);
      const values = new Map(topology.rooms.map((room) => [room.id, 0]));
      let quadraticPowerW = 0;
      const fluxes = edges.map((edge) => {
        const dp = finite(pressure.get(edge.minusRoomId)! - pressure.get(edge.plusRoomId)!);
        const q = finite(edge.conductanceM3PerSPa * dp);
        values.set(edge.minusRoomId, finite(values.get(edge.minusRoomId)! + q));
        values.set(edge.plusRoomId, finite(values.get(edge.plusRoomId)! - q));
        quadraticPowerW = finite(quadraticPowerW + dp * q);
        return Object.freeze({ openingId: edge.openingId, lowToHighM3PerS: q });
      });
      return Object.freeze({
        rooms: Object.freeze(
          topology.rooms.map((r) => Object.freeze({ roomId: r.id, value: values.get(r.id)! })),
        ),
        fluxes: Object.freeze(fluxes),
        quadraticPowerW,
      });
    },
    /** Reject a source/sink imbalance in *any* closed component. A globally
     * balanced but disconnected RHS cannot be made solvable by one gauge. */
    validateClosedSource(sourceM3PerS: readonly RoomValue[]) {
      const source = field(sourceM3PerS);
      return Object.freeze(
        references.map((group) => {
          let residual = 0,
            l1 = 0;
          for (const id of group.roomIds) {
            const value = source.get(id)!;
            residual = finite(residual + value);
            l1 = finite(l1 + Math.abs(value));
          }
          // Float64 summation allowance only, no physical permeability or
          // removal of net source. Keep a one-room isolated source exact.
          const tolerance =
            group.roomIds.length === 1 ? 0 : 8 * group.roomIds.length * Number.EPSILON * l1;
          if (Math.abs(residual) > tolerance)
            throw new RangeError("Unbalanced closed pressure component: " + group.referenceRoomId);
          return Object.freeze({
            referenceRoomId: group.referenceRoomId,
            residualM3PerS: residual,
            toleranceM3PerS: tolerance,
          });
        }),
      );
    },
  });
}
