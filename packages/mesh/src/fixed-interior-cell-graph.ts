import type { createFixedInteriorDoorTopology } from "./fixed-interior-door-topology.js";

type Topology = ReturnType<typeof createFixedInteriorDoorTopology>;
type Axis = "x" | "y" | "z";
interface Edge {
  readonly axis: Axis;
  readonly minusCell: number;
  readonly plusCell: number;
  readonly openingId: string | null;
}

/** Geometry-only graph for the exact full-cell, closed exterior subset.
 * Streaming edges avoid allocating an object array per face. Room-local
 * x-fastest indices occupy disjoint contiguous global ranges. */
export function createFixedInteriorCellGraph(topology: Topology) {
  let offset = 0;
  const rooms = Object.freeze(
    topology.rooms.map((room) => {
      const current = Object.freeze({ roomId: room.id, offset, cellCount: room.cellCount });
      offset += room.cellCount;
      return current;
    }),
  );
  const offsets = new Map(rooms.map((room) => [room.roomId, room.offset]));
  const h = topology.cellSizeM;
  return Object.freeze({
    cellCount: topology.cellCount,
    rooms,
    cellVolumeM3: h ** 3,
    faceAreaM2: h ** 2,
    centerDistanceM: h,
    *edges(): IterableIterator<Edge> {
      for (const room of topology.rooms) {
        const [nx, ny, nz] = room.shape;
        const plane = nx * ny;
        const first = offsets.get(room.id)!;
        for (let z = 0; z < nz; z++) {
          for (let y = 0; y < ny; y++) {
            for (let x = 0; x < nx; x++) {
              const minusCell = first + x + nx * y + plane * z;
              if (x + 1 < nx)
                yield { axis: "x", minusCell, plusCell: minusCell + 1, openingId: null };
              if (y + 1 < ny)
                yield { axis: "y", minusCell, plusCell: minusCell + nx, openingId: null };
              if (z + 1 < nz)
                yield { axis: "z", minusCell, plusCell: minusCell + plane, openingId: null };
            }
          }
        }
      }
      for (const door of topology.doors) {
        const minusOffset = offsets.get(door.minusRoomId)!;
        const plusOffset = offsets.get(door.plusRoomId)!;
        for (let ordinal = 0; ordinal < door.tangentCount * door.heightCount; ordinal++) {
          const face = topology.interfaceAt(door.openingId, ordinal);
          yield {
            axis: door.axis,
            minusCell: minusOffset + face.minusCellIndex,
            plusCell: plusOffset + face.plusCellIndex,
            openingId: door.openingId,
          };
        }
      }
    },
  });
}
