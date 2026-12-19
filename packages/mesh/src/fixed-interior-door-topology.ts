import { inspectBuilding, inspectScenario } from "../../domain/src/index.js";
import { MAX_GRID_CELLS, type Vector3 } from "./rectangular-mac-lattice.js";

const compareIds = (a: string, b: string) => (a < b ? -1 : a > b ? 1 : 0);
const vector = (x: number, y: number, z: number): Vector3 => Object.freeze([x, y, z] as const);

// Domain geometry is already canonicalized to millimetres. The requested
// cell size is not; reject it rather than changing the user's requested mesh.
function aligned(valueM: number, spacingMm: number): number {
  const scale = valueM * 1000;
  const mm = Math.round(scale);
  if (!Number.isSafeInteger(mm) || Math.abs(mm - scale) > 1e-6 || mm % spacingMm !== 0) {
    throw new RangeError("Interior door topology requires exact common-grid alignment.");
  }
  return mm / spacingMm;
}

export interface InteriorDoorRange {
  readonly openingId: string;
  readonly axis: "x" | "y";
  readonly planeIndex: number;
  readonly tangentStartIndex: number;
  readonly zStartIndex: number;
  readonly tangentCount: number;
  readonly heightCount: number;
  readonly minusRoomId: string;
  readonly plusRoomId: string;
  readonly areaM2: number;
}

export interface InteriorDoorInterface {
  readonly centerM: Vector3;
  readonly areaM2: number;
  readonly minusCellIndex: number;
  readonly plusCellIndex: number;
}

/** Fixed no-exterior-flow geometry only. No pressure, clock, masks for
 * dynamic openings or changes to the existing single-room solvers. */
export function createFixedInteriorDoorTopology(buildingInput: unknown, scenarioInput: unknown) {
  const geometry = inspectBuilding(buildingInput);
  const building = geometry.document;
  const scenario = inspectScenario(scenarioInput, building);
  if (building.rooms.length < 2) throw new RangeError("Expected multiple rooms.");
  const h = scenario.mesh.cellSizeM;
  const step = Math.round(h * 1000);
  if (!Number.isSafeInteger(step) || step <= 0 || Math.abs(step - h * 1000) > 1e-6) {
    throw new RangeError("Interior door topology requires a positive whole-mm cell size.");
  }
  const cellSizeM = step / 1000;
  const nz = aligned(building.heightM, step);
  let cellCount = 0;
  const rooms = Object.freeze(
    building.rooms
      .map((room) => {
        const origin = vector(aligned(room.xM, step), aligned(room.yM, step), 0);
        const shape = vector(aligned(room.widthM, step), aligned(room.depthM, step), nz);
        const cells = shape[0] * shape[1] * shape[2];
        cellCount += cells;
        if (!Number.isSafeInteger(cellCount) || cellCount > MAX_GRID_CELLS || cells <= 0) {
          throw new RangeError("Interior door topology exceeds grid budget.");
        }
        return Object.freeze({ id: room.id, origin, shape, cellCount: cells });
      })
      .sort((a, b) => compareIds(a.id, b.id)),
  );
  const byRoom = new Map(rooms.map((room) => [room.id, room]));
  const adjacency = new Map(rooms.map((room) => [room.id, new Set<string>()]));
  const openings = new Map(building.openings.map((door) => [door.id, door]));
  const walls = new Map(geometry.walls.map((wall) => [wall.id, wall]));
  const doors = Object.freeze(
    scenario.openingStates
      .filter((state) => state.mode !== "closed")
      .map((state) => {
        const opening = openings.get(state.openingId);
        const wall = opening && walls.get(opening.wallId);
        if (
          !opening ||
          !wall?.negativeRoomId ||
          !wall.positiveRoomId ||
          opening.kind !== "door" ||
          opening.shutter ||
          state.mode !== "hinged" ||
          state.angleRad !== Math.PI / 2
        ) {
          throw new RangeError("Only fully open, unobstructed interior doors are supported.");
        }
        // Both endpoints are aligned independently, not merely the width. Millimetre
        // canonicalization avoids different binary origins on the two sides.
        const which = wall.axis === "x" ? 0 : 1;
        const planeIndex = aligned(wall.coordinateM, step);
        const tangentStartIndex = aligned(wall.startM + opening.offsetM, step);
        const tangentCount = aligned(opening.widthM, step);
        const zStartIndex = aligned(opening.sillM, step);
        const heightCount = aligned(opening.heightM, step);
        const minus = byRoom.get(wall.negativeRoomId)!;
        const plus = byRoom.get(wall.positiveRoomId)!;
        const tangent = which === 0 ? 1 : 0;
        for (const room of [minus, plus]) {
          const first = room.origin[tangent];
          if (
            tangentCount <= 0 ||
            heightCount <= 0 ||
            tangentStartIndex < first ||
            tangentStartIndex + tangentCount > first + room.shape[tangent] ||
            zStartIndex < 0 ||
            zStartIndex + heightCount > room.shape[2]
          ) {
            throw new RangeError("Interior door has no complete common face pairing.");
          }
        }
        if (
          planeIndex !== minus.origin[which] + minus.shape[which] ||
          planeIndex !== plus.origin[which]
        ) {
          throw new RangeError("Door plane must lie on both room boundaries.");
        }
        const result: InteriorDoorRange = {
          openingId: opening.id,
          axis: wall.axis,
          planeIndex,
          tangentStartIndex,
          zStartIndex,
          tangentCount,
          heightCount,
          minusRoomId: minus.id,
          plusRoomId: plus.id,
          areaM2: tangentCount * heightCount * cellSizeM ** 2,
        };
        adjacency.get(minus.id)!.add(plus.id);
        adjacency.get(plus.id)!.add(minus.id);
        return Object.freeze(result);
      })
      .sort((a, b) => compareIds(a.openingId, b.openingId)),
  );
  const byDoor = new Map(doors.map((door) => [door.openingId, door]));
  // Each room is internally connected; only an explicit active door adds
  // a room graph edge. Corner contact never creates an air connection.
  const seen = new Set<string>();
  const components: (readonly string[])[] = [];
  for (const room of rooms) {
    if (seen.has(room.id)) continue;
    const queue = [room.id];
    seen.add(room.id);
    for (let i = 0; i < queue.length; i++) {
      for (const peer of adjacency.get(queue[i]!)!) {
        if (seen.has(peer)) continue;
        seen.add(peer);
        queue.push(peer);
      }
    }
    components.push(Object.freeze(queue.sort(compareIds)));
  }
  return Object.freeze({
    cellSizeM,
    rooms,
    cellCount,
    doors,
    components: Object.freeze(components),
    // One oriented interface, not two velocities. The cell indices are
    // local to their rooms and use the existing x-fastest MAC convention.
    interfaceAt(openingId: string, ordinal: number): InteriorDoorInterface {
      const door = byDoor.get(openingId);
      if (
        !door ||
        !Number.isSafeInteger(ordinal) ||
        ordinal < 0 ||
        ordinal >= door.tangentCount * door.heightCount
      ) {
        throw new RangeError("Interior door face is out of bounds.");
      }
      const t = door.tangentStartIndex + (ordinal % door.tangentCount);
      const z = door.zStartIndex + Math.floor(ordinal / door.tangentCount);
      const ix = door.axis === "x" ? door.planeIndex : t;
      const iy = door.axis === "x" ? t : door.planeIndex;
      function cell(id: string, negative: boolean) {
        const { origin, shape } = byRoom.get(id)!;
        const x = ix - origin[0] - Number(negative && door!.axis === "x");
        const y = iy - origin[1] - Number(negative && door!.axis === "y");
        return x + shape[0] * (y + shape[1] * z);
      }
      return Object.freeze({
        centerM: vector(
          (ix + (door.axis === "y" ? 0.5 : 0)) * cellSizeM,
          (iy + (door.axis === "x" ? 0.5 : 0)) * cellSizeM,
          (z + 0.5) * cellSizeM,
        ),
        areaM2: cellSizeM ** 2,
        minusCellIndex: cell(door.minusRoomId, true),
        plusCellIndex: cell(door.plusRoomId, false),
      });
    },
  });
}
