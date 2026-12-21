import {
  type BuildingDocument,
  inspectBuilding,
  type OpeningPlan,
  type WallSegment,
} from "../../../../packages/domain/src/index.js";

/** Initial supported v1 commands. No DOM, I/O, Scenario, or solver state. */
type InMillimetres = {
  readonly roomId: string;
  readonly widthMm: number;
  readonly depthMm: number;
};
export type EditorCommand =
  | (InMillimetres & { readonly type: "resize-room" })
  | (InMillimetres & { readonly type: "add-room"; readonly xMm: number; readonly yMm: number })
  | { readonly type: "remove-room"; readonly roomId: string }
  | { readonly type: "move-shared-wall"; readonly wallId: string; readonly coordinateMm: number }
  | {
      readonly type: "move-room";
      readonly roomId: string;
      readonly xMm: number;
      readonly yMm: number;
      readonly carryOpeningIds?: readonly string[];
    };

export interface EditorSnapshot {
  readonly revision: number;
  readonly document: BuildingDocument;
  readonly canUndo: boolean;
  readonly canRedo: boolean;
}

export type EditorError =
  | {
      readonly code:
        | "STALE_PREVIEW"
        | "UNKNOWN_PREVIEW"
        | "INVALID_COMMAND"
        | "LAST_ROOM"
        | "SHARED_WALL_UNSUPPORTED"
        | "NO_UNDO"
        | "NO_REDO"
        | "NO_CHANGE";
    }
  | { readonly code: "OPENING_NOT_MOVABLE"; readonly openingId: string }
  | { readonly code: "INVALID_GEOMETRY"; readonly message: string }
  | {
      readonly code: "HOST_UNRESOLVED";
      readonly openingId: string;
      readonly previousWallId: string;
    }
  | {
      readonly code: "HOST_AMBIGUOUS";
      readonly openingId: string;
      readonly candidateWallIds: readonly string[];
    };

type Result<T> =
  | { readonly ok: true; readonly value: T }
  | { readonly ok: false; readonly error: EditorError };
const proposalBrand: unique symbol = Symbol("editor proposal");
export interface EditorProposal {
  readonly [proposalBrand]: true;
  readonly sourceRevision: number;
  readonly document: BuildingDocument;
}

function fail(error: EditorError): { readonly ok: false; readonly error: EditorError } {
  return { ok: false, error };
}

function success<T>(value: T): { readonly ok: true; readonly value: T } {
  return { ok: true, value };
}

const integerMm = (value: number) => Number.isSafeInteger(value) && value > 0;
const mm = (value: number) => Math.round(value * 1000);

function preserveOpening(
  opening: OpeningPlan,
  source: WallSegment,
  candidates: readonly WallSegment[],
  delta?: { readonly xMm: number; readonly yMm: number },
): Result<OpeningPlan> {
  const parallel = delta ? (source.axis === "x" ? delta.yMm : delta.xMm) : 0;
  const normal = delta ? (source.axis === "x" ? delta.xMm : delta.yMm) : 0;
  const start = mm(source.startM) + mm(opening.offsetM) + parallel;
  const end = start + mm(opening.widthM);
  const fitting = candidates.filter(
    (wall) =>
      wall.axis === source.axis &&
      mm(wall.coordinateM) === mm(source.coordinateM) + normal &&
      wall.negativeRoomId === source.negativeRoomId &&
      wall.positiveRoomId === source.positiveRoomId &&
      mm(wall.startM) <= start &&
      end <= mm(wall.endM),
  );
  const first = fitting[0];
  if (!first)
    return fail({ code: "HOST_UNRESOLVED", openingId: opening.id, previousWallId: source.id });
  if (fitting.length > 1) {
    return fail({
      code: "HOST_AMBIGUOUS",
      openingId: opening.id,
      candidateWallIds: fitting.map((wall) => wall.id).sort(),
    });
  }
  return success({ ...opening, wallId: first.id, offsetM: (start - mm(first.startM)) / 1000 });
}

type WallMove = {
  readonly rooms: BuildingDocument["rooms"];
  readonly delta: { readonly xMm: number; readonly yMm: number };
};

function moveSharedWall(
  rooms: BuildingDocument["rooms"],
  wall: WallSegment | undefined,
  coordinateMm: number,
): Result<WallMove> {
  if (!Number.isSafeInteger(coordinateMm)) return fail({ code: "INVALID_COMMAND" });
  if (!wall || !wall.negativeRoomId || !wall.positiveRoomId)
    return fail({ code: "SHARED_WALL_UNSUPPORTED" });
  const negative = rooms.find((room) => room.id === wall.negativeRoomId);
  const positive = rooms.find((room) => room.id === wall.positiveRoomId);
  if (!negative || !positive) return fail({ code: "SHARED_WALL_UNSUPPORTED" });

  const vertical = wall.axis === "x";
  const bounds = (room: BuildingDocument["rooms"][number]) => {
    const normalStart = mm(vertical ? room.xM : room.yM);
    const tangentStart = mm(vertical ? room.yM : room.xM);
    return {
      normalStart,
      normalEnd: normalStart + mm(vertical ? room.widthM : room.depthM),
      tangentStart,
      tangentEnd: tangentStart + mm(vertical ? room.depthM : room.widthM),
    };
  };
  const n = bounds(negative);
  const p = bounds(positive);
  const old = mm(wall.coordinateM);
  const start = mm(wall.startM);
  const end = mm(wall.endM);
  if (
    n.normalEnd !== old ||
    p.normalStart !== old ||
    n.tangentStart !== start ||
    n.tangentEnd !== end ||
    p.tangentStart !== start ||
    p.tangentEnd !== end
  )
    return fail({ code: "SHARED_WALL_UNSUPPORTED" });
  if (coordinateMm === old) return fail({ code: "NO_CHANGE" });
  if (coordinateMm <= n.normalStart || coordinateMm >= p.normalEnd)
    return fail({ code: "INVALID_GEOMETRY", message: "The partition would collapse a room." });

  const from = Math.min(old, coordinateMm);
  const to = Math.max(old, coordinateMm);
  // A third room touching the swept closure could change a T junction.
  // Leave these moves unsupported until a multi-wall contract exists.
  for (const room of rooms) {
    if (room === negative || room === positive) continue;
    const r = bounds(room);
    if (
      r.normalStart <= to &&
      r.normalEnd >= from &&
      r.tangentStart <= end &&
      r.tangentEnd >= start
    )
      return fail({ code: "SHARED_WALL_UNSUPPORTED" });
  }
  const negativeSize = (coordinateMm - n.normalStart) / 1000;
  const positiveSize = (p.normalEnd - coordinateMm) / 1000;
  const position = coordinateMm / 1000;
  const moved = rooms.map((room) => {
    if (room === negative)
      return vertical ? { ...room, widthM: negativeSize } : { ...room, depthM: negativeSize };
    if (room === positive)
      return vertical
        ? { ...room, xM: position, widthM: positiveSize }
        : { ...room, yM: position, depthM: positiveSize };
    return room;
  });
  const travel = coordinateMm - old;
  return success({
    rooms: moved,
    delta: { xMm: vertical ? travel : 0, yMm: vertical ? 0 : travel },
  });
}

export function createGeometryEditor(initial: BuildingDocument) {
  let accepted = inspectBuilding(initial);
  let revision = 0;
  const undo: (typeof accepted)[] = [];
  const redo: (typeof accepted)[] = [];
  const pending = new WeakMap<EditorProposal, typeof accepted>();
  const snapshot = (): EditorSnapshot =>
    Object.freeze({
      revision,
      document: accepted.document,
      canUndo: undo.length > 0,
      canRedo: redo.length > 0,
    });

  function preview(sourceRevision: number, command: EditorCommand): Result<EditorProposal> {
    if (sourceRevision !== revision) return fail({ code: "STALE_PREVIEW" });
    let rooms = accepted.document.rooms;
    let wallMove: { readonly wallId: string; readonly delta: WallMove["delta"] } | undefined;
    let transport:
      | {
          ids: ReadonlySet<string>;
          xMm: number;
          yMm: number;
          roomId: string;
        }
      | undefined;
    if (command.type === "move-shared-wall") {
      const wall = accepted.walls.find(({ id }) => id === command.wallId);
      const moved = moveSharedWall(rooms, wall, command.coordinateMm);
      if (!moved.ok) return moved;
      rooms = moved.value.rooms;
      wallMove = { wallId: command.wallId, delta: moved.value.delta };
    } else if (command.type === "remove-room") {
      const remaining = rooms.filter((room) => room.id !== command.roomId);
      if (remaining.length === rooms.length) return fail({ code: "INVALID_COMMAND" });
      if (remaining.length === 0) return fail({ code: "LAST_ROOM" });
      rooms = remaining;
    } else if (command.type === "move-room") {
      const room = rooms.find((item) => item.id === command.roomId);
      if (!room || !Number.isSafeInteger(command.xMm) || !Number.isSafeInteger(command.yMm))
        return fail({ code: "INVALID_COMMAND" });
      if (mm(room.xM) === command.xMm && mm(room.yM) === command.yMm)
        return fail({ code: "NO_CHANGE" });
      if (command.carryOpeningIds !== undefined) {
        const ids = command.carryOpeningIds;
        const known = new Set(accepted.document.openings.map((item) => item.id));
        if (
          !Array.isArray(ids) ||
          Array.from(ids).some((id) => !known.has(id)) ||
          new Set(ids).size !== ids.length
        )
          return fail({ code: "INVALID_COMMAND" });
        transport = {
          ids: new Set(ids),
          xMm: command.xMm - mm(room.xM),
          yMm: command.yMm - mm(room.yM),
          roomId: room.id,
        };
      }
      rooms = rooms.map((item) =>
        item === room ? { ...room, xM: command.xMm / 1000, yM: command.yMm / 1000 } : item,
      );
    } else if (command.type === "resize-room" || command.type === "add-room") {
      if (!integerMm(command.widthMm) || !integerMm(command.depthMm))
        return fail({ code: "INVALID_COMMAND" });
      const dimensions = { widthM: command.widthMm / 1000, depthM: command.depthMm / 1000 };
      if (command.type === "resize-room") {
        const selected = rooms.find((room) => room.id === command.roomId);
        if (!selected) return fail({ code: "INVALID_COMMAND" });
        if (mm(selected.widthM) === command.widthMm && mm(selected.depthM) === command.depthMm)
          return fail({ code: "NO_CHANGE" });
        rooms = rooms.map((room) => (room === selected ? { ...room, ...dimensions } : room));
      } else {
        if (!Number.isSafeInteger(command.xMm) || !Number.isSafeInteger(command.yMm))
          return fail({ code: "INVALID_COMMAND" });
        rooms = [
          ...rooms,
          { id: command.roomId, xM: command.xMm / 1000, yM: command.yMm / 1000, ...dimensions },
        ];
      }
    } else {
      return fail({ code: "INVALID_COMMAND" });
    }
    try {
      const roomCandidate = { ...accepted.document, rooms };
      const target = inspectBuilding({ ...roomCandidate, openings: [] });
      const oldById = new Map(accepted.walls.map((wall) => [wall.id, wall]));
      const openings: OpeningPlan[] = [];
      for (const opening of accepted.document.openings) {
        const source = oldById.get(opening.wallId);
        if (!source)
          return fail({
            code: "HOST_UNRESOLVED",
            openingId: opening.id,
            previousWallId: opening.wallId,
          });
        const delta = transport?.ids.has(opening.id) ? transport : undefined;
        if (delta) {
          const exclusiveOwner =
            source.negativeRoomId && source.positiveRoomId
              ? undefined
              : (source.negativeRoomId ?? source.positiveRoomId);
          if (exclusiveOwner !== delta.roomId)
            return fail({ code: "OPENING_NOT_MOVABLE", openingId: opening.id });
        }
        const carried = wallMove?.wallId === source.id ? wallMove.delta : delta;
        const result = preserveOpening(opening, source, target.walls, carried);
        if (!result.ok) return result;
        openings.push(result.value);
      }
      const checked = inspectBuilding({ ...roomCandidate, openings });
      const proposal: EditorProposal = Object.freeze({
        [proposalBrand]: true as const,
        sourceRevision,
        document: checked.document,
      });
      pending.set(proposal, checked);
      return success(proposal);
    } catch (error) {
      if (!(error instanceof RangeError || error instanceof TypeError)) throw error;
      return fail({ code: "INVALID_GEOMETRY", message: error.message });
    }
  }

  function cancel(proposal: EditorProposal): Result<EditorSnapshot> {
    if (!pending.delete(proposal)) return fail({ code: "UNKNOWN_PREVIEW" });
    return success(snapshot());
  }

  function commit(proposal: EditorProposal): Result<EditorSnapshot> {
    const checked = pending.get(proposal);
    if (!checked) return fail({ code: "UNKNOWN_PREVIEW" });
    pending.delete(proposal);
    if (proposal.sourceRevision !== revision) return fail({ code: "STALE_PREVIEW" });
    undo.push(accepted);
    redo.length = 0;
    accepted = checked;
    revision++;
    return success(snapshot());
  }

  function restore(
    source: (typeof accepted)[],
    opposite: (typeof accepted)[],
    code: "NO_UNDO" | "NO_REDO",
  ): Result<EditorSnapshot> {
    const previous = source.pop();
    if (!previous) return fail({ code });
    opposite.push(accepted);
    accepted = previous;
    revision++;
    return success(snapshot());
  }

  return {
    snapshot,
    preview,
    cancel,
    commit,
    undo: () => restore(undo, redo, "NO_UNDO"),
    redo: () => restore(redo, undo, "NO_REDO"),
  };
}
