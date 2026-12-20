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
  | { readonly type: "remove-room"; readonly roomId: string };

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
        | "NO_UNDO"
        | "NO_REDO"
        | "NO_CHANGE";
    }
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
): Result<OpeningPlan> {
  const start = mm(source.startM) + mm(opening.offsetM);
  const end = start + mm(opening.widthM);
  const fitting = candidates.filter(
    (wall) =>
      wall.axis === source.axis &&
      mm(wall.coordinateM) === mm(source.coordinateM) &&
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
    if (command.type === "remove-room") {
      const remaining = rooms.filter((room) => room.id !== command.roomId);
      if (remaining.length === rooms.length) return fail({ code: "INVALID_COMMAND" });
      if (remaining.length === 0) return fail({ code: "LAST_ROOM" });
      rooms = remaining;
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
        const result = preserveOpening(opening, source, target.walls);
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
