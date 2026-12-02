import type { RectMm, WallAxis, WallSegment } from "./building-types.js";

interface Edge {
  readonly start: number;
  readonly end: number;
  readonly roomId: string;
  readonly side: "negative" | "positive";
}

/** Split collinear edges at every endpoint; adjacent rooms share exactly one wall. */
export function deriveWallSegments(rectangles: readonly RectMm[]): readonly WallSegment[] {
  const result: WallSegment[] = [];
  for (const axis of ["x", "y"] as const) {
    const groups = new Map<number, Edge[]>();
    const add = (coordinate: number, edge: Edge) => {
      const group = groups.get(coordinate);
      if (group) group.push(edge);
      else groups.set(coordinate, [edge]);
    };
    for (const r of rectangles) {
      const [min, max, start, end] =
        axis === "x" ? [r.x0, r.x1, r.y0, r.y1] : [r.y0, r.y1, r.x0, r.x1];
      add(min, { start, end, roomId: r.id, side: "positive" });
      add(max, { start, end, roomId: r.id, side: "negative" });
    }
    const coordinates = [...groups.keys()].sort((a, b) => a - b);
    for (const coordinate of coordinates) {
      const edges = groups.get(coordinate);
      if (!edges) throw new Error("Missing edge group.");
      const endpoints = [...new Set(edges.flatMap((e) => [e.start, e.end]))].sort(
        (a, b) => a - b,
      );
      for (let i = 0; i + 1 < endpoints.length; i++) {
        const start = endpoints[i]!;
        const end = endpoints[i + 1]!;
        const covering = edges.filter((e) => e.start <= start && end <= e.end);
        if (covering.length === 0) continue;
        const negative = covering.filter((e) => e.side === "negative");
        const positive = covering.filter((e) => e.side === "positive");
        if (negative.length > 1 || positive.length > 1) {
          throw new Error("Overlapping room edges.");
        }
        result.push(
          Object.freeze({
            id: wallId(axis, coordinate, start, end),
            axis,
            coordinateM: coordinate / 1000,
            startM: start / 1000,
            endM: end / 1000,
            negativeRoomId: negative[0]?.roomId ?? null,
            positiveRoomId: positive[0]?.roomId ?? null,
          }),
        );
      }
    }
  }
  return Object.freeze(result);
}

function wallId(axis: WallAxis, coordinate: number, start: number, end: number): string {
  return `${axis}:${coordinate}:${start}:${end}`;
}
