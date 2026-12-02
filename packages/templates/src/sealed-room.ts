import type { SealedRoom } from "../../domain/src/index.js";

/** Synthetic fixture: all dimensions in metres. Not a real floor plan. */
export const SEALED_ROOM: SealedRoom = Object.freeze({
  schemaVersion: 1,
  id: "sealed-room-v1",
  dimensions: Object.freeze({ widthM: 4, depthM: 3, heightM: 2.6 }),
  envelope: "adiabatic-impermeable",
  openings: Object.freeze([
    Object.freeze({
      id: "window-01",
      kind: "window",
      wall: "north",
      widthM: 1.5,
      heightM: 1.15,
      sillM: 0.9,
      offsetM: 0,
      state: "closed",
    } as const),
    Object.freeze({
      id: "door-01",
      kind: "door",
      wall: "west",
      widthM: 0.86,
      heightM: 2.05,
      sillM: 0,
      offsetM: 0.1,
      state: "closed",
    } as const),
  ]),
});
