/** Public domain quantities: SI internally. */
export const KELVIN_OFFSET = 273.15;

export function kelvin(value: number): number {
  if (!Number.isFinite(value) || value <= 0) {
    throw new RangeError("Temperature must be finite and above absolute zero.");
  }
  return value;
}

export function toKelvin(celsius: number): number {
  return kelvin(celsius + KELVIN_OFFSET);
}

export function toCelsius(temperatureK: number): number {
  return kelvin(temperatureK) - KELVIN_OFFSET;
}

export interface RoomDimensions {
  readonly widthM: number;
  readonly depthM: number;
  readonly heightM: number;
}

export interface ClosedOpening {
  readonly id: string;
  readonly kind: "window" | "door";
  readonly wall: "north" | "west";
  readonly widthM: number;
  readonly heightM: number;
  readonly sillM: number;
  readonly offsetM: number;
  readonly state: "closed";
}

export interface SealedRoom {
  readonly schemaVersion: 1;
  readonly id: string;
  readonly dimensions: RoomDimensions;
  readonly envelope: "adiabatic-impermeable";
  readonly openings: readonly ClosedOpening[];
}

export function roomVolumeM3(room: RoomDimensions): number {
  const values = [room.widthM, room.depthM, room.heightM];
  if (values.some((value) => !Number.isFinite(value) || value <= 0)) {
    throw new RangeError("Room dimensions must be finite and positive.");
  }
  const volume = room.widthM * room.depthM * room.heightM;
  if (!Number.isFinite(volume) || volume <= 0) throw new RangeError("Invalid room volume.");
  return volume;
}

export * from "./building.js";
export * from "./scenario.js";

export * from "./thermal-boundaries.js";
