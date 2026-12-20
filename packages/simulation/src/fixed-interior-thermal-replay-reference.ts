import {
  createFixedInteriorCellGraph,
  type createFixedInteriorDoorTopology,
} from "../../mesh/src/index.js";
import {
  advectClosedInteriorTemperatureReference,
  DRY_AIR_CV_J_KG_K,
  DRY_AIR_DENSITY_KG_M3,
} from "../../physics/src/index.js";

type Topology = ReturnType<typeof createFixedInteriorDoorTopology>;
interface Snapshot {
  readonly schema: 1;
  readonly replayKey: string;
  readonly step: number;
  readonly temperatureK: readonly number[];
}

/** Detached replay of prescribed steady carrier rates (not a buoyancy solver). */
export function createFixedInteriorThermalReplayReference(
  topology: Topology,
  fixedDtS: number,
  prescribedM3PerS: Float64Array,
) {
  const mesh = createFixedInteriorCellGraph(topology);
  if (!Number.isFinite(fixedDtS) || fixedDtS <= 0 || mesh.cellCount < 1 || mesh.cellCount > 32)
    throw new RangeError("Invalid fixed interior reference time or mesh.");
  const rates = prescribedM3PerS.slice();
  const edges = Array.from(mesh.edges());
  // Run the existing full validation once before accepting any snapshot.
  const rest = new Float64Array(mesh.cellCount).fill(300);
  advectClosedInteriorTemperatureReference(mesh, rates, rest, fixedDtS);
  // Canonical identity for validation, not a checksum or trust boundary.
  const replayKey = JSON.stringify([
    1,
    topology.cellSizeM,
    topology.rooms,
    topology.doors,
    fixedDtS,
    Array.from(rates),
  ]);
  const heatJPerM3K = DRY_AIR_DENSITY_KG_M3 * DRY_AIR_CV_J_KG_K;
  const roomByCell = new Int32Array(mesh.cellCount);
  for (const [i, room] of mesh.rooms.entries())
    roomByCell.fill(i, room.offset, room.offset + room.cellCount);
  const energyByRoom = (values: ArrayLike<number>) =>
    mesh.rooms.map(({ offset, cellCount }) => {
      let energy = 0;
      for (let i = offset; i < offset + cellCount; i++)
        energy += values[i]! * mesh.cellVolumeM3 * heatJPerM3K;
      return energy;
    });

  function snapshot(step: number, values: ArrayLike<number>): Snapshot {
    if (!Number.isSafeInteger(step) || step < 0 || !Number.isFinite(step * fixedDtS))
      throw new RangeError("Invalid replay step or clock.");
    const temperatureK = Array.from(values);
    if (
      temperatureK.length !== mesh.cellCount ||
      !temperatureK.every((t) => Number.isFinite(t) && t > 0)
    )
      throw new RangeError("Invalid replay temperature field.");
    if (!Number.isFinite(energyByRoom(temperatureK).reduce((a, b) => a + b, 0)))
      throw new RangeError("Nonfinite replay thermal energy.");
    return Object.freeze({ schema: 1, replayKey, step, temperatureK: Object.freeze(temperatureK) });
  }

  function restore(value: Snapshot): Snapshot {
    if (value?.schema !== 1 || value.replayKey !== replayKey || !Array.isArray(value.temperatureK))
      throw new RangeError("Replay snapshot does not match the fixed reference configuration.");
    return snapshot(value.step, value.temperatureK);
  }

  return {
    start(values: Float64Array): Snapshot {
      return snapshot(0, values);
    },
    restore,
    advance(value: Snapshot) {
      const current = restore(value);
      const old = Float64Array.from(current.temperatureK);
      const updated = advectClosedInteriorTemperatureReference(mesh, rates, old, fixedDtS);
      const next = snapshot(current.step + 1, updated.temperatureK);
      const elapsedS = next.step * fixedDtS;
      if (!(elapsedS > current.step * fixedDtS))
        throw new RangeError("Replay clock cannot advance.");
      const initialJ = energyByRoom(old),
        finalJ = energyByRoom(updated.temperatureK);
      const netIntoJ = mesh.rooms.map(() => 0);
      for (const [i, e] of edges.entries()) {
        if (e.openingId === null) continue;
        const q = rates[i]!;
        const heatJ = q * fixedDtS * old[q >= 0 ? e.minusCell : e.plusCell]! * heatJPerM3K;
        netIntoJ[roomByCell[e.minusCell]!]! -= heatJ;
        netIntoJ[roomByCell[e.plusCell]!]! += heatJ;
      }
      const rooms = mesh.rooms.map(({ roomId }, i) => {
        const beforeJ = initialJ[i]!,
          afterJ = finalJ[i]!,
          advectedIntoJ = netIntoJ[i]!;
        const defectJ = afterJ - beforeJ - advectedIntoJ;
        if (
          !Number.isFinite(defectJ) ||
          Math.abs(defectJ) > 1e-10 * Math.max(beforeJ, afterJ, Math.abs(advectedIntoJ))
        )
          throw new RangeError("Thermal replay failed its room energy ledger.");
        return { roomId, beforeJ, afterJ, advectedIntoJ, defectJ };
      });
      return { snapshot: next, elapsedS, maxCourant: updated.maxCourant, rooms };
    },
  };
}
