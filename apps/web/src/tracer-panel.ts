import type { SealedMacGrid, Vector3 } from "../../../packages/mesh/src/index.js";
import type { ConvectionSnapshot } from "../../../packages/simulation/src/index.js";
import { sliceAxes, type SlicePlane } from "./thermal-slice.js";
import { advanceTracers, createTracerVelocityFrame, seedTracers } from "./tracer-advection.js";

const SVG_NS = "http://www.w3.org/2000/svg";

export function bindTracerPanel(
  visibility: HTMLInputElement,
  pause: HTMLButtonElement,
  group: SVGGElement,
  status: HTMLElement,
) {
  let positions: readonly Vector3[] = [];
  let lastTime = 0;
  let paused = false;
  let failure: string | null = null;

  function reset(grid: SealedMacGrid, time: number): void {
    positions = seedTracers(grid);
    lastTime = time;
    paused = false;
    failure = null;
  }

  return {
    reset,
    togglePause(): void {
      if (!failure) paused = !paused;
    },
    advance(grid: SealedMacGrid, previous: ConvectionSnapshot, next: ConvectionSnapshot): void {
      if (paused || failure || previous.elapsedS === next.elapsedS) return;
      try {
        const a = createTracerVelocityFrame(grid, previous.velocity, previous.elapsedS);
        const b = createTracerVelocityFrame(grid, next.velocity, next.elapsedS);
        positions = advanceTracers(a, b, positions);
        lastTime = next.elapsedS;
      } catch (reason) {
        failure = String(reason);
        paused = true;
        positions = [];
      }
    },
    render(grid: SealedMacGrid, plane: SlicePlane, layer: number, thermal: boolean): void {
      visibility.disabled = thermal;
      pause.disabled = failure !== null;
      pause.textContent = paused ? "Reanudar trazadores" : "Pausar trazadores";
      pause.setAttribute("aria-pressed", String(paused));
      group.replaceChildren();
      group.dataset.positions = JSON.stringify(positions);
      group.dataset.sampleTime = String(lastTime);
      group.dataset.paused = String(paused);
      group.dataset.visible = "0";
      if (failure) {
        status.textContent = "Trazadores no disponibles. Reinícialos para recuperar · " + failure;
        return;
      }
      const a = sliceAxes(plane);
      const h = grid.spacingM[a.normal];
      const lower = layer * h;
      const upper = (layer + 1) * h;
      const visible = positions.filter((p) => p[a.normal] >= lower && p[a.normal] < upper);
      const show = visibility.checked && !thermal;
      const radius = 0.045 * Math.min(grid.spacingM[a.horizontal], grid.spacingM[a.vertical]);
      if (show) {
        for (const p of visible) {
          const circle = document.createElementNS(SVG_NS, "circle");
          circle.setAttribute("cx", String(p[a.horizontal]));
          circle.setAttribute("cy", String(grid.lengthsM[a.vertical] - p[a.vertical]));
          circle.setAttribute("r", String(radius));
          circle.setAttribute("vector-effect", "non-scaling-stroke");
          group.append(circle);
        }
        group.dataset.visible = String(visible.length);
      }
      const message = thermal
        ? "Ocultos en capas térmicas."
        : show
          ? visible.length + "/" + positions.length + " en el espesor de este corte."
          : "Ocultos; su avance no depende de la visibilidad.";
      status.textContent =
        message +
        (paused ? " Pausados." : " Activos.") +
        " Última actualización: " +
        new Intl.NumberFormat("es-ES", { maximumFractionDigits: 4 }).format(lastTime) +
        " s físicos. Trayectorias aproximadas entre snapshots 3D.";
    },
  };
}
