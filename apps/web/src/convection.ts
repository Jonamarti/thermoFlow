import { toCelsius } from "../../../packages/domain/src/index.js";
import { createSealedConvectionCosineCase } from "../../../packages/simulation/src/index.js";
import { getTemplate } from "../../../packages/templates/src/index.js";
import { bindBoundaryPanel } from "./boundary-panel.js";
import {
  arrowDelta,
  cellVector,
  maxDisplayMagnitude,
  maxDisplaySpeed,
  vectorSlice,
} from "./flow-slice.js";
import { createSliceVelocitySampler, sliceStreamlines } from "./slice-streamlines.js";
import { isThermalMode, thermalLayer, type ThermalLayer } from "./thermal-display.js";
import { sliceAxes, sliceCell, temperatureColor, type SlicePlane } from "./thermal-slice.js";
import { bindTracerPanel } from "./tracer-panel.js";

function element<T extends HTMLElement>(id: string, type: { new (): T }): T {
  const found = document.getElementById(id);
  if (!(found instanceof type)) throw new Error("Missing element: " + id);
  return found;
}

function text(id: string, value: string): void {
  element(id, HTMLElement).textContent = value;
}

const template = getTemplate("sealed-room-v1");
const durationS = 10;
const stepS = 0.25;
const scenario = {
  ...template.scenario,
  mesh: { cellSizeM: 0.7 },
  time: { durationS, maxStepS: 0.0625 },
};
const initial = element("flow-case", HTMLSelectElement);
const schemeInput = element("flow-scheme", HTMLSelectElement);
const planeInput = element("flow-plane", HTMLSelectElement);
const layerInput = element("flow-layer", HTMLInputElement);
const mode = element("flow-mode", HTMLSelectElement);
const scale = element("flow-scale", HTMLSelectElement);
const arrows = element("flow-overlay", HTMLInputElement);
const streamlines = element("flow-streamlines", HTMLInputElement);
const canvas = element("flow-canvas", HTMLCanvasElement);
const raster = element("flow-raster", HTMLElement);
const marker = element("probe-marker", HTMLElement);
const clock = element("flow-clock", HTMLElement);
const run = element("flow-run", HTMLButtonElement);
const step = element("flow-step", HTMLButtonElement);
const error = element("flow-error", HTMLElement);
const svg = document.getElementById("flow-arrows");
const path = document.getElementById("flow-arrow-path");
const streamlinePath = document.getElementById("flow-streamline-path");
const tracerGroup = document.getElementById("flow-tracer-points");
if (!svg || !path || !streamlinePath || !(tracerGroup instanceof SVGGElement)) {
  throw new Error("Missing vector overlay.");
}
const overlay = svg;
const arrowPath = path;
const linePath = streamlinePath;
const axisLabels = ["X", "Y", "Z"] as const;
const number = new Intl.NumberFormat("es-ES", { maximumFractionDigits: 4 });
let simulation = newCase();
let state = simulation.snapshot();
let plane: SlicePlane = "xz";
let column = 0;
let row = 0;
let running = false;
const tracerVisibility = element("flow-tracers", HTMLInputElement);
const tracerPause = element("flow-tracer-pause", HTMLButtonElement);
const tracerReset = element("flow-tracer-reset", HTMLButtonElement);
const tracerPanel = bindTracerPanel(
  tracerVisibility,
  tracerPause,
  tracerGroup,
  element("flow-tracer-status", HTMLElement),
);
tracerPanel.reset(simulation.grid, state.elapsedS);
const boundaryPanel = bindBoundaryPanel(
  () => state,
  (next) => {
    simulation.setThermalBoundaries(next);
    state = simulation.snapshot();
    draw();
  },
);

function newCase() {
  const value = initial.value;
  if (value !== "lateral" && value !== "stable" && value !== "uniform" && value !== "no-gravity") {
    throw new RangeError("Caso no admitido.");
  }
  const scheme = schemeInput.value;
  if (scheme !== "donor-cell" && scheme !== "fct-ssprk2") {
    throw new RangeError("Método térmico no admitido.");
  }
  return createSealedConvectionCosineCase(
    template.building,
    scenario,
    {
      thermalAdvectionScheme: scheme,
      conductivityWmK: 8.616,
      viscosityM2S: 0.01,
      referenceTemperatureK: 293.15,
      thermalExpansionPerK: 1 / 293.15,
      gravityMps2: value === "no-gravity" ? 0 : 9.81,
    },
    value === "stable" ? "z" : "x",
    value === "uniform" ? 0 : value === "stable" ? -5 : 5,
  );
}

function configurePlane(): void {
  const value = planeInput.value;
  if (value !== "xy" && value !== "xz" && value !== "yz") throw new RangeError("Plano inválido.");
  plane = value;
  const a = sliceAxes(plane);
  const shape = simulation.grid.shape;
  layerInput.max = String(shape[a.normal] - 1);
  layerInput.value = String(Math.floor(shape[a.normal] / 2));
  column = Math.floor(shape[a.horizontal] / 2);
  row = Math.floor(shape[a.vertical] / 2);
}

function speedColor(value: number, high: number): readonly [number, number, number] {
  const f = Math.max(0, Math.min(1, value / high));
  return [Math.round(239 - 216 * f), Math.round(246 - 153 * f), Math.round(246 - 118 * f)];
}

function drawField(maximum: number, thermal: ThermalLayer | null): void {
  const grid = simulation.grid;
  const a = sliceAxes(plane);
  const layer = layerInput.valueAsNumber;
  const columns = grid.shape[a.horizontal];
  const rows = grid.shape[a.vertical];
  const width = grid.lengthsM[a.horizontal];
  const height = grid.lengthsM[a.vertical];
  const samples = vectorSlice(grid, thermal?.field ?? state.velocity, plane, layer);
  const automatic = scale.value === "auto";
  const vectorHigh = automatic
    ? Math.max(thermal ? maxDisplayMagnitude(grid, thermal.field) : maximum, 0.001)
    : (thermal?.fixedHigh ?? 0.5);
  const pressure = state.pressurePa;
  const pressureOption = mode.querySelector<HTMLOptionElement>('option[value="pressure"]');
  if (!pressureOption) throw new Error("Missing pressure mode.");
  pressureOption.disabled = pressure === null;
  if (pressure === null && mode.value === "pressure") mode.value = "temperature";
  let low = automatic ? state.minTemperatureK : 288.15;
  let high = automatic ? state.maxTemperatureK : 298.15;
  let unit = "°C";
  let pressureMax = 0;
  if (pressure) {
    for (const value of pressure) pressureMax = Math.max(pressureMax, Math.abs(value));
  }
  if (thermal || mode.value === "speed") {
    low = 0;
    high = vectorHigh;
    unit = thermal?.unit ?? "m/s";
  } else if (mode.value === "pressure") {
    high = automatic ? Math.max(pressureMax, 0.001) : 0.5;
    low = -high;
    unit = "Pa";
  } else if (low === high) {
    low -= 0.5;
    high += 0.5;
  }
  const context = canvas.getContext("2d");
  if (!context) throw new Error("No hay contexto 2D.");
  canvas.width = columns;
  canvas.height = rows;
  raster.style.aspectRatio = width + " / " + height;
  const image = context.createImageData(columns, rows);
  const segments: string[] = [];
  const maxLength = 0.85 * Math.min(grid.spacingM[a.horizontal], grid.spacingM[a.vertical]);
  for (const [i, sample] of samples.entries()) {
    const value =
      mode.value === "pressure" ? pressure![sample.index]! : state.temperatureK[sample.index]!;
    const color =
      thermal || mode.value === "speed"
        ? speedColor(sample.magnitude, high)
        : temperatureColor(value, low, high);
    image.data.set([...color, 255], i * 4);
    if (!arrows.checked) continue;
    const delta = arrowDelta(sample.vector, plane, vectorHigh, maxLength, thermal ? 0 : undefined);
    if (!delta) continue;
    const [dx, dy] = delta;
    const x = sample.xM - dx / 2;
    const y = sample.yM - dy / 2;
    const ex = x + dx;
    const ey = y + dy;
    const shaft = "M" + x + " " + y + "L" + ex + " " + ey;
    const leftX = ex - dx * 0.3 - dy * 0.2;
    const leftY = ey - dy * 0.3 + dx * 0.2;
    const rightX = ex - dx * 0.3 + dy * 0.2;
    const rightY = ey - dy * 0.3 - dx * 0.2;
    const head = "M" + leftX + " " + leftY + "L" + ex + " " + ey + "L" + rightX + " " + rightY;
    segments.push(shaft + head);
  }
  context.putImageData(image, 0, 0);
  overlay.setAttribute("viewBox", "0 0 " + width + " " + height);
  arrowPath.setAttribute("d", segments.join(" "));
  overlay.setAttribute("data-arrows", String(segments.length));
  const label = (v: number) => number.format(unit === "°C" ? toCelsius(v) : v) + " " + unit;
  text("flow-low", label(low));
  text("flow-high", label(high));
  element("flow-legend", HTMLElement).dataset.mode = mode.value;
  const vectorUnit = thermal?.unit ?? "m/s";
  text("flow-vector-label", thermal?.label ?? "Vectores de velocidad");
  text("flow-vector-scale", "Flechas: escala " + number.format(vectorHigh) + " " + vectorUnit);
  text(
    "flow-vector-note",
    thermal
      ? thermal.explanation +
          " Magnitud 3D y flechas proyectadas; promedio de caras MAC, no trayectorias."
      : "Componentes en el plano, promediadas de caras MAC; no trayectorias. Se omiten residuos ≤ 10⁻¹⁰ m/s.",
  );
  const scalarLabel =
    mode.value === "pressure" ? "presión" : mode.value === "speed" ? "velocidad" : "temperatura";
  canvas.setAttribute("aria-label", "Corte de " + (thermal?.label ?? scalarLabel));
  const position = grid.originM[a.normal] + (layer + 0.5) * grid.spacingM[a.normal];
  text("flow-position", axisLabels[a.normal] + " = " + number.format(position) + " m");
  text("flow-orientation", axisLabels[a.horizontal] + " → " + axisLabels[a.vertical] + " ↑");
  marker.style.left = (100 * (column + 0.5)) / columns + "%";
  marker.style.top = (100 * (row + 0.5)) / rows + "%";
}

function drawProbe(thermal: ThermalLayer | null): void {
  const grid = simulation.grid;
  const cell = sliceCell(grid, plane, layerInput.valueAsNumber, column, row);
  const index = grid.cellIndex(...cell);
  const vector = cellVector(grid, thermal?.field ?? state.velocity, cell);
  const temperature = number.format(toCelsius(state.temperatureK[index]!)) + " °C";
  const unit = thermal?.unit ?? "m/s";
  const magnitude = Math.hypot(...vector);
  if (!Number.isFinite(magnitude)) throw new RangeError("Invalid probe magnitude.");
  const probe = element("flow-probe", HTMLElement);
  probe.dataset.magnitude = String(magnitude);
  probe.dataset.unit = unit;
  probe.dataset.x = String(vector[0]);
  probe.dataset.y = String(vector[1]);
  probe.dataset.z = String(vector[2]);
  probe.textContent = temperature + " · " + number.format(magnitude) + " " + unit;
  const location = grid.cellCenterM(index);
  text(
    "flow-probe-coordinate",
    location.map((m, i) => axisLabels[i] + " " + number.format(m) + " m").join(" · "),
  );
  text(
    "flow-components",
    vector.map((v, i) => axisLabels[i] + " " + number.format(v) + " " + unit).join(" · "),
  );
  const pressure = state.pressurePa;
  text(
    "flow-probe-pressure",
    pressure ? number.format(pressure[index]!) + " Pa" : "Presión no calculada todavía",
  );
}

function drawStreamlines(): void {
  linePath.setAttribute("d", "");
  overlay.setAttribute("data-streamlines", "0");
  overlay.setAttribute("data-streamline-time", String(state.elapsedS));
  streamlines.disabled = isThermalMode(mode.value);
  const note = element("flow-streamline-note", HTMLElement);
  if (streamlines.disabled) {
    note.textContent = "Líneas de aire no disponibles en capas de transporte térmico.";
    return;
  }
  note.textContent =
    "Líneas del campo proyectado instantáneo en el corte, no trayectorias 3D ni tiempo de viaje.";
  if (!streamlines.checked) return;
  try {
    const sampler = createSliceVelocitySampler(
      simulation.grid,
      state.velocity,
      plane,
      layerInput.valueAsNumber,
    );
    const curves = sliceStreamlines(sampler);
    const paths = curves.map((curve) =>
      curve.map(([x, y], i) => (i === 0 ? "M" : "L") + x + " " + (sampler.heightM - y)).join(" "),
    );
    linePath.setAttribute("d", paths.join(" "));
    overlay.setAttribute("data-streamlines", String(curves.length));
  } catch (reason) {
    note.textContent = "Líneas de corriente no disponibles · " + String(reason);
  }
}

function draw(): void {
  const maximum = maxDisplaySpeed(simulation.grid, state.velocity);
  let rendered = false;
  if (isThermalMode(mode.value)) {
    try {
      const diagnostics = simulation.thermalDiagnostics();
      if (diagnostics.elapsedS !== state.elapsedS || diagnostics.boundaries !== state.boundaries) {
        throw new Error("Diagnóstico térmico fuera del estado actual.");
      }
      const thermal = thermalLayer(diagnostics, mode.value);
      if (!thermal) throw new RangeError("Gradiente de pared no disponible para k = 0.");
      drawField(maximum, thermal);
      drawProbe(thermal);
      rendered = true;
    } catch (reason) {
      mode.value = "temperature";
      running = false;
      const warning = element("flow-diagnostic-error", HTMLElement);
      warning.textContent =
        "Diagnóstico térmico no disponible. Simulación pausada · " + String(reason);
      warning.hidden = false;
    }
  }
  if (!rendered) {
    drawField(maximum, null);
    drawProbe(null);
  }
  drawStreamlines();
  tracerPanel.render(simulation.grid, plane, layerInput.valueAsNumber, isThermalMode(mode.value));
  const complete = state.elapsedS === durationS;
  clock.dataset.seconds = String(state.elapsedS);
  clock.textContent = number.format(state.elapsedS) + " / " + durationS + " s";
  run.textContent = running ? "Pausar" : "Iniciar";
  run.disabled = complete;
  step.disabled = running || complete;
  schemeInput.disabled = running;
  const activeScheme = state.configuration.thermalAdvectionScheme;
  if (activeScheme !== "donor-cell" && activeScheme !== "fct-ssprk2") {
    throw new Error("Método térmico activo no identificado.");
  }
  schemeInput.value = activeScheme;
  const active = element("flow-method-active", HTMLElement);
  active.dataset.scheme = activeScheme;
  active.textContent = activeScheme === "fct-ssprk2" ? "FCT-SSPRK2" : "Donor-cell";
  const speed = element("flow-max", HTMLElement);
  speed.dataset.mps = String(maximum);
  speed.textContent = number.format(maximum) + " m/s";
  text("flow-mean", number.format(toCelsius(state.meanTemperatureK)) + " °C");
  text("flow-energy", state.energyErrorJ.toExponential(2) + " J");
  const last = state.lastStep;
  text(
    "flow-divergence",
    last ? last.projection.finalMaxDivergencePerS.toExponential(2) + " s⁻¹" : "—",
  );
  text("flow-dt", last ? number.format(last.dtS) + " s" : "—");
  text("flow-steps", String(state.work.accepted));
  boundaryPanel.render(state);
}

function handle(operation: () => void): void {
  try {
    operation();
    draw();
    error.hidden = true;
  } catch (reason) {
    running = false;
    run.textContent = "Iniciar";
    step.disabled = state.elapsedS === durationS;
    schemeInput.disabled = false;
    schemeInput.value = state.configuration.thermalAdvectionScheme ?? "donor-cell";
    error.hidden = false;
    error.textContent = "Último estado válido · " + String(reason);
  }
}

function advance(): void {
  const previous = state;
  simulation.advanceTo(Math.min(durationS, state.elapsedS + stepS));
  state = simulation.snapshot();
  tracerPanel.advance(simulation.grid, previous, state);
  if (state.elapsedS === durationS) running = false;
}

function reset(): void {
  simulation.reset();
  state = simulation.snapshot();
  tracerPanel.reset(simulation.grid, state.elapsedS);
  running = false;
  configurePlane();
  boundaryPanel.syncEditor();
}

function changeCase(): void {
  simulation = newCase();
  state = simulation.snapshot();
  tracerPanel.reset(simulation.grid, state.elapsedS);
  running = false;
  configurePlane();
  boundaryPanel.syncEditor();
}

function changeScheme(): void {
  if (running) throw new Error("Pausa el ensayo antes de cambiar el método.");
  if (schemeInput.value === state.configuration.thermalAdvectionScheme) return;
  const candidate = newCase();
  candidate.setThermalBoundaries(state.boundaries);
  const next = candidate.snapshot();
  simulation = candidate;
  state = next;
  tracerPanel.reset(simulation.grid, state.elapsedS);
  configurePlane();
  boundaryPanel.syncEditor();
}

initial.addEventListener("change", () => handle(changeCase));
schemeInput.addEventListener("change", () => handle(changeScheme));
element("flow-reset", HTMLButtonElement).addEventListener("click", () => handle(reset));
step.addEventListener("click", () => handle(advance));
run.addEventListener("click", () =>
  handle(() => {
    running = !running;
  }),
);
planeInput.addEventListener("change", () => handle(configurePlane));
tracerPause.addEventListener("click", () => handle(() => tracerPanel.togglePause()));
tracerReset.addEventListener("click", () =>
  handle(() => tracerPanel.reset(simulation.grid, state.elapsedS)),
);
for (const input of [layerInput, scale, arrows, streamlines, tracerVisibility]) {
  input.addEventListener("input", () => handle(() => {}));
}
mode.addEventListener("input", () =>
  handle(() => {
    element("flow-diagnostic-error", HTMLElement).hidden = true;
  }),
);
function pixelIndex(fraction: number, length: number): number {
  return Math.min(length - 1, Math.max(0, Math.floor(fraction * length)));
}
canvas.addEventListener("click", (event) =>
  handle(() => {
    const rect = canvas.getBoundingClientRect();
    column = pixelIndex((event.clientX - rect.left) / rect.width, canvas.width);
    row = pixelIndex((event.clientY - rect.top) / rect.height, canvas.height);
  }),
);
const timer = window.setInterval(() => {
  if (running) handle(advance);
}, 300);
window.addEventListener("pagehide", (event) => {
  if (!event.persisted) window.clearInterval(timer);
});
configurePlane();
handle(() => {});
void fetch("./version.json", { cache: "no-store" })
  .then((response) => {
    if (!response.ok) throw new Error("Release marker unavailable.");
    return response.json();
  })
  .then((version: { commit?: unknown }) => {
    if (typeof version.commit === "string" && /^(local|[0-9a-f]{40})$/.test(version.commit)) {
      text("flow-version", version.commit);
    }
  })
  .catch(() => {});
