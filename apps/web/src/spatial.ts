import { toCelsius, toKelvin } from "../../../packages/domain/src/index.js";
import {
  createSealedDiffusionCosineCase,
  type DiffusionSnapshot,
  type SealedDiffusionSimulation,
} from "../../../packages/simulation/src/index.js";
import { getTemplate } from "../../../packages/templates/src/index.js";
import {
  extractTemperatureSlice,
  sliceAxes,
  sliceCell,
  temperatureColor,
  type SlicePlane,
} from "./thermal-slice.js";

function element<T extends HTMLElement>(id: string, type: { new (): T }): T {
  const found = document.getElementById(id);
  if (!(found instanceof type)) throw new Error("Missing element: " + id);
  return found;
}

function text(id: string, value: string): void {
  element(id, HTMLElement).textContent = value;
}

const DURATION_S = 300;
const STEP_S = 5;
const template = getTemplate("sealed-room-v1");
const scenario = {
  ...template.scenario,
  time: { durationS: DURATION_S, maxStepS: 1 },
};
const conductivityWmK = 8.616;
const axes = ["X", "Y", "Z"] as const;
const decimal = new Intl.NumberFormat("es-ES", {
  minimumFractionDigits: 2,
  maximumFractionDigits: 2,
});
const initial = element("lab-case", HTMLSelectElement);
const planeInput = element("slice-plane", HTMLSelectElement);
const layerInput = element("slice-layer", HTMLInputElement);
const scale = element("slice-scale", HTMLSelectElement);
const columnInput = element("probe-column", HTMLInputElement);
const rowInput = element("probe-row", HTMLInputElement);
const canvas = element("thermal-canvas", HTMLCanvasElement);
const raster = element("raster-wrap", HTMLElement);
const marker = element("probe-marker", HTMLElement);
const clock = element("lab-clock", HTMLElement);
const run = element("lab-run", HTMLButtonElement);
const step = element("lab-step", HTMLButtonElement);
const error = element("lab-error", HTMLElement);
const probe = element("probe-temperature", HTMLElement);
let simulation: SealedDiffusionSimulation = newCase();
let state: DiffusionSnapshot = simulation.snapshot();
let plane: SlicePlane = "xz";
let probeColumn = 0;
let probeRow = 0;
let running = false;
let history: { timeS: number; temperatureK: number }[] = [];

function newCase(): SealedDiffusionSimulation {
  const value = initial.value;
  if (value !== "x" && value !== "z" && value !== "uniform") {
    throw new RangeError("Caso de difusión no admitido.");
  }
  return createSealedDiffusionCosineCase(
    template.building,
    scenario,
    conductivityWmK,
    value === "z" ? "z" : "x",
    value === "uniform" ? 0 : 10,
  );
}

function celsius(k: number): string {
  return decimal.format(toCelsius(k)) + " °C";
}

function checkedPlane(): SlicePlane {
  const value = planeInput.value;
  if (value !== "xy" && value !== "xz" && value !== "yz") {
    throw new RangeError("Plano no admitido.");
  }
  return value;
}

function selectedCell() {
  return sliceCell(simulation.grid, plane, layerInput.valueAsNumber, probeColumn, probeRow);
}

function selectedTemperature(): number {
  return state.temperatureK[simulation.grid.cellIndex(...selectedCell())]!;
}

function configurePlane(): void {
  plane = checkedPlane();
  const shape = simulation.grid.shape;
  const a = sliceAxes(plane);
  layerInput.max = String(shape[a.normal] - 1);
  layerInput.value = String(Math.floor(shape[a.normal] / 2));
  columnInput.max = String(shape[a.horizontal]);
  rowInput.max = String(shape[a.vertical]);
  probeColumn = Math.floor(shape[a.horizontal] / 2);
  probeRow = Math.floor(shape[a.vertical] / 2);
  syncProbeInputs();
}

function syncProbeInputs(): void {
  columnInput.value = String(probeColumn + 1);
  rowInput.value = String(probeRow + 1);
}

function setProbe(column: number, row: number): void {
  sliceCell(simulation.grid, plane, layerInput.valueAsNumber, column, row);
  if (column === probeColumn && row === probeRow) {
    syncProbeInputs();
    return;
  }
  probeColumn = column;
  probeRow = row;
  syncProbeInputs();
  resetHistory();
}

function resetHistory(): void {
  history = [{ timeS: state.elapsedS, temperatureK: selectedTemperature() }];
}

function addSample(): void {
  history.push({ timeS: state.elapsedS, temperatureK: selectedTemperature() });
}

function updateChart(): void {
  const points = history.map((sample) => [
    37 + (270 * sample.timeS) / DURATION_S,
    108 - (98 * (toCelsius(sample.temperatureK) - 10)) / 20,
  ]);
  const line = document.getElementById("probe-line");
  const point = document.getElementById("probe-point");
  const last = points.at(-1);
  if (!line || !point || !last) throw new Error("Missing probe chart.");
  line.setAttribute("points", points.map((xy) => xy.join(",")).join(" "));
  point.setAttribute("cx", String(last[0]));
  point.setAttribute("cy", String(last[1]));
  text("probe-history", history.length + " muestras · desde " + history[0]!.timeS + " s");
}

function updateRaster(): void {
  const grid = simulation.grid;
  const a = sliceAxes(plane);
  const slice = extractTemperatureSlice(grid, state.temperatureK, plane, layerInput.valueAsNumber);
  let low = scale.value === "auto" ? state.minTemperatureK : toKelvin(10);
  let high = scale.value === "auto" ? state.maxTemperatureK : toKelvin(30);
  if (low === high) {
    low -= 0.5;
    high += 0.5;
  }
  canvas.width = slice.columns;
  canvas.height = slice.rows;
  raster.style.aspectRatio = slice.widthM + " / " + slice.heightM;
  const context = canvas.getContext("2d");
  if (!context) throw new Error("No se puede representar el corte 2D.");
  const image = context.createImageData(slice.columns, slice.rows);
  for (let i = 0; i < slice.temperatureK.length; i++) {
    const [r, g, b] = temperatureColor(slice.temperatureK[i]!, low, high);
    image.data.set([r, g, b, 255], i * 4);
  }
  context.putImageData(image, 0, 0);
  text("scale-low", celsius(low));
  text("scale-high", celsius(high));
  text("slice-position", axes[a.normal] + " = " + decimal.format(slice.positionM) + " m");
  text(
    "slice-orientation",
    axes[a.horizontal] + " → " + axes[a.vertical] + " ↑ · " + slice.columns + " × " + slice.rows,
  );
  marker.style.left = (100 * (probeColumn + 0.5)) / slice.columns + "%";
  marker.style.top = (100 * (probeRow + 0.5)) / slice.rows + "%";
}

function render(): void {
  const complete = state.elapsedS === DURATION_S;
  clock.dataset.seconds = String(state.elapsedS);
  clock.textContent = state.elapsedS + " / " + DURATION_S + " s";
  run.textContent = running ? "Pausar" : "Iniciar";
  run.disabled = complete;
  step.disabled = running || complete;
  text("lab-mean", celsius(state.meanTemperatureK));
  text("lab-substeps", String(state.substeps));
  text("lab-energy", state.energyErrorJ.toExponential(2) + " J");
  text("lab-dt", decimal.format(state.lastStepS) + " s");
  const minimum = element("lab-min", HTMLElement);
  const maximum = element("lab-max", HTMLElement);
  minimum.dataset.temperatureK = String(state.minTemperatureK);
  maximum.dataset.temperatureK = String(state.maxTemperatureK);
  minimum.textContent = celsius(state.minTemperatureK);
  maximum.textContent = celsius(state.maxTemperatureK);
  const location = simulation.grid.cellCenterM(simulation.grid.cellIndex(...selectedCell()));
  text(
    "probe-coordinate",
    location.map((m, i) => axes[i] + " " + decimal.format(m) + " m").join(" · "),
  );
  const temperature = selectedTemperature();
  probe.dataset.temperatureK = String(temperature);
  probe.textContent = celsius(temperature);
  updateRaster();
  updateChart();
}

function handle(operation: () => void): void {
  try {
    operation();
    render();
    error.hidden = true;
  } catch (reason) {
    running = false;
    run.textContent = "Iniciar";
    step.disabled = state.elapsedS === DURATION_S;
    error.hidden = false;
    error.textContent =
      "Último estado válido · " + (reason instanceof Error ? reason.message : String(reason));
  }
}

function advance(): void {
  selectedCell();
  simulation.advanceTo(Math.min(DURATION_S, state.elapsedS + STEP_S));
  state = simulation.snapshot();
  if (state.elapsedS === DURATION_S) running = false;
  addSample();
}

function reset(): void {
  const next = newCase();
  running = false;
  simulation = next;
  state = simulation.snapshot();
  configurePlane();
  resetHistory();
}

initial.addEventListener("change", () => handle(reset));
element("lab-reset", HTMLButtonElement).addEventListener("click", () => handle(reset));
run.addEventListener("click", () =>
  handle(() => {
    running = !running;
  }),
);
step.addEventListener("click", () => handle(advance));
planeInput.addEventListener("change", () =>
  handle(() => {
    configurePlane();
    resetHistory();
  }),
);
layerInput.addEventListener("input", () => handle(resetHistory));
scale.addEventListener("change", () => handle(() => {}));

for (const input of [columnInput, rowInput]) {
  input.addEventListener("change", () =>
    handle(() => {
      try {
        setProbe(columnInput.valueAsNumber - 1, rowInput.valueAsNumber - 1);
      } catch {
        syncProbeInputs();
        throw new RangeError("Introduce un índice de celda válido.");
      }
    }),
  );
}
function pixelIndex(fraction: number, length: number): number {
  return Math.min(length - 1, Math.max(0, Math.floor(fraction * length)));
}
canvas.addEventListener("click", (event) =>
  handle(() => {
    const rect = canvas.getBoundingClientRect();
    const column = pixelIndex((event.clientX - rect.left) / rect.width, canvas.width);
    const row = pixelIndex((event.clientY - rect.top) / rect.height, canvas.height);
    setProbe(column, row);
  }),
);
const timer = window.setInterval(() => {
  if (running) handle(advance);
}, 600);
window.addEventListener("pagehide", (event) => {
  if (!event.persisted) window.clearInterval(timer);
});
configurePlane();
resetHistory();
handle(() => {});
void fetch("./version.json", { cache: "no-store" })
  .then((response) => {
    if (!response.ok) throw new Error("Release marker unavailable.");
    return response.json();
  })
  .then((version: { commit?: unknown }) => {
    if (typeof version.commit === "string" && /^(local|[0-9a-f]{40})$/.test(version.commit)) {
      text("lab-version", version.commit);
    }
  })
  .catch(() => {});
