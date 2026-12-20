import { scenarioBuildingKey, toKelvin } from "../../../packages/domain/src/index.js";
import {
  diagnoseFixedApertureHeightProfile,
  FixedApertureConvectionSimulation,
  type FixedApertureConvectionSnapshot,
} from "../../../packages/simulation/src/index.js";
import { arrowDelta, cellVector, maxDisplaySpeed, vectorSlice } from "./flow-slice.js";
import { sliceAxes, sliceCell, temperatureColor, type SlicePlane } from "./thermal-slice.js";

const DURATION_S = 10;
const STEP_S = 0.125;
const OPTIONS = Object.freeze({
  conductivityWmK: 8.616,
  viscosityM2S: 0.05,
  thermalExpansionPerK: 0.01,
  gravityMps2: 10,
});
const axes = ["X", "Y", "Z"] as const;
const format = new Intl.NumberFormat("es", { maximumFractionDigits: 3 });

function element<T extends HTMLElement>(id: string, type: { new (): T }): T {
  const value = document.getElementById(id);
  if (!(value instanceof type)) throw new Error("Missing element: " + id);
  return value;
}

function text(id: string, value: string): void {
  element(id, HTMLElement).textContent = value;
}

function metric(id: string, value: number, unit: string): void {
  const output = element(id, HTMLElement);
  output.dataset.value = String(value);
  output.textContent = format.format(value) + " " + unit;
}

const inside = element("open-inside", HTMLInputElement);
const outside = element("open-outside", HTMLInputElement);
const mesh = element("open-mesh", HTMLSelectElement);
const mode = element("open-mode", HTMLSelectElement);
const planeInput = element("open-plane", HTMLSelectElement);
const layer = element("open-layer", HTMLInputElement);
const scale = element("open-scale", HTMLSelectElement);
const pace = element("open-pace", HTMLSelectElement);
const arrows = element("open-vectors", HTMLInputElement);
const apply = element("open-apply", HTMLButtonElement);
const run = element("open-run", HTMLButtonElement);
const step = element("open-step", HTMLButtonElement);
const reset = element("open-reset", HTMLButtonElement);
const error = element("open-error", HTMLElement);
const canvas = element("open-canvas", HTMLCanvasElement);
const ctx = canvas.getContext("2d");
if (!ctx) throw new Error("Canvas unavailable.");
const context = ctx;
const svg = document.getElementById("open-arrows");
const path = document.getElementById("open-arrow-path");
const windowPath = document.getElementById("open-window-path");
if (!svg || !path || !windowPath) throw new Error("Missing flow overlay.");
const overlay = svg;
const arrowPath = path;
const aperturePath = windowPath;

function newExperiment() {
  const initialC = inside.valueAsNumber;
  const exteriorC = outside.valueAsNumber;
  const h = Number(mesh.value);
  if (
    !Number.isFinite(initialC) ||
    !Number.isFinite(exteriorC) ||
    initialC < 5 ||
    initialC > 45 ||
    exteriorC < 5 ||
    exteriorC > 45 ||
    Math.abs(initialC - exteriorC) > 5 + 64 * Number.EPSILON * 45 ||
    (h !== 0.5 && h !== 0.25)
  ) {
    throw new RangeError("Temperaturas entre 5 y 45 °C, diferencia máxima de 5 K.");
  }
  const building = {
    schemaVersion: 1,
    id: "open-diagnostic-room",
    heightM: 2,
    rooms: [{ id: "room", xM: 0, yM: 0, widthM: 2, depthM: 1 }],
    openings: [
      {
        id: "window",
        wallId: "x:2000:0:1000",
        kind: "window",
        offsetM: 0,
        widthM: 0.5,
        sillM: 0.5,
        heightM: 1,
        operation: "casement",
        hinge: "start",
        swing: "positive",
        shutter: false,
      },
    ],
  };
  const scenario = {
    schemaVersion: 1,
    buildingId: building.id,
    buildingKey: scenarioBuildingKey(building),
    roomTemperatures: [{ roomId: "room", temperatureK: toKelvin(initialC) }],
    exteriorTemperatureK: toKelvin(exteriorC),
    openingStates: [
      { openingId: "window", mode: "casement", angleRad: Math.PI / 2, shutter: null },
    ],
    mesh: { cellSizeM: h },
    time: { durationS: DURATION_S, maxStepS: 1 / 64 },
  };
  return new FixedApertureConvectionSimulation(building, scenario, OPTIONS);
}

let simulation = newExperiment();
let state: FixedApertureConvectionSnapshot = simulation.snapshot();
let running = false;
let timer: number | undefined;
let plane: SlicePlane = "xz";
let column = 0;
let row = 0;
let initialK = state.meanTemperatureK;
let history = [{ time: 0, temperatureK: initialK }];

function configurePlane(): void {
  const candidate = planeInput.value;
  if (candidate !== "xy" && candidate !== "xz" && candidate !== "yz") {
    throw new RangeError("Unknown slice plane.");
  }
  plane = candidate;
  const a = sliceAxes(plane);
  const grid = simulation.grid;
  layer.max = String(grid.shape[a.normal] - 1);
  // Start on a cut that intersects the fixed aperture for XZ/XY.
  layer.value = String(plane === "xz" ? 0 : Math.floor(grid.shape[a.normal] / 2));
  column = Math.floor(grid.shape[a.horizontal] / 2);
  row = Math.floor(grid.shape[a.vertical] / 2);
}

function drawField(): void {
  const g = simulation.grid;
  const a = sliceAxes(plane);
  const columns = g.shape[a.horizontal];
  const rows = g.shape[a.vertical];
  const width = g.lengthsM[a.horizontal];
  const height = g.lengthsM[a.vertical];
  const position = (layer.valueAsNumber + 0.5) * g.spacingM[a.normal];
  const samples = vectorSlice(g, state.velocity, plane, layer.valueAsNumber);
  const maximum = maxDisplaySpeed(g, state.velocity);
  const pressure = state.pressurePa;
  const pressureOption = mode.querySelector<HTMLOptionElement>('option[value="pressure"]');
  if (!pressureOption) throw new Error("Missing pressure option.");
  pressureOption.disabled = pressure === null;
  if (pressure === null && mode.value === "pressure") mode.value = "temperature";
  const automatic = scale.value === "auto";
  let low = automatic
    ? Math.min(state.minTemperatureK, state.configuration.exteriorTemperatureK)
    : Math.min(initialK, state.configuration.exteriorTemperatureK);
  let high = automatic
    ? Math.max(state.maxTemperatureK, state.configuration.exteriorTemperatureK)
    : Math.max(initialK, state.configuration.exteriorTemperatureK);
  let unit = "°C";
  if (mode.value === "speed") {
    low = 0;
    high = automatic ? Math.max(maximum, 0.001) : 0.25;
    unit = "m/s";
  } else if (mode.value === "pressure") {
    let peak = 0;
    for (const p of pressure!) peak = Math.max(peak, Math.abs(p));
    high = automatic ? Math.max(peak, 0.001) : 1;
    low = -high;
    unit = "Pa";
  }
  if (high === low) {
    low -= 0.5;
    high += 0.5;
  }
  canvas.width = columns;
  canvas.height = rows;
  element("open-raster", HTMLElement).style.aspectRatio = width + " / " + height;
  const image = context.createImageData(columns, rows);
  const segments: string[] = [];
  const arrowScale = automatic ? Math.max(maximum, 0.001) : 0.25;
  const length = 0.8 * Math.min(g.spacingM[a.horizontal], g.spacingM[a.vertical]);
  for (const [i, sample] of samples.entries()) {
    const value =
      mode.value === "speed"
        ? sample.magnitude
        : mode.value === "pressure"
          ? pressure![sample.index]!
          : state.temperatureK[sample.index]!;
    const rgb = temperatureColor(value, low, high);
    image.data.set([...rgb, 255], i * 4);
    if (!arrows.checked) continue;
    const delta = arrowDelta(sample.vector, plane, arrowScale, length);
    if (!delta) continue;
    const [dx, dy] = delta;
    const x = sample.xM - dx / 2;
    const y = sample.yM - dy / 2;
    const ex = x + dx;
    const ey = y + dy;
    segments.push(
      "M" +
        x +
        " " +
        y +
        "L" +
        ex +
        " " +
        ey +
        "M" +
        (ex - dx * 0.3 - dy * 0.2) +
        " " +
        (ey - dy * 0.3 + dx * 0.2) +
        "L" +
        ex +
        " " +
        ey +
        "L" +
        (ex - dx * 0.3 + dy * 0.2) +
        " " +
        (ey - dy * 0.3 - dx * 0.2),
    );
  }
  context.putImageData(image, 0, 0);
  overlay.setAttribute("viewBox", "0 0 " + width + " " + height);
  overlay.setAttribute("data-arrows", String(segments.length));
  arrowPath.setAttribute("d", segments.join(" "));
  const crossesWindow =
    (plane === "xz" && position < 0.5) || (plane === "xy" && position >= 0.5 && position < 1.5);
  aperturePath.setAttribute("d", crossesWindow ? (plane === "xz" ? "M2 .5V1.5" : "M2 .5V1") : "");
  text("open-position", axes[a.normal] + " = " + format.format(position) + " m");
  text(
    "open-orientation",
    axes[a.horizontal] +
      " → " +
      axes[a.vertical] +
      " ↑ · " +
      (crossesWindow ? "Ventana en verde." : "El corte no atraviesa la ventana."),
  );
  const label = (v: number) => format.format(unit === "°C" ? v - 273.15 : v) + " " + unit;
  text("open-low", label(low));
  text("open-high", label(high));
  text("open-arrow-scale", "Flechas: " + format.format(arrowScale) + " m/s a longitud máxima.");
  const marker = element("open-probe-marker", HTMLElement);
  marker.style.left = (100 * (column + 0.5)) / columns + "%";
  marker.style.top = (100 * (row + 0.5)) / rows + "%";
  const cell = sliceCell(g, plane, layer.valueAsNumber, column, row);
  const i = g.cellIndex(...cell);
  const speed = Math.hypot(...cellVector(g, state.velocity, cell));
  text(
    "open-probe",
    g
      .cellCenterM(i)
      .map((v, a) => axes[a] + " " + format.format(v) + " m")
      .join(" · ") +
      " · " +
      format.format(state.temperatureK[i]! - 273.15) +
      " °C · " +
      format.format(speed) +
      " m/s" +
      (pressure ? " · " + format.format(pressure[i]!) + " Pa" : ""),
  );
  metric("open-max", maximum, "m/s");
}

function draw(): void {
  drawField();
  const g = simulation.grid;
  const s = state;
  const p = s.lastStep?.projection;
  const b = s.balance;
  metric("open-mean", s.meanTemperatureK - 273.15, "°C");
  metric("open-in", 1000 * (p?.finalVolumeFlow.inflowM3S ?? 0), "l/s");
  metric("open-out", 1000 * (p?.finalVolumeFlow.outflowM3S ?? 0), "l/s");
  metric("open-net", 1000 * (p?.finalVolumeFlow.netOutwardM3S ?? 0), "l/s");
  metric("open-gross", b.grossInflowM3, "m³");
  metric("open-heat", b.apertureThermalEnergyJ, "J");
  text("open-energy", b.thermalErrorJ.toExponential(2) + " J");
  text("open-volume-error", b.volumeBalanceErrorM3.toExponential(2) + " m³");
  text("open-divergence", p ? p.finalMaxDivergencePerS.toExponential(2) + " s⁻¹" : "—");
  text("open-dt", s.lastStep ? String(s.lastStep.dtS) + " s" : "—");
  text("open-steps", String(s.work.accepted) + " / " + String(s.work.attempts));
  text(
    "open-active",
    g.shape.join(" × ") +
      " = " +
      g.cellCount +
      " celdas · " +
      format.format(initialK - 273.15) +
      " / " +
      format.format(s.configuration.exteriorTemperatureK - 273.15) +
      " °C",
  );
  // Native height bands are computed from the current snapshot by the simulation package.
  const profile = element("open-profile", HTMLElement);
  const children: HTMLElement[] = [];
  const bands = diagnoseFixedApertureHeightProfile(g, s.velocity);
  for (const band of [...bands].reverse()) {
    const tr = document.createElement("tr");
    const label = document.createElement("th");
    label.scope = "row";
    label.textContent = format.format(band.zLowM) + "–" + format.format(band.zHighM) + " m";
    tr.append(label);
    for (const rate of [band.inflowM3S, band.outflowM3S, band.netOutwardM3S]) {
      const td = document.createElement("td");
      td.dataset.value = String(1000 * rate);
      td.textContent = format.format(1000 * rate);
      tr.append(td);
    }
    children.push(tr);
  }
  profile.replaceChildren(...children);
  drawHistory();
  const clock = element("open-clock", HTMLElement);
  clock.dataset.seconds = String(s.elapsedS);
  clock.textContent = format.format(s.elapsedS) + " / " + DURATION_S + " s";
  const complete = s.elapsedS === DURATION_S;
  run.textContent = running ? "Pausar" : "Iniciar";
  run.disabled = complete;
  step.disabled = running || complete;
  apply.disabled = running;
  inside.disabled = running;
  outside.disabled = running;
  mesh.disabled = running;
}

function drawHistory(): void {
  const high = Math.max(initialK, state.configuration.exteriorTemperatureK) + 0.25;
  const low = Math.min(initialK, state.configuration.exteriorTemperatureK) - 0.25;
  const points = history.map(({ time, temperatureK }, i) => {
    const x = 35 + (time / DURATION_S) * 275;
    const y = 12 + ((high - temperatureK) / (high - low)) * 92;
    return (i === 0 ? "M" : "L") + x + " " + y;
  });
  const graph = document.getElementById("open-history-path");
  if (!graph) throw new Error("Missing temperature history.");
  graph.setAttribute("d", points.join(" "));
  graph.setAttribute("data-samples", String(history.length));
  text("open-chart-low", format.format(low - 273.15) + " °C");
  text("open-chart-high", format.format(high - 273.15) + " °C");
}

function stop(): void {
  running = false;
  if (timer !== undefined) window.clearTimeout(timer);
  timer = undefined;
}

function handle(operation: () => void, clearError = true): void {
  try {
    operation();
    draw();
    if (clearError) error.hidden = true;
  } catch (reason) {
    stop();
    run.textContent = "Iniciar";
    step.disabled = state.elapsedS === DURATION_S;
    apply.disabled = false;
    inside.disabled = false;
    outside.disabled = false;
    mesh.disabled = false;
    error.hidden = false;
    error.textContent =
      "Simulación detenida · último estado físico aceptado: " +
      format.format(state.elapsedS) +
      " s · " +
      String(reason);
  }
}

function advance(): void {
  simulation.advanceTo(Math.min(DURATION_S, state.elapsedS + STEP_S));
  state = simulation.snapshot();
  history.push({ time: state.elapsedS, temperatureK: state.meanTemperatureK });
  if (state.elapsedS === DURATION_S) stop();
}

function schedule(): void {
  if (!running) return;
  const speed = Number(pace.value);
  timer = window.setTimeout(
    () => {
      timer = undefined;
      if (!running) return;
      handle(advance);
      schedule();
    },
    (1000 * STEP_S) / speed,
  );
}

apply.addEventListener("click", () =>
  handle(() => {
    const candidate = newExperiment();
    const snapshot = candidate.snapshot();
    stop();
    simulation = candidate;
    state = snapshot;
    initialK = state.meanTemperatureK;
    history = [{ time: 0, temperatureK: initialK }];
    configurePlane();
  }),
);
reset.addEventListener("click", () =>
  handle(() => {
    stop();
    simulation.reset();
    state = simulation.snapshot();
    history = [{ time: 0, temperatureK: initialK }];
    inside.value = String(initialK - 273.15);
    outside.value = String(state.configuration.exteriorTemperatureK - 273.15);
    mesh.value = String(simulation.grid.requestedCellSizeM);
    configurePlane();
  }),
);
step.addEventListener("click", () => handle(advance));
run.addEventListener("click", () =>
  handle(() => {
    if (running) stop();
    else {
      running = true;
      schedule();
    }
  }),
);
planeInput.addEventListener("change", () => handle(configurePlane, false));
for (const input of [mode, layer, scale, arrows]) {
  input.addEventListener("input", () => handle(() => {}, false));
}
canvas.addEventListener("click", (event) =>
  handle(() => {
    const rect = canvas.getBoundingClientRect();
    column = Math.min(
      canvas.width - 1,
      Math.max(0, Math.floor(((event.clientX - rect.left) / rect.width) * canvas.width)),
    );
    row = Math.min(
      canvas.height - 1,
      Math.max(0, Math.floor(((event.clientY - rect.top) / rect.height) * canvas.height)),
    );
  }, false),
);
window.addEventListener("pagehide", stop);
configurePlane();
handle(() => {});
void fetch("./version.json", { cache: "no-store" })
  .then((response) => {
    if (!response.ok) throw new Error("Release marker unavailable.");
    return response.json();
  })
  .then((version: { commit?: unknown }) => {
    if (typeof version.commit === "string" && /^(local|[0-9a-f]{40})$/.test(version.commit)) {
      text("open-version", version.commit);
    }
  })
  .catch(() => {});
