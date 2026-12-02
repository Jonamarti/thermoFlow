import { toCelsius, toKelvin } from "../../../packages/domain/src/index.js";
import { SEALED_ROOM } from "../../../packages/templates/src/index.js";
import { SealedSimulation } from "../../../packages/simulation/src/index.js";
import { createRoomView } from "./scene.js";

function element<T extends HTMLElement>(id: string, type: { new (): T }): T {
  const found = document.getElementById(id);
  if (!(found instanceof type)) throw new Error("Missing element: " + id);
  return found;
}

const inside = element("inside", HTMLElement);
const outside = element("outside", HTMLElement);
const outsideLabel = element("outside-label", HTMLOutputElement);
const outsideInput = element("outside-input", HTMLInputElement);
const initialInput = element("initial-input", HTMLInputElement);
const speed = element("speed", HTMLSelectElement);
const clock = element("clock", HTMLElement);
const run = element("run", HTMLButtonElement);
const step = element("step", HTMLButtonElement);
const reset = element("reset", HTMLButtonElement);
const error = element("error", HTMLElement);
const energy = element("energy", HTMLElement);
const power = element("power", HTMLElement);
const mass = element("mass", HTMLElement);
const volume = element("volume", HTMLElement);
const sceneHost = element("scene", HTMLElement);
const sceneMessage = element("scene-message", HTMLElement);
const cameraReset = element("camera-reset", HTMLButtonElement);
const simulation = new SealedSimulation(SEALED_ROOM.dimensions, toKelvin(20), toKelvin(5));
const decimal = new Intl.NumberFormat("es-ES", {
  minimumFractionDigits: 1,
  maximumFractionDigits: 1,
});
let running = false;
let lastMs = performance.now();

function temperatureText(k: number): string {
  return decimal.format(toCelsius(k)) + " °C";
}
function formatClock(seconds: number): string {
  const n = Math.floor(seconds);
  return [Math.floor(n / 3600), Math.floor(n / 60) % 60, n % 60]
    .map((v) => String(v).padStart(2, "0"))
    .join(":");
}
function render(): void {
  const state = simulation.snapshot();
  inside.textContent = temperatureText(state.temperatureK);
  outside.textContent = temperatureText(state.exteriorK);
  outsideLabel.value = outsideInput.value + " °C";
  clock.textContent = formatClock(state.elapsedS);
  clock.dataset.seconds = String(state.elapsedS);
  volume.textContent = decimal.format(state.volumeM3) + " m³";
  power.textContent = state.thermalPowerW + " W";
  mass.textContent = state.massFlowKgS + " kg/s";
  energy.textContent = state.energyErrorJ + " J";
  run.textContent = running ? "Pausar" : "Iniciar";
  step.disabled = running;
}
function tick(now: number): void {
  if (running) simulation.advance(((now - lastMs) / 1000) * Number(speed.value));
  lastMs = now;
}
function handle(operation: () => void): void {
  try {
    operation();
    error.hidden = true;
  } catch (reason) {
    running = false;
    error.textContent = reason instanceof Error ? reason.message : String(reason);
    error.hidden = false;
  }
  render();
}
outsideInput.addEventListener("input", () =>
  handle(() => {
    tick(performance.now());
    simulation.setExterior(toKelvin(outsideInput.valueAsNumber));
  }),
);
run.addEventListener("click", () =>
  handle(() => {
    tick(performance.now());
    running = !running;
  }),
);
step.addEventListener("click", () => handle(() => simulation.advance(60)));
reset.addEventListener("click", () =>
  handle(() => {
    if (!initialInput.checkValidity() || !Number.isFinite(initialInput.valueAsNumber)) {
      throw new RangeError("Introduce una temperatura inicial entre -30 y 50 °C.");
    }
    simulation.reset(toKelvin(initialInput.valueAsNumber));
    running = false;
    lastMs = performance.now();
  }),
);
speed.addEventListener("change", () => {
  // End the previous interval before beginning the new speed segment.
  // The maximum timing error is one UI tick (100 ms); no physics depends on FPS.
  lastMs = performance.now();
});
window.setInterval(() => {
  if (running) handle(() => tick(performance.now()));
}, 100);

function sceneFailure(): void {
  sceneHost.dataset.status = "error";
  sceneMessage.hidden = false;
  sceneMessage.textContent =
    "Vista 3D no disponible. El modelo térmico y sus controles siguen funcionando.";
  cameraReset.disabled = true;
}
try {
  const view = createRoomView(sceneHost, SEALED_ROOM);
  sceneMessage.hidden = true;
  cameraReset.addEventListener("click", view.reset);
  sceneHost.addEventListener("scene-lost", sceneFailure);
  window.addEventListener("pagehide", (event) => {
    if (!event.persisted) view.dispose();
  });
} catch {
  sceneFailure();
}
render();
