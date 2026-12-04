import type { SealedMacGrid } from "../../mesh/src/index.js";

/** Bounded radix-2 candidate; work units are distinct from dense terms and face visits. */
export const MAX_PRESSURE_FFT_WORK_UNITS = 24_000_000;
const MAX_AXIS = 64;

function finite(value: number): number {
  if (!Number.isFinite(value)) throw new RangeError("Nonfinite fast separable pressure arithmetic.");
  return value === 0 ? 0 : value;
}

export function validateFastPressureGrid(grid: SealedMacGrid): void {
  if (
    grid.shape.some(
      (n) => !Number.isSafeInteger(n) || n < 1 || n > MAX_AXIS || (n & (n - 1)) !== 0,
    )
  ) {
    throw new RangeError("Fast pressure requires power-of-two axes up to 64 cells.");
  }
}

function createPlan(n: number, spacing: number) {
  const size = 2 * n;
  const permutation = new Uint32Array(size);
  const cos = new Float64Array(n);
  const sin = new Float64Array(n);
  const phaseCos = new Float64Array(n);
  const phaseSin = new Float64Array(n);
  const scale = new Float64Array(n);
  const eigenvalues = new Float64Array(n);
  for (let i = 1; i < size; i++) {
    permutation[i] = (permutation[i >> 1]! >> 1) + (i & 1) * n;
  }
  for (let k = 0; k < n; k++) {
    const theta = (Math.PI * k) / size;
    cos[k] = Math.cos(2 * theta);
    sin[k] = Math.sin(2 * theta);
    phaseCos[k] = Math.cos(theta);
    phaseSin[k] = Math.sin(theta);
    scale[k] = Math.sqrt((k === 0 ? 1 : 2) / n);
    const lambda = finite(4 * (phaseSin[k]! / spacing) ** 2);
    if (k > 0 && lambda <= 0) throw new RangeError("Unrepresentable pressure eigenvalue.");
    eigenvalues[k] = lambda;
  }
  return { n, size, permutation, cos, sin, phaseCos, phaseSin, scale, eigenvalues };
}

type Plan = ReturnType<typeof createPlan>;

/** Unnormalized complex FFT; inverse normalization occurs in the DCT extraction. */
function fft(plan: Plan, real: Float64Array, imag: Float64Array, inverse: boolean): void {
  const { size, permutation, cos, sin } = plan;
  for (let i = 0; i < size; i++) {
    const j = permutation[i]!;
    if (j <= i) continue;
    const r = real[i]!;
    const m = imag[i]!;
    real[i] = real[j]!;
    imag[i] = imag[j]!;
    real[j] = r;
    imag[j] = m;
  }
  for (let width = 2; width <= size; width *= 2) {
    const half = width / 2;
    const stride = size / width;
    for (let start = 0; start < size; start += width) {
      for (let j = 0; j < half; j++) {
        const a = start + j;
        const b = a + half;
        const wr = cos[j * stride]!;
        const wi = (inverse ? 1 : -1) * sin[j * stride]!;
        const br = real[b]! * wr - imag[b]! * wi;
        const bi = real[b]! * wi + imag[b]! * wr;
        const ar = real[a]!;
        const ai = imag[a]!;
        real[a] = finite(ar + br);
        imag[a] = finite(ai + bi);
        real[b] = finite(ar - br);
        imag[b] = finite(ai - bi);
      }
    }
  }
}

function transform(input: Float64Array, stride: number, plan: Plan, inverse: boolean) {
  const { n, size, phaseCos, phaseSin, scale } = plan;
  const output = new Float64Array(input.length);
  const real = new Float64Array(size);
  const imag = new Float64Array(size);
  const block = n * stride;
  for (let start = 0; start < input.length; start += block) {
    for (let offset = 0; offset < stride; offset++) {
      if (inverse) {
        const dc = finite((2 * input[start + offset]!) / scale[0]!);
        real[0] = dc;
        imag[0] = 0;
        real[n] = 0;
        imag[n] = 0;
        for (let k = 1; k < n; k++) {
          const amplitude = finite((2 * input[start + offset + k * stride]!) / scale[k]!);
          const r = finite(amplitude * phaseCos[k]!);
          const m = finite(amplitude * phaseSin[k]!);
          real[k] = r;
          imag[k] = m;
          real[size - k] = r;
          imag[size - k] = -m;
        }
      } else {
        for (let j = 0; j < n; j++) {
          const value = input[start + offset + j * stride]!;
          real[j] = value;
          real[size - 1 - j] = value;
          imag[j] = 0;
          imag[size - 1 - j] = 0;
        }
      }
      fft(plan, real, imag, inverse);
      for (let k = 0; k < n; k++) {
        output[start + offset + k * stride] = finite(
          inverse
            ? real[k]! / size
            : (0.5 * (real[k]! * phaseCos[k]! + imag[k]! * phaseSin[k]!)) * scale[k]!,
        );
      }
    }
  }
  return output;
}

/** Same homogeneous-Neumann eigenbasis, evaluated via even extension and radix-2 FFT. */
export function solveFastSeparablePressure(
  grid: SealedMacGrid,
  compatible: Float64Array,
  maxUnits: number,
) {
  validateFastPressureGrid(grid);
  const [nx, ny, nz] = grid.shape;
  const count = grid.cellCount;
  // Charge 5n plan entries per axis, N modal entries, and all forward/inverse
  // line work: 2n extension/spectrum entries, 2n permutation visits, n extraction
  // entries, and n log2(2n) complex butterflies per line.
  const transformTerms =
    5 * (nx + ny + nz) +
    count +
    2 * count * (Math.log2(2 * nx) + Math.log2(2 * ny) + Math.log2(2 * nz) + 15);
  if (!Number.isSafeInteger(transformTerms) || transformTerms > maxUnits) {
    throw new RangeError("Pressure FFT work budget exceeded.");
  }
  const x = createPlan(nx, grid.spacingM[0]);
  const y = createPlan(ny, grid.spacingM[1]);
  const z = createPlan(nz, grid.spacingM[2]);
  const fx = transform(compatible, 1, x, false);
  const fy = transform(fx, nx, y, false);
  const coefficients = transform(fy, nx * ny, z, false);
  coefficients[0] = 0;
  for (let k = 0; k < nz; k++) {
    for (let j = 0; j < ny; j++) {
      for (let i = 0; i < nx; i++) {
        const offset = i + nx * (j + ny * k);
        if (offset === 0) continue;
        const lambda = finite(x.eigenvalues[i]! + y.eigenvalues[j]! + z.eigenvalues[k]!);
        coefficients[offset] = finite(coefficients[offset]! / lambda);
      }
    }
  }
  const iz = transform(coefficients, nx * ny, z, true);
  const iy = transform(iz, nx, y, true);
  const q = transform(iy, 1, x, true);
  return { q, transformTerms };
}
