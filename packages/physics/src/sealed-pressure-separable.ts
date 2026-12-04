import type { SealedMacGrid } from "../../mesh/src/index.js";

/** Bounded direct DCT reference, not an FFT or a general-geometry solver. */
export const MAX_PRESSURE_TRANSFORM_TERMS = 8_000_000;

function finite(value: number): number {
  if (!Number.isFinite(value)) throw new RangeError("Nonfinite separable pressure arithmetic.");
  return value === 0 ? 0 : value;
}

function modes(n: number, spacing: number) {
  const basis = new Float64Array(n * n);
  const eigenvalues = new Float64Array(n);
  for (let k = 0; k < n; k++) {
    const scale = Math.sqrt((k === 0 ? 1 : 2) / n);
    const lambda = finite(4 * (Math.sin((Math.PI * k) / (2 * n)) / spacing) ** 2);
    if (k > 0 && lambda <= 0) throw new RangeError("Unrepresentable pressure eigenvalue.");
    eigenvalues[k] = lambda;
    for (let j = 0; j < n; j++) {
      basis[k * n + j] = finite(scale * Math.cos((Math.PI * k * (j + 0.5)) / n));
    }
  }
  return { basis, eigenvalues };
}

function transform(
  input: Float64Array,
  n: number,
  stride: number,
  basis: Float64Array,
  inverse: boolean,
): Float64Array {
  const output = new Float64Array(input.length);
  const block = n * stride;
  for (let start = 0; start < input.length; start += block) {
    for (let offset = 0; offset < stride; offset++) {
      for (let k = 0; k < n; k++) {
        let sum = 0;
        let correction = 0;
        for (let j = 0; j < n; j++) {
          const weight = basis[inverse ? j * n + k : k * n + j]!;
          const term = weight * input[start + offset + j * stride]! - correction;
          const updated = sum + term;
          correction = updated - sum - term;
          sum = updated;
        }
        output[start + offset + k * stride] = finite(sum);
      }
    }
  }
  return output;
}

/** Solve the same constant-spacing Neumann matrix on its mean-zero subspace. */
export function solveSeparablePressure(
  grid: SealedMacGrid,
  compatible: Float64Array,
  maxTerms: number,
) {
  const [nx, ny, nz] = grid.shape;
  const count = grid.cellCount;
  // Charge all basis entries, eigenvalues, modal entries and both transform passes.
  const transformTerms = nx ** 2 + ny ** 2 + nz ** 2 + nx + ny + nz +
    count + 2 * count * (nx + ny + nz);
  if (!Number.isSafeInteger(transformTerms) || transformTerms > maxTerms) {
    throw new RangeError("Pressure transform work budget exceeded.");
  }
  const x = modes(nx, grid.spacingM[0]);
  const y = modes(ny, grid.spacingM[1]);
  const z = modes(nz, grid.spacingM[2]);
  const forwardX = transform(compatible, nx, 1, x.basis, false);
  const forwardY = transform(forwardX, ny, nx, y.basis, false);
  const coefficients = transform(forwardY, nz, nx * ny, z.basis, false);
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
  const inverseZ = transform(coefficients, nz, nx * ny, z.basis, true);
  const inverseY = transform(inverseZ, ny, nx, y.basis, true);
  const q = transform(inverseY, nx, 1, x.basis, true);
  return { q, transformTerms };
}
