/** Dense Float64 bounded diagnostic, overwrites the supplied matrix. */
const finite = (n: number): number => {
  if (!Number.isFinite(n)) throw new RangeError("Interior pressure graph requires finite values.");
  return n;
};
export function solveGroundedCholesky(a: Float64Array[], b: number[]): number[] {
  const n = b.length;
  for (let i = 0; i < n; i++) {
    for (let j = 0; j <= i; j++) {
      let value = a[i]![j]!;
      for (let k = 0; k < j; k++) value -= a[i]![k]! * a[j]![k]!;
      if (i === j && !(value > 0))
        throw new RangeError("Unresolved grounded interior pressure pivot.");
      a[i]![j] = finite(i === j ? Math.sqrt(value) : value / a[j]![j]!);
    }
  }
  const x = b.slice();
  for (let i = 0; i < n; i++) {
    for (let j = 0; j < i; j++) x[i]! -= a[i]![j]! * x[j]!;
    x[i] = finite(x[i]! / a[i]![i]!);
  }
  for (let i = n - 1; i >= 0; i--) {
    for (let j = i + 1; j < n; j++) x[i]! -= a[j]![i]! * x[j]!;
    x[i] = finite(x[i]! / a[i]![i]!);
  }
  return x;
}
