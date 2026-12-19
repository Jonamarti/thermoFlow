import { mkdir, writeFile } from "node:fs/promises";
import { runFixedMultiApertureViscosityAblation } from "../dist/packages/experiments/src/index.js";

const mode = process.argv[2] ?? "smoke";
if (process.argv.length > 3 || !["smoke", "full"].includes(mode)) {
  throw new Error("Usage: fixed-multi-aperture-viscosity-ablation.mjs [smoke|full]");
}
const sha = process.env.GITHUB_SHA ?? "local";
if (sha !== "local" && !/^[0-9a-f]{40}$/.test(sha)) throw new Error("Invalid experiment SHA.");
const result = runFixedMultiApertureViscosityAblation(mode);
await mkdir("artifacts", { recursive: true });
await writeFile(
  "artifacts/fixed-multi-aperture-viscosity-ablation.json",
  JSON.stringify({ ...result, sha, node: process.version }, null, 2) + "\n",
);
for (const arm of result.arms) {
  console.log(
    JSON.stringify({
      viscosityM2S: arm.viscosityM2S,
      cases: arm.cases.map((c) => ({ h: c.h, steps: c.steps, ...c.rows.at(-1) })),
    }),
  );
}
