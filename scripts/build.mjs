import { cp, mkdir, rm, writeFile } from "node:fs/promises";
import { execFileSync } from "node:child_process";

await rm("dist", { recursive: true, force: true });
execFileSync(process.execPath, ["node_modules/typescript/bin/tsc", "-p", "tsconfig.json"], {
  stdio: "inherit",
});
await mkdir("dist/vendor/three/addons/controls", { recursive: true });
for (const name of ["three.module.js", "three.core.js"]) {
  await cp("node_modules/three/build/" + name, "dist/vendor/three/" + name);
}
await cp(
  "node_modules/three/examples/jsm/controls/OrbitControls.js",
  "dist/vendor/three/addons/controls/OrbitControls.js",
);
await cp("node_modules/three/LICENSE", "dist/vendor/three/LICENSE");
await cp("apps/web/index.html", "dist/index.html");
await cp("apps/web/spatial.html", "dist/spatial.html");
await cp("apps/web/convection.html", "dist/convection.html");
await cp("apps/web/ventilation.html", "dist/ventilation.html");
await cp("apps/web/styles.css", "dist/styles.css");
await writeFile("dist/.nojekyll", "");

// Public release marker: reproducible, contains no runtime secrets.
const commit = process.env.GITHUB_SHA ?? "local";
if (commit !== "local" && !/^[0-9a-f]{40}$/.test(commit)) throw new Error("Invalid build SHA.");
await writeFile(
  "dist/version.json",
  JSON.stringify({ commit, model: "sealed-analytic-0d" }) + "\n",
);
