import { cp, mkdir, rm, writeFile } from "node:fs/promises";
import { execFileSync } from "node:child_process";

await rm("dist", { recursive: true, force: true });
execFileSync(process.execPath, ["node_modules/typescript/bin/tsc", "-p", "tsconfig.json"], { stdio: "inherit" });
await mkdir("dist/vendor/three/addons/controls", { recursive: true });
for (const name of ["three.module.js", "three.core.js"]) {
  await cp("node_modules/three/build/" + name, "dist/vendor/three/" + name);
}
await cp("node_modules/three/examples/jsm/controls/OrbitControls.js", "dist/vendor/three/addons/controls/OrbitControls.js");
await cp("node_modules/three/LICENSE", "dist/vendor/three/LICENSE");
await cp("apps/web/index.html", "dist/index.html");
await cp("apps/web/styles.css", "dist/styles.css");
await writeFile("dist/.nojekyll", "");
