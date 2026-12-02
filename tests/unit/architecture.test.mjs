import test from "node:test";
import assert from "node:assert/strict";
import { resolve } from "node:path";
import { assertPackageImport, moduleSpecifiers } from "../../scripts/lib/architecture.mjs";
const root = resolve(".");
const file = (pkg) => resolve(root, "packages", pkg, "src", "index.ts");

test("package dependency direction and public API are enforced", () => {
  assert.doesNotThrow(() =>
    assertPackageImport(root, file("physics"), "../../domain/src/index.js"),
  );
  assert.doesNotThrow(() => assertPackageImport(root, file("simulation"), "./clock.js"));
  for (const specifier of [
    "three",
    "node:fs",
    "../../simulation/src/index.js",
    "../../domain/src/internal.js",
    "../../../apps/web/src/main.js",
  ]) {
    assert.throws(() => assertPackageImport(root, file("physics"), specifier));
  }
  assert.throws(() => assertPackageImport(root, file("domain"), "../../physics/src/index.js"));
});
test("AST scanner detects imports, re-exports, import types and dynamic imports", () => {
  const source =
    'import type { A } from "./a.js"; export { B } from "./b.js"; type C = import("./c.js").C; const d = import("./d.js");';
  assert.deepEqual(moduleSpecifiers("example.ts", source), [
    "./a.js",
    "./b.js",
    "./c.js",
    "./d.js",
  ]);
  assert.throws(() => moduleSpecifiers("example.ts", "const x = import(name);"));
  assert.throws(() => moduleSpecifiers("example.ts", 'const x = require("node:fs");'));
});
