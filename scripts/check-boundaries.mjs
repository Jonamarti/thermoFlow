import { readdir, readFile } from "node:fs/promises";
import { resolve, extname } from "node:path";
import { assertPackageImport, moduleSpecifiers } from "./lib/architecture.mjs";

const root = resolve(".");
const packages = resolve(root, "packages");
let checked = 0;
async function visit(directory) {
  for (const entry of await readdir(directory, { withFileTypes: true })) {
    const path = resolve(directory, entry.name);
    if (entry.isDirectory()) await visit(path);
    else if ([".ts", ".tsx", ".js", ".mjs", ".mts", ".cjs", ".cts"].includes(extname(path))) {
      const imports = moduleSpecifiers(path, await readFile(path, "utf8"));
      for (const specifier of imports) assertPackageImport(root, path, specifier);
      checked++;
    }
  }
}
await visit(packages);
if (checked === 0) throw new Error("No package source checked.");
console.log("Architecture: checked " + checked + " source files.");
