import { dirname, relative, resolve, sep } from "node:path";
import ts from "typescript";

// The reference solver never imports rendering, Node I/O, or the UI.
const allowed = new Map([
  ["domain", []],
  ["mesh", ["domain"]],
  ["physics", ["domain", "mesh"]],
  ["simulation", ["domain", "mesh", "physics"]],
  ["templates", ["domain"]],
  ["experiments", ["domain", "templates", "simulation"]],
  ["backend-webgpu", ["domain", "mesh", "physics", "simulation"]],
]);
function components(path) {
  return path.split(sep);
}

export function assertPackageImport(root, source, specifier) {
  const src = components(relative(root, source));
  const owner = src[1];
  if (src[0] !== "packages" || !allowed.has(owner)) throw new Error("Unknown package: " + source);
  if (!specifier.startsWith("./") && !specifier.startsWith("../")) {
    throw new Error(owner + " may not import external module " + specifier);
  }
  const target = components(relative(root, resolve(dirname(source), specifier)));
  if (target[0] !== "packages" || target[2] !== "src" || !allowed.has(target[1])) {
    throw new Error(owner + " may not import outside package src: " + specifier);
  }
  if (owner !== target[1]) {
    if (!allowed.get(owner).includes(target[1]))
      throw new Error(owner + " may not depend on " + target[1]);
    if (target.length !== 4 || target[3] !== "index.js") {
      throw new Error("Cross-package import must use public src/index.js: " + specifier);
    }
  }
}

export function moduleSpecifiers(filename, content) {
  const ast = ts.createSourceFile(filename, content, ts.ScriptTarget.Latest, true);
  const results = [];
  function visit(node) {
    if ((ts.isImportDeclaration(node) || ts.isExportDeclaration(node)) && node.moduleSpecifier) {
      if (!ts.isStringLiteralLike(node.moduleSpecifier))
        throw new Error("Nonliteral import in " + filename);
      results.push(node.moduleSpecifier.text);
    }
    if (ts.isImportTypeNode(node)) {
      if (!ts.isLiteralTypeNode(node.argument) || !ts.isStringLiteralLike(node.argument.literal)) {
        throw new Error("Nonliteral type import in " + filename);
      }
      results.push(node.argument.literal.text);
    }
    if (
      ts.isImportEqualsDeclaration(node) ||
      (ts.isCallExpression(node) &&
        ts.isIdentifier(node.expression) &&
        node.expression.text === "require")
    ) {
      throw new Error("CommonJS import forbidden in " + filename);
    }
    if (ts.isCallExpression(node) && node.expression.kind === ts.SyntaxKind.ImportKeyword) {
      if (!node.arguments[0] || !ts.isStringLiteralLike(node.arguments[0]))
        throw new Error("Nonliteral dynamic import in " + filename);
      results.push(node.arguments[0].text);
    }
    ts.forEachChild(node, visit);
  }
  visit(ast);
  return results;
}
