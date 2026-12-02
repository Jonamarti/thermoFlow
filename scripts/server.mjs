import { createServer } from "node:http";
import { readFile } from "node:fs/promises";
import { resolve, extname, sep } from "node:path";

const mime = {
  ".html": "text/html; charset=utf-8",
  ".css": "text/css; charset=utf-8",
  ".js": "text/javascript; charset=utf-8",
  ".json": "application/json",
};

export function staticServer(root = "dist", prefix = "/thermoFlow/") {
  const base = resolve(root);
  return createServer(async (req, res) => {
    try {
      const path = decodeURIComponent(new URL(req.url, "http://localhost").pathname);
      if (!path.startsWith(prefix)) {
        res.writeHead(404).end();
        return;
      }
      const filename = resolve(base, path.slice(prefix.length) || "index.html");
      if (!filename.startsWith(base + sep)) {
        res.writeHead(403).end();
        return;
      }
      const content = await readFile(filename);
      res.writeHead(200, { "Content-Type": mime[extname(filename)] || "application/octet-stream" });
      res.end(content);
    } catch {
      res.writeHead(404).end();
    }
  });
}
