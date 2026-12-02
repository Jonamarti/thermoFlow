import { mkdir, writeFile } from "node:fs/promises";
import { setTimeout as delay } from "node:timers/promises";

const { BASE_URL, EXPECTED_SHA } = process.env;
if (!BASE_URL || !EXPECTED_SHA || !/^[0-9a-f]{40}$/.test(EXPECTED_SHA)) {
  throw new Error("BASE_URL and a full EXPECTED_SHA are required.");
}
const base = new URL(BASE_URL.endsWith("/") ? BASE_URL : BASE_URL + "/");
if (base.protocol !== "https:" || base.username || base.password) {
  throw new Error("A public HTTPS deployment URL is required.");
}
const attempts = [];
let matched = false;
for (let i = 1; i <= 12; i++) {
  const marker = new URL("version.json", base);
  marker.searchParams.set("expected", EXPECTED_SHA);
  marker.searchParams.set("attempt", String(i));
  try {
    const response = await fetch(marker, { cache: "no-store", signal: AbortSignal.timeout(8000) });
    if (!response.ok) throw new Error("HTTP " + response.status);
    const version = await response.json();
    attempts.push({ attempt: i, http: response.status, commit: version.commit ?? null });
    matched = version.commit === EXPECTED_SHA && version.model === "sealed-analytic-0d";
    if (matched) break;
  } catch (error) {
    attempts.push({ attempt: i, error: String(error) });
  }
  if (i < 12) await delay(5000);
}
await mkdir("artifacts", { recursive: true });
await writeFile(
  "artifacts/deployment.json",
  JSON.stringify({ url: base.href, expected: EXPECTED_SHA, matched, attempts }, null, 2) + "\n",
);
if (!matched) throw new Error("Public site did not serve the expected commit: " + EXPECTED_SHA);
console.log("Public release verified: " + EXPECTED_SHA + " at " + base.href);
