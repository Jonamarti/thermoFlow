import test from "node:test";
import assert from "node:assert/strict";
import { chromium } from "playwright-core";
import { staticServer } from "../../scripts/server.mjs";

test(
  "reselecting the same diffusion probe keeps its recorded samples",
  { timeout: 90000 },
  async () => {
    const external = process.env.BASE_URL;
    const server = external ? null : staticServer();
    if (server) await new Promise((resolve) => server.listen(0, "127.0.0.1", resolve));
    let browser;
    try {
      browser = await chromium.launch({
        executablePath: process.env.PLAYWRIGHT_CHROMIUM_EXECUTABLE || undefined,
        args: ["--enable-webgl", "--use-angle=swiftshader", "--enable-unsafe-swiftshader"],
      });
      const page = await browser.newPage({ viewport: { width: 390, height: 844 } });
      const errors = [];
      page.on("pageerror", (error) => errors.push(error.message));
      const url = external || "http://127.0.0.1:" + server.address().port + "/thermoFlow/";
      const base = new URL(url.endsWith("/") ? url : url + "/");
      await page.goto(new URL("spatial.html", base).href);
      const state = () =>
        page.evaluate(() => ({
          clock: document.querySelector("#lab-clock").dataset.seconds,
          samples: document.querySelector("#probe-history").textContent,
          polyline: document.querySelector("#probe-line").getAttribute("points"),
          kelvin: document.querySelector("#probe-temperature").dataset.temperatureK,
          coordinate: document.querySelector("#probe-coordinate").textContent,
          column: document.querySelector("#probe-column").value,
          row: document.querySelector("#probe-row").value,
        }));
      const canvas = page.locator("#thermal-canvas");
      await page.locator("#lab-step").click();
      await page.locator("#lab-step").click();
      const before = await state();
      assert.equal(before.clock, "10");
      assert.match(before.samples, /3 muestras/);
      const clickCell = async (col, row) => {
        await canvas.scrollIntoViewIfNeeded();
        const bounds = await canvas.boundingBox();
        const cols = Number(await canvas.getAttribute("width"));
        const rows = Number(await canvas.getAttribute("height"));
        await page.mouse.click(
          bounds.x + (bounds.width * (col - 0.5)) / cols,
          bounds.y + (bounds.height * (row - 0.5)) / rows,
        );
      };
      await clickCell(+before.column, +before.row);
      const after = await state();
      assert.equal(after.coordinate, before.coordinate);
      assert.deepEqual(after, before);
      await clickCell(1, +before.row);
      const next = await state();
      assert.notEqual(next.coordinate, before.coordinate);
      assert.match(next.samples, /1 muestras · desde 10 s/);
      assert.equal(next.clock, "10");
      await page.locator("#lab-step").click();
      assert.match((await state()).samples, /2 muestras · desde 10 s/);
      assert.deepEqual(errors, []);
    } finally {
      await browser?.close();
      if (server) await new Promise((resolve) => server.close(resolve));
    }
  },
);
