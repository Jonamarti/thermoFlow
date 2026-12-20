import test from "node:test";
import assert from "node:assert/strict";
import { mkdir } from "node:fs/promises";
import { chromium } from "playwright-core";
import { staticServer } from "../../scripts/server.mjs";

test(
  "fixed aperture viewer displays actual flow, temperature history and separate playback clock",
  { timeout: 90000 },
  async () => {
    const external = process.env.BASE_URL;
    const server = external ? null : staticServer();
    if (server) await new Promise((resolve) => server.listen(0, "127.0.0.1", resolve));
    let browser;
    try {
      browser = await chromium.launch({
        args: ["--enable-webgl", "--use-angle=swiftshader", "--enable-unsafe-swiftshader"],
      });
      const page = await browser.newPage({ viewport: { width: 1280, height: 900 } });
      const errors = [];
      page.on("pageerror", (e) => errors.push(String(e)));
      const url = external || "http://127.0.0.1:" + server.address().port + "/thermoFlow/";
      const base = new URL(url.endsWith("/") ? url : url + "/");
      await page.goto(new URL("convection.html", base).href);
      await page.locator("#ventilation-link").click();
      await page.waitForURL(new URL("ventilation.html", base).href);
      const version = await (await page.request.get(new URL("version.json", base).href)).json();
      await page.waitForFunction(
        (commit) => document.querySelector("#open-version").textContent === commit,
        version.commit,
      );
      const value = async (id) =>
        Number(await page.locator("#open-" + id).getAttribute("data-value"));
      const time = async () =>
        Number(await page.locator("#open-clock").getAttribute("data-seconds"));
      const vectors = async () =>
        Number(await page.locator("#open-arrows").getAttribute("data-arrows"));
      const samples = async () =>
        Number(await page.locator("#open-history-path").getAttribute("data-samples"));
      const near = (a, b, tol = 1e-8) => assert.ok(Math.abs(a - b) <= tol, a + " != " + b);
      const pressure = page.locator('#open-mode option[value="pressure"]');
      const bands = page.locator("#open-profile tr");
      const band = async (row, column) =>
        Number(await bands.nth(row).locator("td").nth(column).getAttribute("data-value"));
      assert.equal(await time(), 0);
      assert.equal(await samples(), 1);
      assert.equal(await vectors(), 0);
      assert.equal(await value("in"), 0);
      assert.equal(await pressure.isDisabled(), true);
      assert.equal(await bands.count(), 2);
      assert.notEqual(await page.locator("#open-window-path").getAttribute("d"), "");
      const probe = page.locator("#open-probe");
      assert.doesNotMatch(await probe.innerText(), / Pa$/);
      await page.locator("#open-step").click();
      await page.locator("#open-mode").selectOption("pressure");
      // Native CPU reference at t=0.125 s for the same fixed-window case.
      // Compare three different cell indices (both signs) rather than trusting
      // the layer name or the presence of a number in Pa.
      const probeCases = [
        ["xz", 0.88, 0.18, [1.75, 0.25, 1.75], 0.42552489862364606],
        ["xy", 0.14, 0.28, [0.25, 0.75, 1.25], 0.14913783317192192],
        ["yz", 0.71, 0.69, [1.25, 0.75, 0.75], -0.14209588363111048],
      ];
      for (const [plane, x, y, xyz, pressurePa] of probeCases) {
        await page.locator("#open-plane").selectOption(plane);
        const canvas = page.locator("#open-canvas");
        const box = await canvas.boundingBox();
        assert.ok(box);
        await canvas.dispatchEvent("click", {
          clientX: box.x + x * box.width,
          clientY: box.y + y * box.height,
        });
        const reading = await probe.innerText();
        const coords = [...reading.matchAll(/[XYZ] ([-\d,]+) m/g)].map(([, n]) =>
          Number(n.replace(",", ".")),
        );
        assert.deepEqual(coords, xyz);
        const shownPressure = reading.match(/([-\d,]+) Pa$/);
        assert.ok(shownPressure);
        // The probe displays at most three decimal places.
        near(Number(shownPressure[1].replace(",", ".")), pressurePa, 0.0005 + 1e-12);
        assert.equal(await time(), 0.125);
      }
      await page.locator("#open-mode").selectOption("temperature");
      await page.locator("#open-plane").selectOption("xz");
      for (let i = 1; i < 4; i++) await page.locator("#open-step").click();
      assert.equal(await time(), 0.5);
      assert.equal(await samples(), 5);
      assert.equal(await pressure.isEnabled(), true);
      // Exact published #88 case at h=.5, dt=1/64 s, t=.5 s.
      near(await value("mean"), 304.9894155417476 - 273.15);
      near(await value("in"), 29.095394422571953);
      near(await value("out"), 29.095394422278095);
      near(await value("gross"), 0.00847174014136467);
      near(await value("heat"), -36.47827692114893, 1e-6);
      assert.ok((await value("max")) > 0);
      assert.ok((await vectors()) > 0);
      assert.ok((await band(0, 1)) > 0);
      assert.equal(await band(0, 0), 0);
      assert.ok((await band(1, 0)) > 0);
      assert.equal(await band(1, 1), 0);
      await mkdir("artifacts", { recursive: true });
      await page.screenshot({ path: "artifacts/ventilation-desktop.png", fullPage: true });
      const mean = await value("mean");
      await page.locator("#open-mode").selectOption("pressure");
      await page.locator("#open-plane").selectOption("xy");
      await page.locator("#open-scale").selectOption("auto");
      await page.locator("#open-vectors").uncheck();
      assert.equal(await vectors(), 0);
      assert.equal(await time(), 0.5);
      assert.equal(await samples(), 5);
      assert.equal(await value("mean"), mean);
      await page.locator("#open-pace").selectOption("4");
      assert.equal(await time(), 0.5);
      // Invalid new experiment must not destroy the valid clock/fields.
      await page.locator("#open-inside").fill("45");
      await page.locator("#open-apply").click();
      assert.equal(await page.locator("#open-error").isVisible(), true);
      assert.equal(await time(), 0.5);
      assert.equal(await value("mean"), mean);
      await page.locator("#open-reset").click();
      assert.equal(await time(), 0);
      assert.equal(await samples(), 1);
      assert.equal(await value("in"), 0);
      assert.equal(await pressure.isDisabled(), true);
      assert.doesNotMatch(await probe.innerText(), / Pa$/);
      // Same number of requested manual steps, different pace: exact same result.
      for (let i = 0; i < 4; i++) await page.locator("#open-step").click();
      assert.equal(await value("mean"), mean);
      await page.locator("#open-inside").fill("26.85");
      await page.locator("#open-outside").fill("31.85");
      await page.locator("#open-mesh").selectOption("0.25");
      await page.locator("#open-apply").click();
      assert.equal(await time(), 0);
      assert.equal(await bands.count(), 4);
      await page.locator("#open-step").click();
      assert.ok((await value("heat")) > 0);
      assert.ok((await band(0, 0)) > 0);
      assert.ok((await band(3, 1)) > 0);
      await page.locator("#open-inside").fill("30");
      await page.locator("#open-outside").fill("30");
      await page.locator("#open-apply").click();
      await page.locator("#open-step").click();
      assert.equal(await value("max"), 0);
      assert.equal(await value("in"), 0);
      assert.equal(await value("heat"), 0);
      await page.locator("#open-pace").selectOption("0.5");
      await page.locator("#open-run").click();
      assert.equal(await page.locator("#open-apply").isDisabled(), true);
      await page.waitForFunction(
        () => Number(document.querySelector("#open-clock").dataset.seconds) > 0.125,
      );
      await page.locator("#open-run").click();
      const paused = await time();
      await page.waitForTimeout(500);
      assert.equal(await time(), paused);
      assert.equal(await page.locator("#open-apply").isEnabled(), true);
      await page.setViewportSize({ width: 390, height: 844 });
      await page.screenshot({ path: "artifacts/ventilation-mobile.png", fullPage: true });
      const layout = await page.evaluate(() => ({
        viewport: innerWidth,
        document: document.documentElement.scrollWidth,
        overflow: [...document.querySelectorAll("body *")]
          .filter((node) => node.getBoundingClientRect().right > innerWidth + 1)
          .map((node) => node.id || node.tagName)
          .slice(0, 12),
      }));
      assert.ok(layout.document <= layout.viewport, JSON.stringify(layout));
      assert.deepEqual(errors, []);
    } finally {
      if (browser) await browser.close();
      if (server) await new Promise((resolve) => server.close(resolve));
    }
  },
);
