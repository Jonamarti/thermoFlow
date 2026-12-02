import test from "node:test";
import assert from "node:assert/strict";
import { mkdir } from "node:fs/promises";
import { chromium } from "playwright-core";
import { staticServer } from "../../scripts/server.mjs";

test(
  "spatial diagnostic page displays real diffusion snapshots and preserves the clock",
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
      await page.goto(base.href, { waitUntil: "networkidle" });
      await page.locator("#spatial-link").click();
      await page.waitForURL(new URL("spatial.html", base).href);
      const canvas = page.locator("#thermal-canvas");
      await page.waitForFunction(() => document.querySelector("#thermal-canvas").width === 20);
      const version = await (await page.request.get(new URL("version.json", base).href)).json();
      await page.waitForFunction(
        (commit) => document.querySelector("#lab-version").textContent === commit,
        version.commit,
      );
      const value = async (id) => Number(await page.locator(id).getAttribute("data-temperature-k"));
      const seconds = async () =>
        Number(await page.locator("#lab-clock").getAttribute("data-seconds"));
      const beforeMax = await value("#lab-max");
      const beforeMin = await value("#lab-min");
      assert.ok(beforeMax > 303 && beforeMin < 283.3);
      assert.equal(await seconds(), 0);
      assert.equal(await canvas.getAttribute("height"), "13");
      await page.locator("#lab-step").click();
      assert.equal(await seconds(), 5);
      assert.ok((await value("#lab-max")) < beforeMax);
      assert.ok((await value("#lab-min")) > beforeMin);
      const afterMax = await value("#lab-max");
      await page.locator("#slice-plane").selectOption("xy");
      assert.equal(await canvas.getAttribute("height"), "15");
      await page.locator("#slice-scale").selectOption("auto");
      await page.locator("#probe-column").fill("1");
      await page.locator("#probe-column").dispatchEvent("change");
      assert.ok(Math.abs((await value("#probe-temperature")) - afterMax) < 1e-10);
      assert.equal(await seconds(), 5);
      assert.equal(await value("#lab-max"), afterMax);
      await mkdir("artifacts", { recursive: true });
      await page.screenshot({ path: "artifacts/spatial-temperature-desktop.png", fullPage: true });
      await page.locator("#slice-plane").selectOption("yz");
      assert.equal(await canvas.getAttribute("width"), "15");
      await page.locator("#lab-case").selectOption("uniform");
      assert.equal(await seconds(), 0);
      assert.equal(await value("#lab-min"), 293.15);
      await page.locator("#lab-step").click();
      assert.equal(await seconds(), 5);
      assert.equal(await value("#lab-max"), 293.15);
      await page.setViewportSize({ width: 390, height: 844 });
      assert.equal(
        await page.evaluate(() => document.documentElement.scrollWidth <= window.innerWidth),
        true,
      );
      await page.screenshot({ path: "artifacts/spatial-temperature-mobile.png", fullPage: true });
      assert.deepEqual(errors, []);
    } finally {
      await browser?.close();
      if (server) await new Promise((resolve) => server.close(resolve));
    }
  },
);
