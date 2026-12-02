import test from "node:test";
import assert from "node:assert/strict";
import { mkdir } from "node:fs/promises";
import { chromium } from "playwright-core";
import { staticServer } from "../../scripts/server.mjs";

test(
  "convection viewer displays real velocity and pressure without changing the physical clock",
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
      await page.goto(new URL("spatial.html", base).href);
      await page.locator("#convection-link").click();
      await page.waitForURL(new URL("convection.html", base).href);
      await page.waitForFunction(() => document.querySelector("#flow-canvas").width === 6);
      const version = await (await page.request.get(new URL("version.json", base).href)).json();
      await page.waitForFunction(
        (commit) => document.querySelector("#flow-version").textContent === commit,
        version.commit,
      );
      const seconds = async () =>
        Number(await page.locator("#flow-clock").getAttribute("data-seconds"));
      const speed = async () => Number(await page.locator("#flow-max").getAttribute("data-mps"));
      const vectors = async () =>
        Number(await page.locator("#flow-arrows").getAttribute("data-arrows"));
      assert.equal(await vectors(), 0);
      assert.equal(await page.locator('#flow-mode option[value="pressure"]').isDisabled(), true);
      for (let i = 0; i < 8; i++) await page.locator("#flow-step").click();
      assert.equal(await seconds(), 2);
      assert.ok((await speed()) > 0.1);
      assert.ok((await vectors()) > 0);
      const before = await speed();
      await mkdir("artifacts", { recursive: true });
      await page.screenshot({
        path: "artifacts/convection-temperature-desktop.png",
        fullPage: true,
      });
      await page.locator("#flow-mode").selectOption("pressure");
      assert.match(await page.locator("#flow-high").textContent(), /Pa/);
      await page.screenshot({ path: "artifacts/convection-pressure-desktop.png", fullPage: true });
      await page.locator("#flow-mode").selectOption("speed");
      assert.match(await page.locator("#flow-high").textContent(), /m\/s/);
      await page.locator("#flow-plane").selectOption("xy");
      assert.equal(await page.locator("#flow-canvas").getAttribute("height"), "5");
      await page.locator("#flow-plane").selectOption("yz");
      assert.equal(await page.locator("#flow-canvas").getAttribute("width"), "5");
      await page.locator("#flow-overlay").uncheck();
      assert.equal(await vectors(), 0);
      await page.locator("#flow-overlay").check();
      await page.locator("#flow-scale").selectOption("fixed");
      assert.equal(await seconds(), 2);
      assert.equal(await speed(), before);
      await page.locator("#flow-case").selectOption("no-gravity");
      assert.equal(await seconds(), 0);
      await page.locator("#flow-step").click();
      assert.equal(await speed(), 0);
      assert.equal(await vectors(), 0);
      await page.locator("#flow-case").selectOption("stable");
      await page.locator("#flow-step").click();
      assert.ok((await speed()) <= 1e-10);
      await page.locator("#flow-case").selectOption("lateral");
      await page.locator("#flow-plane").selectOption("xz");
      await page.locator("#flow-mode").selectOption("temperature");
      await page.locator("#flow-step").click();
      await page.setViewportSize({ width: 390, height: 844 });
      assert.equal(
        await page.evaluate(() => document.documentElement.scrollWidth <= window.innerWidth),
        true,
      );
      await page.screenshot({
        path: "artifacts/convection-temperature-mobile.png",
        fullPage: true,
      });
      assert.equal(await page.locator("#flow-error").isHidden(), true);
      assert.deepEqual(errors, []);
    } finally {
      await browser?.close();
      if (server) await new Promise((resolve) => server.close(resolve));
    }
  },
);
