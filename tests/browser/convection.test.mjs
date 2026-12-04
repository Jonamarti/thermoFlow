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
      const lines = async () =>
        Number(await page.locator("#flow-arrows").getAttribute("data-streamlines"));
      // The interactive default is explicit FCT; historical assertions below select donor-cell.
      const scheme = page.locator("#flow-scheme");
      const activeScheme = page.locator("#flow-method-active");
      const method = () => activeScheme.getAttribute("data-scheme");
      assert.equal(await scheme.inputValue(), "fct-ssprk2");
      assert.equal(await method(), "fct-ssprk2");
      await page.locator("#flow-run").click();
      assert.equal(await scheme.isDisabled(), true);
      await page.locator("#flow-run").click();
      assert.equal(await scheme.isEnabled(), true);
      await page.locator("#flow-reset").click();
      assert.equal(await method(), "fct-ssprk2");
      await page.locator("#flow-step").click();
      assert.equal(await seconds(), 0.25);
      assert.ok((await speed()) > 0);
      await page.locator("#flow-mode").selectOption("advection");
      assert.match(await page.locator("#flow-vector-label").textContent(), /referencia Donor-cell/);
      assert.match(
        await page.locator("#flow-vector-note").textContent(),
        /no es el flujo integrado/,
      );
      await page.locator("#flow-boundary-surface").selectOption("floor");
      await page.locator("#flow-boundary-kind").selectOption("flux");
      await page.locator("#flow-boundary-value").fill("50");
      await page.locator("#flow-boundary-apply").click();
      await page.locator("#flow-step").click();
      const net = page.locator("#flow-boundary-net-energy");
      assert.ok(Math.abs(Number(await net.getAttribute("data-value")) - 150) < 1e-8);
      await scheme.selectOption("donor-cell");
      assert.equal(await method(), "donor-cell");
      assert.equal(await seconds(), 0);
      assert.equal(await speed(), 0);
      assert.equal(Number(await net.getAttribute("data-value")), 0);
      assert.ok(
        Math.abs(
          Number(await page.locator("#flow-boundary-net-power").getAttribute("data-value")) - 600,
        ) < 1e-8,
      );
      assert.equal(await page.locator("#flow-tracer-points").getAttribute("data-sample-time"), "0");
      assert.equal(await page.locator('#flow-mode option[value="pressure"]').isDisabled(), true);
      assert.doesNotMatch(await page.locator("#flow-vector-label").textContent(), /referencia/);
      await scheme.selectOption("fct-ssprk2");
      assert.equal(await method(), "fct-ssprk2");
      await page.locator("#flow-case").selectOption("uniform");
      assert.equal(await method(), "fct-ssprk2");
      assert.equal(await seconds(), 0);
      await page.locator("#flow-step").click();
      assert.equal(await speed(), 0);
      await scheme.selectOption("donor-cell");
      await page.locator("#flow-case").selectOption("lateral");
      await page.locator("#flow-mode").selectOption("temperature");
      assert.equal(await method(), "donor-cell");
      assert.equal(await seconds(), 0);

      const streamlinePath = page.locator("#flow-streamline-path");
      const toggle = page.locator("#flow-streamlines");
      await toggle.check();
      assert.equal(await lines(), 0);
      assert.equal(await streamlinePath.getAttribute("d"), "");
      assert.equal(await vectors(), 0);
      assert.equal(await page.locator('#flow-mode option[value="pressure"]').isDisabled(), true);
      for (let i = 0; i < 8; i++) await page.locator("#flow-step").click();
      assert.equal(await seconds(), 2);
      assert.ok((await speed()) > 0.1);
      assert.ok((await vectors()) > 0);
      const before = await speed();
      await mkdir("artifacts", { recursive: true });
      assert.ok((await lines()) > 0);
      assert.equal(await page.locator("#flow-arrows").getAttribute("data-streamline-time"), "2");
      const lineBefore = await streamlinePath.getAttribute("d");
      await toggle.uncheck();
      assert.equal(await lines(), 0);
      await toggle.check();
      assert.equal(await streamlinePath.getAttribute("d"), lineBefore);
      assert.equal(await seconds(), 2);
      assert.equal(await speed(), before);
      await page.screenshot({
        path: "artifacts/convection-streamlines-desktop.png",
        fullPage: true,
      });
      await page.locator("#flow-mode").selectOption("advection");
      assert.equal(await toggle.isDisabled(), true);
      assert.equal(await lines(), 0);
      assert.equal(await streamlinePath.getAttribute("d"), "");
      assert.match(await page.locator("#flow-high").textContent(), /W\/m²/);
      assert.ok((await vectors()) > 0);
      assert.equal(await seconds(), 2);
      assert.equal(await speed(), before);
      await page.screenshot({
        path: "artifacts/convection-advection-desktop.png",
        fullPage: true,
      });
      await page.locator("#flow-mode").selectOption("temperature");
      assert.equal(await toggle.isEnabled(), true);
      assert.equal(await streamlinePath.getAttribute("d"), lineBefore);
      await toggle.uncheck();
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
      await toggle.check();
      await page.locator("#flow-case").selectOption("no-gravity");
      assert.equal(await seconds(), 0);
      await page.locator("#flow-step").click();
      assert.equal(await speed(), 0);
      assert.equal(await vectors(), 0);
      assert.equal(await lines(), 0);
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
      assert.ok((await lines()) > 0);
      await page.screenshot({
        path: "artifacts/convection-streamlines-mobile.png",
        fullPage: true,
      });
      await toggle.uncheck();
      await page.screenshot({
        path: "artifacts/convection-temperature-mobile.png",
        fullPage: true,
      });
      assert.equal(await page.locator("#flow-error").isHidden(), true);
      // Uniform rest and wall heat diagnostics are computed at the current accepted time.
      await page.locator("#flow-case").selectOption("uniform");
      await page.locator("#flow-mode").selectOption("gradient");
      assert.equal(await vectors(), 0);
      assert.match(await page.locator("#flow-high").textContent(), /K\/m/);
      await page.locator("#flow-mode").selectOption("advection");
      assert.equal(await vectors(), 0);
      assert.equal(await seconds(), 0);
      await page.locator("#flow-mode").selectOption("conduction");
      await page.locator("#flow-boundary-surface").selectOption("floor");
      await page.locator("#flow-boundary-kind").selectOption("flux");
      await page.locator("#flow-boundary-value").fill("50");
      await page.locator("#flow-boundary-apply").click();
      const netPower = page.locator("#flow-boundary-net-power");
      const netEnergy = page.locator("#flow-boundary-net-energy");
      const value = async (node) => Number(await node.getAttribute("data-value"));
      assert.equal(await seconds(), 0);
      assert.ok(Math.abs((await value(netPower)) - 600) < 1e-8);
      assert.equal(await value(netEnergy), 0);
      const canvas = page.locator("#flow-canvas");
      const rect = await canvas.boundingBox();
      await canvas.click({ position: { x: rect.width / 12, y: (7 * rect.height) / 8 } });
      const probe = page.locator("#flow-probe");
      const probeZ = async () => Number(await probe.getAttribute("data-z"));
      assert.ok(Math.abs((await probeZ()) - 25) < 1e-10);
      assert.equal(await probe.getAttribute("data-unit"), "W/m²");
      assert.ok((await vectors()) > 0);
      await page.locator("#flow-mode").selectOption("gradient");
      assert.ok(Math.abs((await probeZ()) + 25 / 8.616) < 1e-10);
      assert.equal(await probe.getAttribute("data-unit"), "K/m");
      assert.match(await page.locator("#flow-high").textContent(), /10 K\/m/);
      assert.equal(await seconds(), 0);
      assert.equal(await value(netEnergy), 0);
      assert.equal(await page.locator('#flow-mode option[value="pressure"]').isDisabled(), true);
      await page.locator("#flow-overlay").uncheck();
      assert.equal(await vectors(), 0);
      await page.locator("#flow-overlay").check();
      await page.locator("#flow-mode").selectOption("conduction");
      await page.screenshot({
        path: "artifacts/convection-conduction-mobile.png",
        fullPage: true,
      });
      await page.locator("#flow-step").click();
      assert.notEqual(await probeZ(), 25);
      assert.equal(await seconds(), 0.25);
      assert.ok(Math.abs((await value(netEnergy)) - 150) < 1e-8);
      const oldSpeed = await speed();
      await page.locator("#flow-boundary-surface").selectOption("ceiling");
      await page.locator("#flow-boundary-kind").selectOption("flux");
      await page.locator("#flow-boundary-value").fill("-10");
      await page.locator("#flow-boundary-apply").click();
      assert.equal(await seconds(), 0.25);
      assert.equal(await speed(), oldSpeed);
      assert.ok(Math.abs((await value(netPower)) - 480) < 1e-8);
      assert.ok(Math.abs((await value(netEnergy)) - 150) < 1e-8);
      await page.locator("#flow-boundary-kind").selectOption("exchange");
      await page.locator("#flow-boundary-coefficient").fill("-1");
      await page.locator("#flow-boundary-apply").click();
      assert.equal(await page.locator("#flow-boundary-error").isVisible(), true);
      assert.ok(Math.abs((await value(netPower)) - 480) < 1e-8);
      assert.equal(await seconds(), 0.25);
      await page.locator("#flow-reset").click();
      assert.equal(await seconds(), 0);
      assert.equal(await value(netEnergy), 0);
      assert.ok(Math.abs((await value(netPower)) - 480) < 1e-8);
      await page.locator("#flow-step").click();
      assert.ok(Math.abs((await value(netEnergy)) - 120) < 1e-8);
      assert.equal(await page.locator("#flow-boundary-error").isHidden(), true);
      assert.equal(
        await page.evaluate(() => document.documentElement.scrollWidth <= window.innerWidth),
        true,
      );
      await page.screenshot({ path: "artifacts/convection-boundaries-mobile.png", fullPage: true });
      await page.setViewportSize({ width: 1280, height: 900 });
      await page.screenshot({
        path: "artifacts/convection-boundaries-desktop.png",
        fullPage: true,
      });
      await page.locator("#flow-case").selectOption("lateral");
      await page.locator("#flow-mode").selectOption("gradient");
      assert.ok((await vectors()) > 0);
      assert.equal(await seconds(), 0);
      await page.screenshot({
        path: "artifacts/convection-gradient-desktop.png",
        fullPage: true,
      });
      assert.equal(await page.locator("#flow-diagnostic-error").isHidden(), true);
      assert.equal(await value(netPower), 0);
      assert.equal(await value(netEnergy), 0);
      // Temporal tracers consume accepted physical snapshots, not view changes.
      await page.locator("#flow-mode").selectOption("temperature");
      await page.locator("#flow-plane").selectOption("xz");
      const tracerToggle = page.locator("#flow-tracers");
      const tracerPause = page.locator("#flow-tracer-pause");
      const tracerReset = page.locator("#flow-tracer-reset");
      const tracerGroup = page.locator("#flow-tracer-points");
      const positions = () => tracerGroup.getAttribute("data-positions");
      const sampledTime = () => tracerGroup.getAttribute("data-sample-time");
      const seedPositions = await positions();
      assert.equal(JSON.parse(seedPositions).length, 36);
      assert.equal(await sampledTime(), "0");
      assert.equal(await tracerGroup.locator("circle").count(), 0);
      await tracerToggle.check();
      assert.ok((await tracerGroup.locator("circle").count()) > 0);
      await page.locator("#flow-step").click();
      const moved = await positions();
      assert.notEqual(moved, seedPositions);
      assert.equal(await sampledTime(), "0.25");
      await tracerPause.click();
      await page.locator("#flow-step").click();
      assert.equal(await seconds(), 0.5);
      assert.equal(await positions(), moved);
      assert.equal(await sampledTime(), "0.25");
      await tracerPause.click();
      assert.equal(await positions(), moved);
      await page.locator("#flow-step").click();
      assert.equal(await seconds(), 0.75);
      assert.equal(await sampledTime(), "0.75");
      assert.notEqual(await positions(), moved);
      const beforeView = await positions();
      const beforeSpeed = await speed();
      await page.locator("#flow-plane").selectOption("xy");
      assert.equal(await positions(), beforeView);
      await page.locator("#flow-mode").selectOption("conduction");
      assert.equal(await tracerToggle.isDisabled(), true);
      assert.equal(await tracerGroup.locator("circle").count(), 0);
      await page.locator("#flow-mode").selectOption("temperature");
      assert.equal(await tracerToggle.isEnabled(), true);
      assert.equal(await positions(), beforeView);
      assert.equal(await seconds(), 0.75);
      assert.equal(await speed(), beforeSpeed);
      await tracerToggle.uncheck();
      assert.equal(await tracerGroup.locator("circle").count(), 0);
      await page.locator("#flow-step").click();
      assert.equal(await seconds(), 1);
      assert.notEqual(await positions(), beforeView);
      await tracerToggle.check();
      await tracerReset.click();
      assert.equal(await positions(), seedPositions);
      assert.equal(await sampledTime(), "1");
      assert.equal(await seconds(), 1);
      await page.locator("#flow-plane").selectOption("xz");
      for (let i = 0; i < 4; i++) await page.locator("#flow-step").click();
      assert.equal(await seconds(), 2);
      assert.notEqual(await positions(), seedPositions);
      await page.screenshot({
        path: "artifacts/convection-tracers-desktop.png",
        fullPage: true,
      });
      await page.setViewportSize({ width: 390, height: 844 });
      assert.equal(
        await page.evaluate(() => document.documentElement.scrollWidth <= window.innerWidth),
        true,
      );
      await page.screenshot({
        path: "artifacts/convection-tracers-mobile.png",
        fullPage: true,
      });
      await page.locator("#flow-case").selectOption("no-gravity");
      assert.equal(await positions(), seedPositions);
      await page.locator("#flow-step").click();
      assert.equal(await positions(), seedPositions);
      await page.locator("#flow-reset").click();
      assert.equal(await sampledTime(), "0");
      assert.equal(await seconds(), 0);
      assert.equal(await positions(), seedPositions);
      assert.deepEqual(errors, []);
    } finally {
      await browser?.close();
      if (server) await new Promise((resolve) => server.close(resolve));
    }
  },
);
