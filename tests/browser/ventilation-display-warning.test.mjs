import test from "node:test";
import assert from "node:assert/strict";
import { chromium } from "playwright-core";
import { staticServer } from "../../scripts/server.mjs";

test("changing only the view does not dismiss a rejected ventilation setup", async () => {
  const server = staticServer();
  await new Promise((resolve) => server.listen(0, "127.0.0.1", resolve));
  let browser;
  try {
    browser = await chromium.launch({
      executablePath: process.env.PLAYWRIGHT_CHROMIUM_EXECUTABLE || undefined,
    });
    const page = await browser.newPage({ viewport: { width: 390, height: 844 } });
    const errors = [];
    page.on("pageerror", (error) => errors.push(String(error)));
    await page.goto(`http://127.0.0.1:${server.address().port}/thermoFlow/ventilation.html`);
    const error = page.locator("#open-error");
    const clock = () => page.locator("#open-clock").getAttribute("data-seconds");
    const samples = () => page.locator("#open-history-path").getAttribute("data-samples");
    const mode = page.locator("#open-mode");
    const plane = page.locator("#open-plane");
    const scale = page.locator("#open-scale");
    const canvas = page.locator("#open-canvas");
    const signature = () =>
      canvas.evaluate((field) => ({
        image: field.toDataURL(),
        ledger: [
          ...document.querySelectorAll("#open-in,#open-out,#open-net,#open-heat,#open-gross"),
        ].map((item) => item.textContent),
        history: document.querySelector("#open-history-path").getAttribute("d"),
      }));
    await page.locator("#open-step").click();
    assert.equal(await clock(), "0.125");
    assert.equal(await samples(), "2");
    const accepted = await signature();
    await page.locator("#open-inside").fill("45");
    await page.locator("#open-apply").click();
    assert.equal(await error.isVisible(), true);
    const warning = await error.textContent();
    await scale.selectOption("auto");
    assert.equal(await error.isVisible(), true, "changing display scale is not a valid new setup");
    await plane.selectOption("xy");
    await mode.selectOption("pressure");
    await canvas.click({ position: { x: 1, y: 1 } });
    assert.equal(await error.isVisible(), true);
    assert.equal(await error.textContent(), warning);
    assert.equal(await clock(), "0.125");
    assert.equal(await samples(), "2");
    await mode.selectOption("temperature");
    await plane.selectOption("xz");
    await scale.selectOption("fixed");
    const restored = await signature();
    assert.deepEqual(restored.ledger, accepted.ledger);
    assert.equal(restored.history, accepted.history);
    await page.locator("#open-reset").click();
    assert.equal(await error.isVisible(), false);
    assert.equal(await clock(), "0");
    assert.equal(await samples(), "1");
    assert.deepEqual(errors, []);
  } finally {
    if (browser) await browser.close();
    await new Promise((resolve) => server.close(resolve));
  }
});
