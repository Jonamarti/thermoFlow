import test from "node:test";
import assert from "node:assert/strict";
import { mkdir } from "node:fs/promises";
import { chromium } from "playwright-core";
import { staticServer } from "../../scripts/server.mjs";

test("published base path: scene, temperatures, clock and mobile", { timeout: 90000 }, async () => {
  const external = process.env.BASE_URL;
  const server = external ? null : staticServer();
  if (server) await new Promise(resolve=>server.listen(0,"127.0.0.1",resolve));
  let browser;
  try {
    browser = await chromium.launch({args:["--enable-webgl","--use-angle=swiftshader","--enable-unsafe-swiftshader"]});
    const page = await browser.newPage({viewport:{width:1280,height:850}});
    const errors = [];
    page.on("pageerror",error=>errors.push(String(error)));
    const url = external || "http://127.0.0.1:" + server.address().port + "/thermoFlow/";
    await page.goto(url,{waitUntil:"networkidle"});
    await page.locator('#scene[data-status="ready"] canvas').waitFor({timeout:30000});
    assert.equal(await page.locator("#inside").textContent(),"20,0 °C");
    await page.locator("#step").click();
    await page.locator("#outside-input").focus();
    await page.keyboard.press("Home");
    assert.equal(await page.locator("#outside").textContent(),"-30,0 °C");
    assert.equal(await page.locator("#inside").textContent(),"20,0 °C");
    assert.equal(await page.locator("#clock").getAttribute("data-seconds"),"60");
    await page.locator("#run").click();
    await page.waitForFunction(()=>Number(document.querySelector("#clock").dataset.seconds)>60.1);
    await page.locator("#run").click();
    const paused = await page.locator("#clock").getAttribute("data-seconds");
    await page.waitForTimeout(250);
    assert.equal(await page.locator("#clock").getAttribute("data-seconds"),paused);
    await page.locator("#initial-input").fill("24");
    await page.locator("#reset").click();
    assert.equal(await page.locator("#inside").textContent(),"24,0 °C");
    assert.equal(await page.locator("#outside").textContent(),"-30,0 °C");
    assert.equal(await page.locator("#clock").getAttribute("data-seconds"),"0");
    assert.equal(await page.locator("#energy").textContent(),"0 J");
    await page.locator("#camera-reset").click();
    await mkdir("artifacts",{recursive:true});
    await page.screenshot({path:"artifacts/sealed-room-desktop.png",fullPage:true});
    await page.setViewportSize({width:390,height:844});
    await page.locator("#scene canvas").waitFor();
    assert.equal(await page.evaluate(()=>document.documentElement.scrollWidth <= window.innerWidth),true);
    await page.screenshot({path:"artifacts/sealed-room-mobile.png",fullPage:true});
    assert.deepEqual(errors,[]);
  } finally {
    await browser?.close();
    if (server) await new Promise(resolve=>server.close(resolve));
  }
});
