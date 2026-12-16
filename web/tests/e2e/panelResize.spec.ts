import { expect, test } from "@playwright/test";
import { openMetricsPanel, openParamsPanel } from "../helpers/panels";

test("params panel splitter resizes by drag and resets on double-click", async ({ page }) => {
  await page.addInitScript(() => localStorage.removeItem("milldynamics.paramsPanelWidth"));
  await page.goto("/");
  await openParamsPanel(page);
  const panel = page.locator("#params-panel");
  const handle = page.locator('.panel-resizer[data-panel="params"]');
  await expect(handle).toBeVisible();

  const before = (await panel.boundingBox())!.width;
  expect(Math.round(before)).toBe(520);

  const box = (await handle.boundingBox())!;
  const x = box.x + box.width / 2;
  const y = box.y + box.height / 2;
  await page.mouse.move(x, y);
  await page.mouse.down();
  await page.mouse.move(x + 50, y, { steps: 5 });
  await page.mouse.move(x + 100, y, { steps: 5 });
  await page.mouse.up();

  const after = (await panel.boundingBox())!.width;
  expect(Math.abs(after - before - 100)).toBeLessThan(6);

  const saved = await page.evaluate(() => localStorage.getItem("milldynamics.paramsPanelWidth"));
  expect(Math.abs(Number(saved) - after)).toBeLessThan(2);

  await handle.focus();
  await page.keyboard.press("ArrowLeft");
  const keyed = (await panel.boundingBox())!.width;
  expect(Math.abs(after - keyed - 16)).toBeLessThan(2);

  await handle.dblclick();
  const reset = (await panel.boundingBox())!.width;
  expect(Math.round(reset)).toBe(520);
});

test("default panel widths shrink so the scene stays usable on a small viewport", async ({ page }) => {
  await page.setViewportSize({ width: 1100, height: 800 });
  await page.goto("/");
  await openParamsPanel(page);
  await openMetricsPanel(page);
  await expect.poll(async () => (await page.locator(".scene-wrap").boundingBox())!.width).toBeGreaterThanOrEqual(319);

  // Growing the window brings the default widths back.
  await page.setViewportSize({ width: 1600, height: 900 });
  await expect.poll(async () => Math.round((await page.locator("#params-panel").boundingBox())!.width)).toBe(520);
  await expect.poll(async () => Math.round((await page.locator("#metrics-panel").boundingBox())!.width)).toBe(440);
});
