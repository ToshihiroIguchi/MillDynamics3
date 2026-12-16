import { expect, test, type Page } from "@playwright/test";
import { openMetricsPanel, openParamsPanel } from "../helpers/panels";

test("speed badge dot and bar stay put while the badge text changes length", async ({ page }) => {
  await page.goto("/");
  await page.locator(".hud", { hasText: /rpm/ }).waitFor();

  // The badge is right-anchored; with the indicator box (dot/bar) last, a longer or shorter text may only
  // resize the text box leftwards (ui/hud.ts), never move the indicator.
  const spread = await page.evaluate(async () => {
    const badge = document.querySelector(".hud-speed-badge") as HTMLElement;
    const bar = badge.querySelector(".hud-speed-bar") as HTMLElement;
    const dot = badge.querySelector(".hud-speed-dot") as HTMLElement;
    const barLefts: number[] = [];
    const dotLefts: number[] = [];
    const t0 = performance.now();
    while (performance.now() - t0 < 3000) {
      barLefts.push(bar.getBoundingClientRect().left);
      dotLefts.push(dot.getBoundingClientRect().left);
      await new Promise((r) => requestAnimationFrame(r));
    }
    const range = (xs: number[]) => Math.max(...xs) - Math.min(...xs);
    return { bar: range(barLefts), dot: range(dotLefts) };
  });

  expect(spread.bar).toBeLessThan(0.5);
  expect(spread.dot).toBeLessThan(0.5);
});

// Longest realistic badge text; the badge's flex basis (styles.css) is sized for it.
const LONGEST_TEXT = "SLOW MOTION 0.05x -- 12250/245000 sub-steps/s";

async function boxes(page: Page) {
  const toolbar = (await page.locator(".toolbar").boundingBox())!;
  const badge = (await page.locator(".hud-speed-badge").boundingBox())!;
  return { toolbar, badge };
}

function intersects(a: { x: number; y: number; width: number; height: number }, b: typeof a): boolean {
  return a.x < b.x + b.width && b.x < a.x + a.width && a.y < b.y + b.height && b.y < a.y + a.height;
}

test("speed badge shares the toolbar row on a wide scene and never overlaps the toolbar on a narrow one", async ({
  page,
}) => {
  await page.setViewportSize({ width: 1600, height: 900 });
  await page.goto("/");
  await page.locator(".hud", { hasText: /rpm/ }).waitFor();

  // Wide scene (both panels collapsed): same row.
  let b = await boxes(page);
  expect(Math.abs(b.badge.y - b.toolbar.y)).toBeLessThan(1);
  expect(intersects(b.toolbar, b.badge)).toBe(false);

  // Both panels open and the metrics panel widened by ~200px: narrow scene, badge drops to a second row.
  await openParamsPanel(page);
  await openMetricsPanel(page);
  const handle = page.locator('.panel-resizer[data-panel="metrics"]');
  const hb = (await handle.boundingBox())!;
  const x = hb.x + hb.width / 2;
  const y = hb.y + hb.height / 2;
  await page.mouse.move(x, y);
  await page.mouse.down();
  await page.mouse.move(x - 100, y, { steps: 5 });
  await page.mouse.move(x - 200, y, { steps: 5 });
  await page.mouse.up();

  b = await boxes(page);
  expect(intersects(b.toolbar, b.badge)).toBe(false);
  expect(b.badge.y).toBeGreaterThanOrEqual(b.toolbar.y + b.toolbar.height);

  // Same with the longest text injected (the HUD rewrites the text periodically, so re-inject right before measuring).
  const withLongest = await page.evaluate((text) => {
    const t = document.querySelector(".hud-speed-text") as HTMLElement;
    t.textContent = text;
    const r = (sel: string) => document.querySelector(sel)!.getBoundingClientRect();
    const tb = r(".toolbar");
    const bd = r(".hud-speed-badge");
    return {
      overlap: tb.left < bd.right && bd.left < tb.right && tb.top < bd.bottom && bd.top < tb.bottom,
      badgeLeft: bd.left,
      sceneLeft: r(".scene-wrap").left,
    };
  }, LONGEST_TEXT);
  expect(withLongest.overlap).toBe(false);
  expect(withLongest.badgeLeft).toBeGreaterThanOrEqual(withLongest.sceneLeft);
});
