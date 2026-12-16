import { expect, test } from "@playwright/test";
import { openField } from "../helpers/paramsPanel";
import { openMetricsPanel, openParamsPanel } from "../helpers/panels";

test("Generate report now downloads a PDF immediately, with no end time required", async ({ page }) => {
  await page.addInitScript(() => localStorage.removeItem("milldynamics.panel"));
  await page.goto("/");
  await openMetricsPanel(page);
  // The Report section is a collapsed <details> by default.
  await page.locator("details.metrics-report > summary").click();

  const downloadPromise = page.waitForEvent("download");
  await page.getByRole("button", { name: "Generate report now" }).click();
  const download = await downloadPromise;

  expect(download.suggestedFilename()).toMatch(/^milldynamics-report-.*\.pdf$/);
});

test("a live parameter change restarts the report measurement; a time-scale-only change does not", async ({
  page,
}) => {
  await page.goto("/");
  await openParamsPanel(page);
  await openMetricsPanel(page);
  await page.locator("details.metrics-report > summary").click();
  await page.locator(".hud", { hasText: /rpm/ }).waitFor();
  await page.waitForTimeout(1500); // let sim time advance past 0

  const restartNote = page.locator(".metrics-report .metrics-note", { hasText: "Measurement restarted" });
  await expect(restartNote).toBeHidden();

  // Slurry viscosity is hot-appliable and changes the physics: the measurement restarts.
  const viscosity = await openField(page, "Viscosity (Pa·s)");
  await viscosity.fill("12.5");
  await page.getByRole("button", { name: /^Apply/ }).click();
  await expect(restartNote).toBeVisible();
  const first = await restartNote.textContent();
  const origin = Number(/t = ([\d.]+) s/.exec(first ?? "")?.[1]);
  expect(origin).toBeGreaterThan(0);
  await expect(page.locator(".metrics-report .metrics-note", { hasText: `from t = ${origin.toFixed(1)} s` })).toBeVisible();

  // Time scale only changes playback speed: no restart, the note keeps the earlier origin.
  await page.waitForTimeout(500);
  const timeScale = await openField(page, "Time scale");
  await timeScale.fill("0.5");
  await page.getByRole("button", { name: /^Apply/ }).click();
  await expect(page.locator(".params-status")).toHaveText("Applied");
  await page.waitForTimeout(300);
  await expect(restartNote).toHaveText(first ?? "");
});
