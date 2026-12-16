import { describe, expect, it } from "vitest";
import { clampPanelWidth, maxPanelWidth } from "../../src/ui/panelResize";

describe("panel resize clamp", () => {
  it("keeps the scene at least 320px wide given the other panel", () => {
    expect(maxPanelWidth(1600, 440)).toBe(840);
    expect(maxPanelWidth(1600, 0)).toBe(1280);
  });

  it("clamps to the minimum and maximum", () => {
    expect(clampPanelWidth(100, 1600, 440)).toBe(240);
    expect(clampPanelWidth(5000, 1600, 440)).toBe(840);
    expect(clampPanelWidth(600, 1600, 440)).toBe(600);
  });

  it("never returns less than the minimum on tiny viewports", () => {
    expect(maxPanelWidth(500, 440)).toBe(240);
    expect(clampPanelWidth(400, 500, 440)).toBe(240);
  });

  it("rounds and tolerates non-finite input", () => {
    expect(clampPanelWidth(400.6, 1600, 0)).toBe(401);
    expect(clampPanelWidth(Number.NaN, 1600, 0)).toBe(240);
  });
});
