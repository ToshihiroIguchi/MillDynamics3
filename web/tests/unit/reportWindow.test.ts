import { describe, expect, it } from "vitest";
import { describeReportWindow, windowSecondsFromRevs } from "../../src/report/window";

describe("windowSecondsFromRevs", () => {
  it("converts revolutions to seconds at the given rpm", () => {
    const w = windowSecondsFromRevs(4, 8, 100);
    expect(w.valid).toBe(true);
    expect(w.warmupS).toBeCloseTo(2.4, 12);
    expect(w.endS).toBeCloseTo(7.2, 12);
  });
  it("treats zero / non-finite measure as no end", () => {
    expect(windowSecondsFromRevs(4, 0, 60).endS).toBe(0);
    expect(windowSecondsFromRevs(4, Number.NaN, 60).endS).toBe(0);
    expect(windowSecondsFromRevs(4, 0, 60).warmupS).toBeCloseTo(4, 12);
  });
  it("clamps negative warm-up to zero", () => {
    const w = windowSecondsFromRevs(-3, 2, 30);
    expect(w.warmupS).toBe(0);
    expect(w.endS).toBeCloseTo(4, 12);
  });
  it("offsets warm-up and end by the origin", () => {
    const w = windowSecondsFromRevs(4, 8, 100, 10);
    expect(w.warmupS).toBeCloseTo(12.4, 12);
    expect(w.endS).toBeCloseTo(17.2, 12);
  });
  it("keeps no-end at 0 with an origin", () => {
    const w = windowSecondsFromRevs(4, 0, 60, 10);
    expect(w.warmupS).toBeCloseTo(14, 12);
    expect(w.endS).toBe(0);
  });
  it("defaults origin to 0 and ignores invalid origins", () => {
    expect(windowSecondsFromRevs(4, 8, 100, 0)).toEqual(windowSecondsFromRevs(4, 8, 100));
    expect(windowSecondsFromRevs(4, 8, 100, Number.NaN)).toEqual(windowSecondsFromRevs(4, 8, 100));
  });
  it("is unset without a positive rpm", () => {
    for (const rpm of [null, 0, -5, Number.NaN]) {
      expect(windowSecondsFromRevs(4, 8, rpm)).toEqual({ valid: false, warmupS: 0, endS: 0 });
    }
  });
});

describe("describeReportWindow", () => {
  it("counts warm-up and end from the start of the run when there was no restart", () => {
    const text = describeReportWindow(windowSecondsFromRevs(4, 8, 100), 0, 4, 8, 100);
    expect(text.setting).toBe("warm-up 4.0 rev (2.4 s), end 12.0 rev (7.2 s) at 100.0 rpm");
    expect(text.restartNote).toBeNull();
  });

  it("subtracts the origin and states the restart", () => {
    const text = describeReportWindow(windowSecondsFromRevs(4, 8, 100, 24.9), 24.9, 4, 8, 100);
    expect(text.setting).toBe("warm-up 4.0 rev (2.4 s), end 12.0 rev (7.2 s) at 100.0 rpm");
    expect(text.restartNote).toContain("restarted at t = 24.9 s");
  });
});
