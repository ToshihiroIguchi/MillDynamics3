// Pure conversion of the report-window inputs (revolutions) to the aggregator's seconds.

export interface ReportWindowSeconds {
  /** False when the drum speed is unknown or not positive: the window is then unset. */
  valid: boolean;
  warmupS: number;
  /** Absolute sim time at which the window ends; 0 = no end. */
  endS: number;
}

/**
 * Converts warm-up and measurement lengths in drum revolutions to absolute sim seconds at `rpm`.
 * The window is [warmup, warmup + measure]. Non-finite / non-positive `measureRev` means no end
 * (`endS` 0); negative or non-finite `warmupRev` counts as 0. With `rpm` null/NaN/<= 0 the window
 * is unset (warm-up 0, no end, `valid` false). `originS` (default 0) is the sim time at which
 * the measurement started (a restart after a hot parameter change): it offsets both `warmupS` and
 * a non-zero `endS`, so the window is [origin + warmup, origin + warmup + measure].
 */
export function windowSecondsFromRevs(
  warmupRev: number,
  measureRev: number,
  rpm: number | null,
  originS = 0,
): ReportWindowSeconds {
  if (rpm === null || !Number.isFinite(rpm) || rpm <= 0) return { valid: false, warmupS: 0, endS: 0 };
  const warm = Number.isFinite(warmupRev) && warmupRev > 0 ? warmupRev : 0;
  const meas = Number.isFinite(measureRev) && measureRev > 0 ? measureRev : 0;
  const secPerRev = 60 / rpm;
  const origin = Number.isFinite(originS) && originS > 0 ? originS : 0;
  return { valid: true, warmupS: origin + warm * secPerRev, endS: meas > 0 ? origin + (warm + meas) * secPerRev : 0 };
}

export interface ReportWindowText {
  /** Window settings as durations counted from the measurement origin. */
  setting: string;
  /** Sentence stating that the measurement was restarted mid-run, or null if it covers the run from t = 0. */
  restartNote: string | null;
}

/**
 * Describes the report window for the PDF. `warmupS`/`endS` are absolute sim times (as produced by
 * `windowSecondsFromRevs`), so `originS` is subtracted to get the warm-up and end durations.
 */
export function describeReportWindow(
  window: { warmupS: number; endS: number },
  originS = 0,
  warmupRev?: number,
  measureRev?: number,
  rpm?: number | null,
): ReportWindowText {
  const origin = Number.isFinite(originS) && originS > 0 ? originS : 0;
  const warmupS = Math.max(0, window.warmupS - origin);
  const endText = window.endS > 0 ? `${(window.endS - origin).toFixed(1)} s` : "none";
  const revsKnown =
    warmupRev !== undefined &&
    measureRev !== undefined &&
    Number.isFinite(warmupRev) &&
    Number.isFinite(measureRev) &&
    rpm !== undefined &&
    rpm !== null &&
    rpm > 0;
  const setting = revsKnown
    ? `warm-up ${warmupRev.toFixed(1)} rev (${warmupS.toFixed(1)} s), end ` +
      (window.endS > 0 ? `${(warmupRev + measureRev).toFixed(1)} rev (${endText})` : "none") +
      ` at ${rpm.toFixed(1)} rpm`
    : `warm-up ${warmupS.toFixed(1)} s, end ${endText}`;
  const restartNote =
    origin > 0
      ? `Measurement restarted at t = ${origin.toFixed(1)} s (parameters changed while running); ` +
        "warm-up and end are counted from there."
      : null;
  return { setting, restartNote };
}
