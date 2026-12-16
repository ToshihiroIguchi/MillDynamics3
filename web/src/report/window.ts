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
