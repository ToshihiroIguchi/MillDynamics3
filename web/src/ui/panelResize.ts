// Drag-to-resize splitters for the two side panels (params on the left, metrics on the right).
// Widths are applied as inline styles on the panel, persisted in localStorage, and re-clamped on
// window resize. Double-click (or Home) on a handle restores the CSS default width.

export const MIN_PANEL_WIDTH = 240;
export const MIN_SCENE_WIDTH = 320;
export const KEY_STEP = 16;
export const KEY_STEP_LARGE = 64;
export const PARAMS_WIDTH_KEY = "milldynamics.paramsPanelWidth";
export const METRICS_WIDTH_KEY = "milldynamics.metricsPanelWidth";

/** Largest allowed panel width: the scene keeps at least `minScene` px given the other panel. */
export function maxPanelWidth(
  viewportWidth: number,
  otherPanelWidth: number,
  minScene: number = MIN_SCENE_WIDTH,
  minWidth: number = MIN_PANEL_WIDTH,
): number {
  return Math.max(minWidth, viewportWidth - Math.max(0, otherPanelWidth) - minScene);
}

/** Clamps a desired panel width to [minWidth, maxPanelWidth]; non-finite input yields minWidth. */
export function clampPanelWidth(
  desired: number,
  viewportWidth: number,
  otherPanelWidth: number,
  minScene: number = MIN_SCENE_WIDTH,
  minWidth: number = MIN_PANEL_WIDTH,
): number {
  if (!Number.isFinite(desired)) return minWidth;
  const max = maxPanelWidth(viewportWidth, otherPanelWidth, minScene, minWidth);
  return Math.round(Math.min(max, Math.max(minWidth, desired)));
}

type Side = "params" | "metrics";

interface Config {
  side: Side;
  panelId: string;
  storageKey: string;
  label: string;
  collapsedClass: string;
}

const CONFIGS: Config[] = [
  {
    side: "params",
    panelId: "params-panel",
    storageKey: PARAMS_WIDTH_KEY,
    label: "Resize parameters panel",
    collapsedClass: "params-collapsed",
  },
  {
    side: "metrics",
    panelId: "metrics-panel",
    storageKey: METRICS_WIDTH_KEY,
    label: "Resize metrics panel",
    collapsedClass: "panel-collapsed",
  },
];

function loadWidth(key: string): number | null {
  try {
    const raw = localStorage.getItem(key);
    if (raw === null) return null;
    const n = Number(raw);
    return Number.isFinite(n) && n > 0 ? n : null;
  } catch {
    return null; // private browsing / storage disabled
  }
}

function saveWidth(key: string, width: number | null): void {
  try {
    if (width === null) localStorage.removeItem(key);
    else localStorage.setItem(key, String(width));
  } catch {
    // ignore: persistence is best-effort
  }
}

function visibleWidth(el: HTMLElement | null): number {
  if (!el || getComputedStyle(el).display === "none") return 0;
  return el.getBoundingClientRect().width;
}

/** Creates and wires both splitters. Call once after the DOM is ready. */
export function initPanelResizers(): void {
  const app = document.querySelector(".app");
  if (!app) return;
  const panels = {
    params: document.getElementById("params-panel"),
    metrics: document.getElementById("metrics-panel"),
  };

  for (const cfg of CONFIGS) {
    const panel = panels[cfg.side];
    if (!panel) continue;
    const other = panels[cfg.side === "params" ? "metrics" : "params"];

    const handle = document.createElement("div");
    handle.className = "panel-resizer";
    handle.dataset.panel = cfg.side;
    handle.setAttribute("role", "separator");
    handle.setAttribute("aria-orientation", "vertical");
    handle.setAttribute("aria-label", cfg.label);
    handle.tabIndex = 0;
    if (cfg.side === "params") panel.after(handle);
    else panel.before(handle);

    let stored = loadWidth(cfg.storageKey);

    const clamp = (w: number): number =>
      clampPanelWidth(w, window.innerWidth, visibleWidth(other));

    const updateAria = (): void => {
      const w = visibleWidth(panel);
      handle.setAttribute("aria-valuemin", String(MIN_PANEL_WIDTH));
      handle.setAttribute(
        "aria-valuemax",
        String(maxPanelWidth(window.innerWidth, visibleWidth(other))),
      );
      handle.setAttribute("aria-valuenow", String(Math.round(w)));
    };

    const apply = (w: number, persist: boolean): void => {
      const c = clamp(w);
      panel.style.width = `${c}px`;
      if (persist) {
        stored = c;
        saveWidth(cfg.storageKey, c);
      }
      updateAria();
    };

    const reset = (): void => {
      panel.style.removeProperty("width");
      stored = null;
      saveWidth(cfg.storageKey, null);
      updateAria();
    };

    // Re-clamp against the current viewport; the stored (preferred) width is kept so growing the
    // window again restores the user's choice.
    const reclamp = (): void => {
      if (stored === null) {
        updateAria();
        return;
      }
      apply(stored, false);
    };

    if (stored !== null) apply(stored, false);
    else updateAria();

    const currentWidth = (): number => visibleWidth(panel) || stored || MIN_PANEL_WIDTH;

    let dragging = false;
    handle.addEventListener("pointerdown", (e) => {
      if (e.button !== 0 && e.pointerType === "mouse") return;
      dragging = true;
      handle.setPointerCapture(e.pointerId);
      handle.classList.add("is-active");
      document.body.classList.add("is-resizing-panels");
      e.preventDefault();
    });
    handle.addEventListener("pointermove", (e) => {
      if (!dragging) return;
      const rect = panel.getBoundingClientRect();
      const w = cfg.side === "params" ? e.clientX - rect.left : rect.right - e.clientX;
      apply(w, true);
    });
    const endDrag = (e: PointerEvent): void => {
      if (!dragging) return;
      dragging = false;
      if (handle.hasPointerCapture(e.pointerId)) handle.releasePointerCapture(e.pointerId);
      handle.classList.remove("is-active");
      document.body.classList.remove("is-resizing-panels");
    };
    handle.addEventListener("pointerup", endDrag);
    handle.addEventListener("pointercancel", endDrag);

    handle.addEventListener("dblclick", reset);

    handle.addEventListener("keydown", (e) => {
      const step = e.shiftKey ? KEY_STEP_LARGE : KEY_STEP;
      // Moving the splitter right grows the left panel and shrinks the right one.
      const dir = e.key === "ArrowRight" ? 1 : e.key === "ArrowLeft" ? -1 : 0;
      if (dir === 0) {
        if (e.key === "Home") {
          e.preventDefault();
          reset();
        }
        return;
      }
      e.preventDefault();
      const delta = cfg.side === "params" ? dir * step : -dir * step;
      apply(currentWidth() + delta, true);
    });

    window.addEventListener("resize", reclamp);
    // Panels are toggled via body classes; refresh aria values (and clamp) when that happens.
    new MutationObserver(reclamp).observe(document.body, {
      attributes: true,
      attributeFilter: ["class"],
    });
  }
  // The stacked (<= 800px) layout is handled in CSS (`width: auto !important`, handles hidden).
}
