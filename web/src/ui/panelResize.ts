// Drag-to-resize splitters for the two side panels (params on the left, metrics on the right).
// Widths are applied as inline styles on the panel, persisted in localStorage, and re-clamped on
// window resize. Double-click (or Home) on a handle restores the CSS default width.

export const MIN_PANEL_WIDTH = 240;
export const MIN_SCENE_WIDTH = 320;
export const KEY_STEP = 16;
export const KEY_STEP_LARGE = 64;
export const PARAMS_WIDTH_KEY = "milldynamics.paramsPanelWidth";
export const METRICS_WIDTH_KEY = "milldynamics.metricsPanelWidth";
const STACKED_MAX_WIDTH = 800;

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

/**
 * Shrinks the two panel widths (0 = hidden) so the scene keeps `minScene` px, taking the excess from
 * each in proportion to how far it is above `minWidth`. Widths that already fit are returned as is.
 */
export function fitPanelWidths(
  params: number,
  metrics: number,
  viewportWidth: number,
  minScene: number = MIN_SCENE_WIDTH,
  minWidth: number = MIN_PANEL_WIDTH,
): { params: number; metrics: number } {
  const excess = params + metrics - Math.max(0, viewportWidth - minScene);
  const paramsRoom = Math.max(0, params - minWidth);
  const metricsRoom = Math.max(0, metrics - minWidth);
  const room = paramsRoom + metricsRoom;
  if (excess <= 0 || room <= 0) return { params, metrics };
  const k = Math.min(1, excess / room);
  return {
    params: paramsRoom > 0 ? Math.floor(params - paramsRoom * k) : params,
    metrics: metricsRoom > 0 ? Math.floor(metrics - metricsRoom * k) : metrics,
  };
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

interface Splitter {
  cfg: Config;
  panel: HTMLElement;
  handle: HTMLElement;
  /** The user's preferred width, or null for the CSS default. May exceed what currently fits. */
  stored: number | null;
}

/** Creates and wires both splitters. Call once after the DOM is ready. */
export function initPanelResizers(): void {
  const app = document.querySelector(".app");
  if (!app) return;
  const splitters: Splitter[] = [];

  const otherWidth = (s: Splitter): number =>
    visibleWidth(splitters.find((o) => o !== s)?.panel ?? null);

  const updateAria = (): void => {
    for (const s of splitters) {
      s.handle.setAttribute("aria-valuemin", String(MIN_PANEL_WIDTH));
      s.handle.setAttribute("aria-valuemax", String(maxPanelWidth(window.innerWidth, otherWidth(s))));
      s.handle.setAttribute("aria-valuenow", String(Math.round(visibleWidth(s.panel))));
    }
  };

  // Applies the preferred (or default) widths, shrunk as needed to leave room for the scene. The
  // preferences are kept, so growing the window again restores them.
  const layout = (): void => {
    // The stacked layout overrides panel widths in CSS (`width: auto !important`).
    if (window.matchMedia(`(max-width: ${STACKED_MAX_WIDTH}px)`).matches) return;
    for (const s of splitters) {
      if (s.stored === null) s.panel.style.removeProperty("width");
      else s.panel.style.width = `${Math.max(MIN_PANEL_WIDTH, s.stored)}px`;
    }
    const widthOf = (side: Side): number =>
      visibleWidth(splitters.find((s) => s.cfg.side === side)?.panel ?? null);
    const current = { params: widthOf("params"), metrics: widthOf("metrics") };
    const fitted = fitPanelWidths(current.params, current.metrics, window.innerWidth);
    for (const s of splitters) {
      if (fitted[s.cfg.side] < current[s.cfg.side]) s.panel.style.width = `${fitted[s.cfg.side]}px`;
    }
    updateAria();
  };

  for (const cfg of CONFIGS) {
    const panel = document.getElementById(cfg.panelId);
    if (!panel) continue;

    const handle = document.createElement("div");
    handle.className = "panel-resizer";
    handle.dataset.panel = cfg.side;
    handle.setAttribute("role", "separator");
    handle.setAttribute("aria-orientation", "vertical");
    handle.setAttribute("aria-label", cfg.label);
    handle.tabIndex = 0;
    if (cfg.side === "params") panel.after(handle);
    else panel.before(handle);

    const splitter: Splitter = { cfg, panel, handle, stored: loadWidth(cfg.storageKey) };
    splitters.push(splitter);

    // Sets the preference from a user action; the caller decides when to persist it.
    const apply = (w: number): void => {
      splitter.stored = clampPanelWidth(w, window.innerWidth, otherWidth(splitter));
      panel.style.width = `${splitter.stored}px`;
      updateAria();
    };

    const reset = (): void => {
      splitter.stored = null;
      saveWidth(cfg.storageKey, null);
      layout();
    };

    let dragging = false;
    let moved = false;
    handle.addEventListener("pointerdown", (e) => {
      if (e.button !== 0 && e.pointerType === "mouse") return;
      dragging = true;
      moved = false;
      handle.setPointerCapture(e.pointerId);
      handle.classList.add("is-active");
      document.body.classList.add("is-resizing-panels");
      e.preventDefault();
    });
    handle.addEventListener("pointermove", (e) => {
      if (!dragging) return;
      const rect = panel.getBoundingClientRect();
      moved = true;
      apply(cfg.side === "params" ? e.clientX - rect.left : rect.right - e.clientX);
    });
    const endDrag = (e: PointerEvent): void => {
      if (!dragging) return;
      dragging = false;
      if (handle.hasPointerCapture(e.pointerId)) handle.releasePointerCapture(e.pointerId);
      handle.classList.remove("is-active");
      document.body.classList.remove("is-resizing-panels");
      if (moved) saveWidth(cfg.storageKey, splitter.stored);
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
      apply((visibleWidth(panel) || splitter.stored || MIN_PANEL_WIDTH) + delta);
      saveWidth(cfg.storageKey, splitter.stored);
    });
  }

  layout();
  window.addEventListener("resize", layout);
  // Re-fit when a panel is opened or closed. Other body class changes (drag state) are ignored.
  const collapsedState = (): string =>
    CONFIGS.map((c) => document.body.classList.contains(c.collapsedClass)).join();
  let lastState = collapsedState();
  new MutationObserver(() => {
    const state = collapsedState();
    if (state === lastState) return;
    lastState = state;
    layout();
  }).observe(document.body, { attributes: true, attributeFilter: ["class"] });
}
