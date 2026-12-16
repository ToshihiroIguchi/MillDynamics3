# MillDynamics3

A browser-based simulator of a tumbling ball mill cross-section: grinding media (balls)
modeled as position-based (XPBD) rigid discs, and a viscous slurry modeled with Position Based Fluids (PBF),
coupled two-way with buoyancy, viscous drag, and Akinci-style cohesion/adhesion. The simulation core is written in Rust
and compiled to WebAssembly; the frontend is a framework-free Vite + TypeScript app rendering to Canvas 2D.
The app loads with the "Fast (default)" quality preset (id `realtime`: 300 balls, fluid resolution 25).
It is not real time: the preset's note records about 67 ms per frame natively (roughly 0.25x). Three other
presets (Balanced, Accuracy, Impact statistics) raise the fluid resolution and/or solver accuracy and are
slower still; none uses ball coarse-graining (Off by default) -- see
`docs/PARAMETERS.md`'s quality-preset table and `docs/PERF.md` for the measured trade-off each one makes.
The HUD always reports the actually-achieved speed, not just the setting, and a "SLOW MOTION" banner
appears unmissably whenever the achieved rate falls behind.

See [`docs/PLAN.md`](docs/PLAN.md) for the full design and milestone plan, and
[`CLAUDE.md`](CLAUDE.md) for project conventions.

## How it works (short version)

Each fixed sub-step (`dt = 1 / (60 * effective_substeps)`; 1/1440 s at the defaults, where the requested 8
sub-steps are auto-raised to 24 by `Params::effective_substeps`) advances the slurry and then the balls:

- **Slurry**: Position Based Fluids. Particles are predicted under gravity, then a density
  constraint is iterated to keep the fluid incompressible; Akinci cohesion/adhesion give surface
  tension and wetting; the drum wall imposes no-slip; viscosity (central-force form) is solved
  implicitly (conjugate gradient), with the ball no-slip boundary in the same solve, which is where the
  viscous drag on balls comes from (the separate Stokes drag term is disabled; only form drag remains).
- **Balls**: XPBD rigid discs. Positions are predicted, ball–ball and ball–wall overlaps are
  projected out, velocities are rebuilt from the position change, then Coulomb friction,
  restitution and rolling resistance are applied.
- **Coupling**: buoyancy and viscous drag are exchanged as equal and opposite impulses between
  fluid and balls, so energy and momentum go from one to the other consistently.
- **Outputs**: power, torque, impact-energy histograms and mixing come from the work done by the
  wall and the contact impulses of each sub-step.

[`docs/PHYSICS.md`](docs/PHYSICS.md) §0 gives the full overview. Its later sections give every
equation, constant and known limitation.
[`docs/TECHNOLOGY.md`](docs/TECHNOLOGY.md) is the self-contained technology overview: every model
with its equations and source locations, the software architecture, the verification status, what
is (and is not) innovative, and the literature references.

## Status

Functional simulator with DEM ball solver (position-based rigid discs, wall/lifter continuous collision
detection), PBF slurry solver with implicit Newtonian viscosity and Akinci-style cohesion/adhesion, two-way
ball–fluid coupling, free-surface rendering, a live metrics panel (power draw, mixing index, collision
energy histogram, CSV export), and a parameters panel with four quality presets. See `docs/PLAN.md`
milestones M0–M7 for roadmap. Most of M6's performance work has landed: WASM SIMD (`+simd128`),
`wasm-opt`, and neighbour-list/broad-phase reuse via a counting-sort CSR spatial grid (replacing a
`BTreeMap`), plus removing per-substep allocations from the PBF/coupling hot path (see the 2026-09-27
section of `docs/PERF.md` for the full before/after). The M7 solver speed-up has landed too. The
per-frame metrics/free-surface recomputation is throttled well below render rate, but with the
current 63 mm / 2 mm-ball / water defaults no preset is real time (the "Fast" preset is about 67 ms per
frame natively); Balanced/Accuracy are slower since PBF/coupling cost still scales with fluid
particle count at those tiers' higher resolution (see `docs/PERF.md`). Not done: a preconditioned
(Jacobi) viscosity solve and multi-rate/looser-tolerance options, both left as future, fidelity-
trading work rather than pure-speed wins.

## Live demo

https://toshihiroiguchi.github.io/MillDynamics3/

`main` auto-deploys to GitHub Pages via GitHub Actions (`.github/workflows/deploy.yml`) on every
push, gated on the same checks as `## Development` below.

## Performance

These are native `cargo bench` results (single-threaded, release, not WASM—WASM is typically slower).
The table below is kept as originally recorded, after Phase 3b (grinding instrumentation) and before
the 2026-09-27 M6 solver pass, in the original 1 m drum configuration -- absolute numbers vary a lot machine-to-machine (see that section's
own caveat), so it is not directly comparable to a fresh `cargo bench` run today; it is retained here
as the historical entry point into `docs/PERF.md`'s full dated history, which has the actual
before/after numbers for every change including M6's.

| Benchmark | Meaning | Time |
|---|---|---|
| `dem_step/500_balls` | One ball-solver sub-step at 500 balls | 0.55 ms |
| `dem_step/1000_balls` | One ball-solver sub-step at 1000 balls | 1.43 ms |
| `dem_step/2000_balls` | One ball-solver sub-step at 2000 balls | 2.55 ms |
| `drum_only_step` | One full sub-step (DEM + PBF + coupling) at the then-default params (historical, 1 m drum era) | 17.7 ms |

All masses, energies, and power values in the core are per metre of mill axial length (2D unit-depth convention).

## Prerequisites

- [Rust](https://www.rust-lang.org/tools/install) (stable) with the `wasm32-unknown-unknown` target
- [`wasm-pack`](https://rustwasm.github.io/wasm-pack/installer/)
- [Node.js](https://nodejs.org/) 20+ and npm

```sh
rustup target add wasm32-unknown-unknown
cargo install wasm-pack
```

## Build & run

```sh
# Build the WASM core (release)
./scripts/build-wasm.sh      # or .ps1 on Windows

# Run the web app
cd web
npm install
npm run dev
```

## Development

```sh
# Rust: format, lint, test, benchmark
cargo fmt
cargo clippy --all-targets -- -D warnings
cargo test -p mill-core
cargo bench -p mill-core

# Web: lint, unit tests, e2e tests
cd web
npm run lint
npm run test
npm run e2e  # requires scripts/build-wasm.sh (or .ps1 on Windows) to have been run first
```

## Notes

- The simulation is a 2D cross-section of the mill (perpendicular to the rotation axis), not a full
  3D model. Results are qualitative, not a quantitative replacement for a 3D DEM/CFD study.
- Default drum wall is smooth (no lifters); lifters can be enabled and configured in the persistent left-hand
  parameters panel.

## Run with Python only (no Rust / Node.js)

The WASM core and web UI are built by CI and published on the rolling `python-latest` release.

```
pip install https://github.com/ToshihiroIguchi/MillDynamics3/releases/download/python-latest/milldynamics-0.1.0-py3-none-any.whl
milldynamics                   # or: python -m milldynamics
```

Alternative, from a clone (nothing to install; the bundle is downloaded on first run):

```
python run.py
```

Options: `--port N` (default 8765; falls back to a free port if busy), `--no-browser`. Only the
standard library is used.

Updating: `python-latest` is rebuilt on every push to `main`, but neither route picks it up on its
own. The wheel keeps the same version number, so a plain `pip install <url>` reports "already
satisfied"; reinstall with
`pip install --force-reinstall --no-cache-dir <wheel url above>`. With `run.py`, the bundle is only
downloaded when `python/milldynamics/static/` is missing; delete that folder to fetch the latest one. Maintainers can build the bundle locally (needs Rust + Node.js) with
`python scripts/bundle_python.py`.
