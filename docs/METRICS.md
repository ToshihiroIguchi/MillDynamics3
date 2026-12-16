# Reading the metrics panel

A guide to what each number in the live metrics panel (`web/src/ui/metricsPanel.ts`, driven by
`web/src/metrics/specs.ts`) actually measures, what a healthy reading looks like at this project's
current defaults, and — the point of this document — which readings are *expected* to look
alarming to someone unfamiliar with this project's specific solver choices, and why. It exists
because an external review of a browser session misread several of these numbers as evidence of
broken physics; each misread is called out explicitly below with the corrected reading, so the next
reviewer doesn't repeat the same diagnosis. See `docs/PHYSICS.md` for the underlying algorithms and
exact formulas this document summarises in plain terms.

The current shipped defaults are a 63 mm drum at 100 rpm (~59% Nc), 2 mm balls, no lifters, media
fill 0.30, slurry fill 0.35 / viscosity 0.001 Pa·s (water) / wettability 0.6. Most "measured at
defaults" figures below were taken earlier, in the **legacy configuration** (drum 1 m, 30 rpm / 71% Nc,
no lifters unless noted, media fill 0.30, slurry fill 0.15 / viscosity 50 Pa·s / wettability 0.6), after
the initial settling transient (roughly `t > 15` s of simulated time). Figures dated 2026-09-30 or
later that name the 63 mm drum were measured in the current configuration. Read the legacy numbers as
order-of-magnitude guidance, not as targets for the current defaults.

---

## Panel layout: key results vs. details

The panel (`web/src/ui/metricsPanel.ts`) opens on a small, fixed **Key results** block, followed by
the groups below as collapsible `<details>` (all closed by default). The block exists because
the full metric table is ~30 rows, most of which either duplicate the HUD/params panel or matter
only as an alarm, not as a number worth reading continuously -- see `web/src/metrics/specs.ts`'s
`KEY_METRIC_IDS` for the authoritative list. Seven rows, in display order, each answering a
question a user is actually asking of the run:

| Row | Question it answers |
|---|---|
| **Power draw** | How much power does this mill draw? The primary engineering output. |
| **Dissipated power** | How much of that is actually spent in media contacts -- and does it track Power draw (the dry-steady-state energy-balance check above)? |
| **Toe angle** / **Shoulder angle** | What motion regime is the charge in (cascading/cataracting/centrifuging)? |
| **Total kinetic energy** | Has the run settled past the initial transient yet -- the gate every "measured at defaults" figure on this page assumes? |
| **Mixing index** | Is the slurry actually being mixed? Hidden when slurry is disabled. |
| **Solver health** | Can the numbers above be trusted right now? Rolls up the four warn-thresholded diagnostics below (Max ball overlap, Substep displacement, Max/mean compression error, Coupling clamp hits) into `OK` or a named list; click it to open whichever collapsed group holds the offending row. |

Two deliberate omissions, both discussed at length above:

- **Collision rate and the impact energy distribution** are *not* promoted, even though in general
  DEM-mill work the impact-energy spectrum is arguably the grinding KPI, because both are hidden by
  design whenever coarse-graining is active (`k > 1`, see *True ball count, Simulated balls,
  Coarse-graining (k), Effective diameter* above) -- a config change away for anyone who lowers
  `media.ball_diameter_m` or raises `media.fill_fraction`/`mill.diameter_m` far enough to push
  `N_true` back above `simulation.max_balls`. (The *shipped* default itself needs no
  coarse-graining, `k = 1` -- `media.ball_diameter_m` was set to a 2 mm ball in a 63 mm bench
  drum so `N_true` (~244) stays under every quality preset's `max_balls`; see
  `docs/PARAMETERS.md`.) A key row that can silently read empty depending on unrelated config would
  be worse than leaving it in the Grinding group, whose summary carries a `k = …` chip so the fact
  stays visible without opening it.
- **Density spread, max/mean** stays inside Slurry, deliberately below the convergence number that
  actually tracks failure (*Max/mean compression error*, folded into Solver health) -- see that
  section above for why this is the single most commonly misread pair on this panel.

---

## Grinding group

### Power draw (W/m), Torque (N·m/m)

The mill's instantaneous mechanical power/torque draw: the drum wall's work against the ball
charge (friction, plus a lifter face's normal-force work if `lifters.count > 0`) **and** the
slurry's own viscous drag on the wall, if slurry is enabled (`docs/PHYSICS.md` §8). **Healthy
range**: a few hundred to a few thousand W/m depending on fill/speed/lifters; zero (or near it) if
centrifuging (see `docs/PHYSICS.md` §8, `centrifuging_draws_less_power_than_cascading`). With
slurry enabled, expect a noticeably higher reading than a dry run at the same speed/fill — that
extra draw is the wall dragging the slurry, not a defect.

### Dissipated power (W/m)

Net mechanical energy the DEM contact solve removes from the ball population, per second — friction,
restitution `e < 1`, and rolling resistance combined, minus (via `wall_work_j`, see
`docs/PHYSICS.md` §4.2) whatever the wall's own motor supplied that sub-step. **This should always
read positive** (up to floating-point slack) and of the same rough order as *Power draw* in a dry
(no-slurry) steady state, since energy in ≈ energy out once the charge's own kinetic + potential
energy stops trending up or down. **A previous version of this metric could read hundreds of watts
negative** on an entirely ordinary cascading run — not a thermodynamics violation, but a metric
definition bug (it omitted the wall's own energy input, and omitted rotational KE and gravitational
PE from the energy balance). Fixed; see `docs/PHYSICS.md` §4.2's `dissipated_energy_j` description
and the regression tests
`dem::tests::dissipated_energy_is_never_materially_negative_while_cascading` /
`tests::dissipated_power_approaches_power_draw_in_a_settled_dry_charge`.

**With slurry enabled, expect `Dissipated power < Power draw`** — this metric is purely DEM-side and
does not include the fluid's own viscous dissipation of the balls' kinetic energy (a real,
separate energy sink; see `docs/PHYSICS.md` §9). Measured in the legacy 1 m / 50 Pa·s configuration: Power draw ~3300-3700 W/m,
Dissipated power ~4000-4100 W/m (slurry coupling impulses are folded into the DEM predict step, so
this particular reading can occasionally exceed Power draw too — both are within the same order of
magnitude, which is the property that matters).

---

## Media group

### Max ball overlap (of radius)

Largest ball-ball penetration depth as a fraction of the ball **radius**, not diameter —
`(2r - dist) / r`. Two ball centres exactly coincident would read `200%`; a half-diameter overlap
reads `100%`, not `50%`. This is XPBD (zero-compliance position-based), not a spring-dashpot DEM —
overlap here is a converged-solver-quality/contact-accuracy indicator, not a stability indicator
(the solver is unconditionally stable at any overlap; see `docs/PHYSICS.md` §4). **Measured in
the legacy 1 m / 50 Pa·s configuration: roughly 20-45%** (of radius) at `dem_iterations = 2`, the current default — a packed,
actively-cascading charge does not fully converge its contact network in only 2 Gauss-Seidel
passes per sub-step. This is a real, known trade-off (`dem_iterations` was halved, from 4 to 2,
when `substeps` was doubled, to keep DEM cost roughly flat while improving the tunnelling-risk
ratio below) — raising `dem_iterations` back up reduces this at a real-time performance cost. The
2026-09-27 M6 solver pass (`docs/PERF.md`) mostly bought back headroom on the PBF/coupling side, not
the isolated DEM broad-phase specifically (its own `dem_step` micro-benchmark measured a small
regression there, investigated and accepted -- see that section); left as-is. A companion **Max ball-wall overlap (of
radius)** reads much smaller with no lifters (~1-2%) but **~31-33% with `lifters.count = 8`** — see
`docs/PHYSICS.md` §9 for that specific, separately-noted finding.

### True ball count, Simulated balls, Coarse-graining (k), Effective diameter

`docs/PHYSICS.md` §3's mass-preserving substitution: when the true physical ball count exceeds
`simulation.max_balls`, the solver simulates `Simulated balls` fewer, larger discs (`Effective
diameter`, scaled by `k`) instead. `k = 1` means coarse-graining is inactive. **Coarse-graining is Off by default**
(`simulation.coarse_graining_mode = "off"`; it must be chosen explicitly as Auto or Manual because it does not preserve
per-impact statistics or kinetic energy, `docs/VERIFICATION.md`). **The shipped
default needs no coarse-graining either** (`k = 1.0` at a 63 mm drum / 2 mm balls, `N_true` ~244, under every quality
preset's `max_balls`, including the smallest, 300) -- the default drum/ball sizes were chosen for
exactly this reason. Coarse-graining is still very much a live path, though: dropping to a smaller ball
diameter, or raising `media.fill_fraction`/`mill.diameter_m` enough to push `N_true` back above
`max_balls`, re-triggers it (e.g. 10 mm balls at these same defaults give `N_true ≈ 2460`, `k ≈
2.0` at `max_balls = 600`).

**Collision rate and the impact energy distribution chart are hidden whenever `k > 1`**, with a
banner explaining why: both are derived from *simulated* impacts, whose count scales as `1/k^2` and
whose energy scales as `k^2` relative to the true (uncoarsened) population, since a coarse-grained
ball's mass is `k^2` times a true ball's (`docs/PHYSICS.md` §9). Every other metric on this panel
(power draw, torque, total kinetic energy, toe/shoulder, overlap fractions) is unaffected, since
total charge mass is preserved regardless of `k`. Because coarse-graining is only active when chosen explicitly, the banner says so; set
Numerical accuracy -> Coarse-graining = Off to disable it and see genuine per-impact statistics.

---

## Units and the 2D-to-3D basis

The simulation is a 2D cross-section, so every number sits on one of three bases. The PDF report, the
live-metrics CSV and the repeat-run exports state this, and the report table tags each row
(`/m`, `int`, `slab`).

| Tier | Basis tag | Examples | How to use |
|---|---|---|---|
| 1. Extensive, per unit depth | `/m` | power draw (W/m), torque (N·m/m), kinetic energy (J/m), dissipated power, collision rate (1/s/m) | The raw 2D output, no 3D assumption. Report for reproducibility and verification. Do **not** multiply by a real drum length `L`: the 2D disc packing (0.82) against a 3D bed (about 0.6) alone overstates the charge mass by about 1.37x, and there are no end walls or axial flow. |
| 2. Intensive / dimensionless | `int` | %Nc, toe/shoulder angles, impacts per ball per second, `SE/(m g d)`, stress intensity, specific power (W/kg), cumulative specific energy (J/kg), mixing index | Needs no length. These carry the headline results. |
| 3. Per-ball absolute | `slab` | wall power per ball (W/ball), effective power per ball, cumulative effective energy per ball (J/ball) | Depend on the one-ball-thick-slab assumption below. Show the assumption with the value. |

**Implied 3D solid fraction.** A slab of thickness `d` (one ball diameter) holding the 2D disc packing
`phi_2D` has, per ball, a volume `d * (pi d^2 / 4) / phi_2D`, while the ball volume is `pi d^3 / 6`.
The ratio is the implied 3D solid fraction `phi_3D = (2/3) * phi_2D`: 0.547 at the default
`packing_fraction_2d = 0.82`, close to a real loose ball bed (about 0.6). Equivalently, specific power
is `P_2D / (rho * J * A_drum * phi_3D)`.

**Ratios are independent of the depth basis.** At fixed `packing_fraction_2d`, any other depth or mass
basis changes W/kg and W/ball by a constant factor, so every `x ref` ratio between conditions is the
same. Impact-derived quantities (SE, impacts per ball, effective power per ball) never use depth at
all. Compare conditions through ratios and tier-2 values rather than through absolute per-ball
numbers.

## Grinding proxy (3D) group

Grinding itself is not simulated. This group reports the quantities that mechanistic grinding models
are driven by, computed from the impacts the ball solver records in the **main** simulation and
converted to 3D (`crates/mill-core/src/stress.rs`, `Metrics.stress`). It uses the same run, the same
numerical settings and the same report window as everything else on the panel.

**Definitions.**

- **SE (stress energy)** is the relative kinetic energy of one impact, `0.5 * m_red * v^2`, with the
  mass of the *3D sphere* each disc stands for (`m = rho * 4/3 * pi * r^3`), not the 2D unit-depth
  disc mass (which overstates SE by a ball-size-dependent factor, about 750x for a 2 mm ball).
  Ball-ball uses the reduced mass `m/2`, ball-wall `m`.
- **Scaled** means divided by `m*g*d` (`d` the ball diameter), so conditions of different size can be
  compared.
- **Drop vs shear.** An impact is drop type when its normal approach speed is at least its tangential
  slip speed, shear type otherwise; ball-ball and ball-wall are kept apart (four classes). They scale
  differently with drum and ball size.
- **Per-ball powers** use a one-ball-thick slab (depth = ball diameter): the 2D per-metre-depth power
  times `d`, divided by the ball count. This is equivalent to an implied 3D solid fraction
  `phi_3D = (2/3) * packing_fraction_2d` (see "Units and the 2D-to-3D basis" above); only the
  wall-power-derived per-ball values depend on it, impact-derived quantities never use depth.

**Rows.** Specific power (W/kg, wall power per ball over the 3D ball mass); wall power per ball (W);
impacts per ball per second (total and the four classes); mean `SE/(m g d)` for drop and shear
impacts; stress intensity (mean scaled SE over all impacts); effective power per ball for each
threshold (power carried by impacts whose scaled SE exceeds `0.03, 0.1, 0.3, 1, 3, 10`; the labels
come from `thresholds_scaled`); cumulative specific energy (J/kg); cumulative effective energy per
ball for each threshold. Specific power and stress intensity have sparklines; all rows are in the CSV.

**How to read it.** The values are for **relative comparison only**: absolute numbers carry the
2D-model bias. Use **Set reference** on a baseline run (it stores the current report-window mean of
each non-cumulative row together with the params and numerical settings), change a condition, and
read the `x ref` column: current value / reference, two significant digits, with the reference value
in the tooltip. If sub-steps, ball solver iterations or the coarse-graining factor differ from the
reference run, a warning appears next to the ratios, because those change impact statistics by
several percent. The reference is kept in `localStorage` (the feature works without it, just not
across reloads); **Clear reference** removes it. The cumulative rows have no ratio (they grow with
time); the time two conditions need to reach the same cumulative effective energy is the
relative-grinding-time proxy.

**Hidden when `k > 1`.** Like Collision rate, these rows are hidden whenever coarse-graining is
active, with a banner explaining why: the simulated ball is not the real ball, so impact energies and
rates are not meaningful. The group stays visible so the banner can be read.

**Impact histogram.** The chart in the Grinding group (and the PDF report's spectrum) now shows the
same 3D stress energy: 28 log-spaced bins (4 per decade, 29 edges) of SE in joules using the 3D ball
mass; the y axis is impacts per second of the whole simulated population; the orange line is the
energy-weighted cumulative fraction. Bin edges are in joules and do not land on powers of ten, so the
x axis is labelled once per decade starting from the first edge.

---

## Report window (revolutions)

The PDF report averages samples over a window set in **drum revolutions**, converted to seconds with
the current rpm (`web/src/report/window.ts`; recomputed when the speed changes): *Warm-up (rev)*,
default 4, then *Measure (rev)*, default 8, so the window ends at `(warm-up + measure) * 60 / rpm`
(12 rev = 7.2 s at the default 100 rpm). Measure = 0 or empty disables the end.

**Hot-applied parameter changes.** Changing parameters while the simulation runs (without a reset)
restarts the *measurement*, not the simulation: the report aggregator and the
report window start fresh from the sim time at which the worker applied the change (`origin`), so the
window becomes `[origin + warm-up, origin + warm-up + measure]` and a report never mixes two regimes.
A change of only `simulation.time_scale` (playback speed) does not restart it. A full reset uses origin 0.
The sparkline/CSV history is kept, and the PDF states the restart time and counts its warm-up and end
from it.

**Why revolutions.** The charge needs at least ~4 revolutions to reach its steady state (the same
default and 5 %/rev drift criterion as the Batch section below), and the motion repeats per revolution,
so the window should span whole revolutions (4-8). A fixed number of seconds would give far fewer
revolutions at low rpm. The 4 / 8 defaults are conventions, not measured for every setup; use the Batch
drift readout to check a given case.

**Snapshot.** The mill picture in the PDF is captured once, when the window completes, so it matches the
report end time rather than whenever the button is pressed. A report generated before the end uses the
live frame.

## Repeat runs (seeds)

Located at the bottom of the Grinding proxy (3D) group (`web/src/ui/batchSection.ts`, pure logic in
`web/src/batch/`). It answers "how much of a difference between two conditions is just chaos?".

**What it runs.** The *same* `Simulation` with the *same* applied parameters as the main screen
(slurry, sub-steps and iterations exactly as shown; only the seed is replaced), headless, in a
dedicated Web Worker (`stressRunJson`, `crates/mill-core/src/batch.rs`), one seed per call. Nothing is
computed by a different model. The seeds are the literal numbers 1..N, never offset by the main
simulation's seed. The parameters used are the **applied** ones, not unapplied edits in the left
panel; a one-line summary ("63 mm drum, 2 mm balls, 100 rpm, sub-steps 32, iterations 12, slurry
on") shows what will be used. With slurry on the run is slow; a rough duration is estimated from the
sub-step rate the main screen is currently achieving (unknown while it is paused). Cancel terminates
the worker. Wasm errors are shown in the section, never swallowed.

**Inputs.** Seeds (default 3), warm-up revolutions (default 4), measured revolutions (default 4,
integer >= 1). The run is refused, with the reason shown, when the live coarse-graining factor is
above 1 (the statistics are meaningless) or the drum speed is 0.

**Why seeds.** The charge is chaotic: one run is one sample, and the spread between seeds is the
statistical error of every row. **Why whole revolutions.** The motion repeats per revolution, so a
partial revolution biases a mean. The warm-up must be long enough for the charge to reach its steady
state; the section reports the wall-power drift per revolution (mean over seeds) and warns above
5 %/rev.

**Table.** Per proxy row: mean over seeds +- standard error of the mean (sample standard deviation
with n-1, over sqrt(n)), the relative standard error, and, when a reference exists, the ratio batch
mean / reference with its propagated relative error `sqrt(re_batch^2 + re_ref^2)`. The reference is
treated as exact unless it was itself stored from a batch (then both errors are propagated). Ratios
whose relative error exceeds 10 % are marked `!`: do not read them. The `window_*` rows are exact
window means computed from the cumulative energies (not from the smoothed live values); they have no
live counterpart, so they are compared only against a reference that was stored from a batch.

**Buttons.** *Use as reference* stores the batch means and standard errors (with the exact params
and settings used) through the same reference mechanism as *Set reference*; the usual warning appears
when sub-steps, solver iterations or the coarse-graining factor differ. *Download CSV* and *Download
JSON* contain all per-seed values, the combined table, the params JSON and the seeds, so a result is
reproducible. References stored before this feature remain valid (the standard-error and batch fields
are optional).

**Sensitivity.** Re-runs seed 1 with ball-ball friction, ball-wall friction, ball-ball restitution
and ball-wall restitution each scaled by 0.8 and 1.2 (restitution clamped to <= 1, static friction kept
>= kinetic), plus the unperturbed base (9 runs), and shows the percentage change per row, highlighting
changes above 10 %. Contact coefficients are not calibrated, so ratios between conditions are only
trustworthy for rows where these changes are small. A single seed is used, so a change is only
meaningful if it exceeds the relative standard error seen in the multi-seed table.

## Slurry group

### Mixing index

Lacey mixing index (`0` = fully segregated, `1` = fully mixed) of the dye tracer field, weighted by
each grid cell's particle count (`docs/PHYSICS.md` §8) — a cell holding a single stray particle
(routine near a free surface or in a splash) contributes as little to the reading as its one
particle warrants, rather than as much as a bulk cell holding dozens. An earlier, unweighted version
let sparse outlier cells dominate the variance and understated the index.

### Max/mean compression error

The PBF density constraint is deliberately **one-sided**
(`(rho_i/rho0 - 1).max(0.0)`, `docs/PHYSICS.md` §5.2 step 3): it only ever pushes *over*-dense
particles apart, and never tries to pull an under-dense one back together (that used to be the
solver's only fluid-fluid attraction, and it balled slurry into mid-air blobs at the free surface —
see `docs/PHYSICS.md` §5.2's `c_i` discussion). This pair of metrics reports exactly that one-sided
quantity, over the whole fluid population — the honest convergence readout for "is the
incompressibility constraint actually converged." **Healthy: mean a few percent at defaults; the
max can spike much higher (20-65%) at free surfaces and during active splashing/impact, settling back down between events** —
this is not a computed-once static reading, it's Sampled every frame during active motion, so a
transient impact naturally shows up. A settled, undisturbed puddle converges to mean well under
1%, max under a few percent (`metrics::tests::settled_puddle_compression_error_is_small`).

**Measured (2026-09-30, `examples/compression_probe.rs`, 63 mm default drum):** mean 2% / max
~20-35% at rest, mean ~6% / max ~65% at 100 rpm. The max is dominated by free-surface and impact
particles and is displayed but does not raise a warning; Solver health warns on the **mean**
exceeding 10%. (Before the 2026-09-30 constraint-scaling fix in `pbf.rs` -- the gradient lacked the
particle-mass factor, making the density correction ~1/mass too weak at small drums -- these were
mean ~3500% / max ~15000% at 100 rpm and mean ~1270% at rest.)

### Density spread, max/mean (incl. free surface)

The *absolute-value* reading, `|rho_i/rho0 - 1|`, over the whole population — kept for CSV/back-
compat and because it is a real "how ragged is the density field" signal, including regions the
solver deliberately does not correct. **Structurally large on a completely healthy run**: every
free-surface and near-wall particle has fewer SPH neighbours than an interior particle by simple
geometry, in *any* SPH-family method, so its measured density reads low — and the one-sided
constraint above leaves that alone by design. **Measured in the legacy 1 m / 50 Pa·s configuration: max ~72%, mean ~15-19%.**

**This is exactly the pair of numbers an external review read as "the incompressibility constraint
has failed" (72.4% max, 16-26% mean, matching the measured range here almost exactly).** It hadn't
failed — see *Max/mean compression error* above for the number that actually tracks convergence,
which stays under 1% mean over the same run. The absolute-value reading is dominated by the free
surface's inherent neighbour deficiency, not solver divergence.

---

## Solver group

### Substep displacement / diameter

`|v| * dt / (2 * radius)` — the largest fraction of its own diameter any ball moves in one
sub-step, a tunnelling-risk diagnostic (`docs/PHYSICS.md` §9). **The reviewer's expectation that
this "must be < 0.05-0.1" is the criterion for an explicit spring-dashpot DEM contact model,
which this project does not use.** This solver is XPBD (zero-compliance position-based, no
tangible collision "speed" to overshoot) — the documented criterion here is `< 1`, not `< 0.1`;
values well under 1 are healthy, not merely tolerable. **Measured in the legacy 1 m / 50 Pa·s configuration: ~0.16-0.21 with no
lifters, ~0.30 with `lifters.count = 8`** (cataracting off a lifter reaches higher peak ball
speeds) — both comfortably under 1. A reviewer's `0.402` reading (with lifters enabled) is
consistent with this pattern, not a regression.

A real, separate gap noted in `docs/PHYSICS.md` §9: the broad-phase margin that keeps a fast pair
from being lost between sub-steps is sized off the single fastest ball's speed, not the worst-case
pair's *closing* speed — a head-on pair can in principle close at up to twice that margin's
assumption. **2026-09-27: tested, not adopted** — doubling the margin's speed term measured
`worst_margin_j` (the full-system energy invariant, `max_balls = 1500`/`resolution = 15`) at -39.17
vs. a -40.49 baseline, no meaningful improvement given this system's run-to-run noise (a
`substeps` 8→16 change alone, unrelated to the margin, shifted the same metric to -90.81); see
`docs/PHYSICS.md` §9 for the full numbers and the reasoning why the theoretical concern lacks a
clean single-sub-step failure mode in practice (the broad-phase grid is already built from
post-predict positions).

### Coupling clamp hits

Count of balls whose fluid-coupling impulse hit the stability clamp this call. **Healthy: 0, or
very near it, once the charge has settled** — persistent clamping indicates the coupling forces are
pinned at an artificial ceiling rather than reflecting the physical interaction. The Phase 3
adhesion-gating fix (below) only ever *reduces* adhesion strength, so it cannot raise this rate;
verified by `coupling::tests::cascading_charge_keeps_coupling_clamp_hits_rare_once_settled_at_{50,200}_pa_s`.

---

## Not a metrics-panel number, but related: the airborne slurry clump and the wetting film

Not a displayed metric, but two concrete defects external reviews reported, both traced back to
the same root cause: the old shell-based adhesion mechanism had no fluid-fluid cohesion
counterpart, so it could only ever be tuned to trade one defect for the other.

- **A ball flying through the air (cataracting) could keep a small cluster of slurry particles
  glued to it indefinitely.** Caused by the old mechanism's shell reaching too far from the
  surface (up to ~2.6 ball radii at this project's typical coupling resolution) with nothing
  testing whether there was any actual bulk liquid there.
- **After a density-based gate was added to fix the clump defect, wetting itself visibly
  weakened.** The gate suppressed adhesion for any particle whose local SPH density read low --
  which is exactly what a genuine thin wetting film reads as, being sub-resolution relative to the
  fluid's own kernel radius `h` at this project's coupling resolution. The two defects were not
  independently fixable with a single ball<->fluid-only coefficient: strengthening the pull to
  restore wetting reintroduced the floating-clump defect, and weakening it to suppress the clump
  starved the film.

Both are now fixed together by replacing the mechanism entirely with an Akinci-style pairwise
cohesion (`slurry.surface_tension_n_m`, new) and adhesion (`slurry.wettability`) pair
(`docs/PHYSICS.md` §6.1a): adhesion's range is capped at `2 * balls.radius` regardless of `h`
(fixing the clump defect geometrically, not via a density gate that also suppresses real films),
and cohesion gives the slurry a genuine, separately-tunable attraction that holds a pulled-on film
together against gravity instead of relying on adhesion alone to do both jobs. Regression tests:
`coupling::tests::adhesion_range_is_capped_at_twice_the_ball_radius_regardless_of_fluid_resolution`,
`pbf::tests::cohesion_pulls_two_isolated_fluid_particles_together_only_when_surface_tension_is_positive`.

---

## Known, deliberate, out-of-scope items (not defects)

These were also raised by the same review and are documented project scope decisions, not bugs:

- **Monodisperse media** (no ball size distribution) — `docs/PHYSICS.md` §9, reserved for a future
  milestone (M7).
- **2D cross-section only** — every value in this crate is per metre of unit mill depth; no axial
  transport, end-wall friction, or 3D particle shape. A deliberate, project-wide scope decision.

Two items from the same review turned out to be real, not deliberate, and are fixed as of this pass
rather than staying deferred:

- **Real-time performance** — at the time of this pass, the full M6 SIMD/wasm-opt/neighbour-list-reuse
  work had not been done yet (it has since landed, 2026-09-27, `docs/PERF.md`), but `Achieved speed`
  reading well under `1.0x` (0.12x measured) was compounded by two real, independently-fixed problems,
  not solely "M6 not done yet": the worker recomputed
  `fluidSurface()`/`metricsJson()` unconditionally every rendered frame regardless of render rate
  (now throttled to ~15 Hz, `web/src/worker.ts`), and the default ball/fluid particle counts were
  tuned for fidelity, not speed. At the time, the then-default "Realtime" quality preset reached
  ~1.0-1.1x in the legacy 1 m configuration (historical: with the current 63 mm / 2 mm-ball / water
  defaults the app-load "Fast (default)" preset is about 67 ms per frame natively, not real time); see
  `docs/PARAMETERS.md`'s quality-preset table and `docs/PERF.md` for the measured breakdown and
  the other presets (Balanced, Accuracy, Impact statistics) that trade speed back for fidelity.
  The HUD (`web/src/ui/hud.ts`) now reports achieved speed unmissably ("SLOW MOTION") whenever it
  falls behind, rather than a number easy to read as a setting.
- **Parameter changes reset the simulation** — the "by design" framing in an earlier version of this
  document was inaccurate: `Simulation::set_params` (a live, no-reset apply path) and the `setParams`
  worker message it backs both already existed but were never wired to the Apply button. They are
  now (`web/src/main.ts`, `web/src/params/schema.ts`'s `paramsChangeRequiresReset`); a field only
  resets the simulation when it actually needs to (baked into the ball/fluid population or fluid
  lattice at seed time -- drum/media geometry, `slurry.enabled`/`fill_fraction`/`density_kg_m3`,
  `simulation.max_balls`/`resolution`/`seed`), and the console names which field triggered a reset.
