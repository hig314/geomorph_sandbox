# geomorph_sandbox — design and plan

*Plan agreed 2026-09-25. For where the project stands and what comes next, read §8 (the
one dated snapshot in this file). §6 is the build order with what is done, §9 the decisions
on the questions of §7.*

## 1. Purpose: illustrate hypotheses, not test them

A browser sandbox whose job is to make geomorphic hypotheses **visible and comparable**.
Output need not be robust enough to *test* a hypothesis, but it must illustrate it clearly:
the same forcing, the same seed, two mechanisms, side by side.

The first target is the origin of **low-angle uplands in glaciated mountain ranges**:

- **Hypothesis A — planation under deep ice.** Uplands are erosional. Deep burial in an ice
  cap erodes high convexities and leaves planed-off surfaces lower down.
- **Hypothesis B — uplifted lowland convexities.** Uplands are inherited. Uplift promotes
  low-angle lowland convexities into low-angle highlands. This requires erosion resistance
  that *persists across uplift-relevant timescales* (a resistant body thick enough not to be
  stripped during uplift). The uplands are ultimately destroyed by **marginal contraction**,
  e.g. landslides eating in from the plateau edge.

Illustrating both needs three ingredients that the legacy projects lack or only partly have:
**strength heterogeneity** (in a material frame that moves with uplift), **approximately
realistic glacial erosion** (valleys carved into uniformly uplifting bedrock as the
foundation), and **landsliding** at plateau margins.

## 2. The dimensional ladder

The project deliberately implements the same physics in **1, 2 and 3 spatial dimensions**
(counting the vertical), as parallel tiers:

| Tier | Coordinates | What it is | Legacy source |
|---|---|---|---|
| **d1** | z(t) | a column / reservoir | `uplift_sandbox` (relief-reservoir model) |
| **d2_across** | z(x,t) | a cross-valley profile | new |
| **d2_along** | z(s,t) | an along-valley (long) profile | new |
| **d3** | z(x,y,t) | a DEM | `terrain_sandbox` |

The organising device is **asserted vs computed**. Every process law is written *once* as a
pure function of local quantities (in `core/`). Each tier supplies those quantities either by
computing them or by **asserting** them as a parameter for the dimension it does not resolve.
The UI labels every asserted quantity as such. The ladder for ice, for example:

| Quantity | d1 | d2_along | d2_across | d3 |
|---|---|---|---|---|
| ice thickness H | asserted | computed (flow-law inversion) | computed | computed |
| ice flux q | asserted | computed (∫ balance × asserted width) | asserted | computed (routed) |
| sliding speed U_s | asserted | computed | computed (transverse distribution) | computed |
| valley width | — | asserted W(s) | resolved | resolved |
| surface slope | asserted | computed | asserted (along-valley) | computed |

Each tier corresponds to a published model class, which keeps the illustrations grounded:
d2_along = MacGregor et al. (2000) / Anderson et al. (2006) flowline glaciers and stream-power
long profiles with Hack's-law area; d2_across = Harbor (1992) U-shape shaping and Bishop's
2D method of slices for landslides; d3 = the existing coupled DEM model (see
`legacy/terrain_sandbox/DESIGN.md`).

**Isolating a point across tiers.** Every tier can hand one of its points down the ladder:
click a node of the along-valley profile and it opens as a d1 column with the same laws and
every adjacency-derived quantity frozen and badged asserted; the column then runs in
lockstep with the profile and the two curves are overlaid. The gap between them is the
behaviour that arises from the extra dimension (`docs/linking.md`). The same device is
planned from d2_across and d3.

**Why the ladder helps the hard problem.** Steady ice flux in a flowline is the integral of
mass balance times width; thickness comes from inverting the flow law locally. The d3 glacier
rebuild (§4) is exactly that, with the flux obtained by *routing* mass balance over the ice
surface instead of integrating along a line. So d2_along is where the thickness inversion
gets validated against a reference SIA, and d3 only adds routing.

## 3. How the two hypotheses appear at each tier

- **d1 column.** Two columns side by side, resistant and weak, under the same uplift.
  Hypothesis B reduces to a timescale statement: (resistant-body thickness ÷ erosion-rate
  contrast) vs uplift duration. Hypothesis A appears as an elevation-dependent glacial
  erosion rate peaking near the ELA (buzzsaw). The relief-reservoir model (dR/dt = U − kRⁿ)
  stays as one d1 scenario.
- **d2_across.** Plateau-margin retreat by landsliding (destruction step of B). Ice-cap burial
  of a ridge crest with a quarrying term on convexity (planation step of A). U-shape carving.
- **d2_along.** Buzzsaw planation at the ELA, overdeepenings, hanging tributaries, and a
  resistant band in the long profile.
- **d3.** The full coupling.

Diagnostic that discriminates A from B in every tier: **slope vs elevation** (where the
low-angle area sits in the hypsometry, and how it moves through time).

## 4. Process laws (shared, `core/`)

- **Forcing.** U(t) and ELA(t) from the d1 forcing library (bell / arc / constant / triangle /
  plateau / pulse), plus spatial uplift patterns (uniform / ramp / gaussian / tilt).
- **Lithology in a material frame.** Rock moves *up through* the surface, so strength is
  defined on material coordinates: `hard = f(x, y, z − U_cum(x, y))`, evaluated per cell each
  step from stored cumulative uplift. `hard` multiplies fluvial K, glacial K_g, creep D,
  cohesion c and tan φ (each with its own sensitivity). Generators: horizontal resistant
  layer, tilted slab, vertical dike, pluton blob (thresholded 3D noise), persistent 2D patch
  map. Rendered as an overlay. This is what makes "persistence across uplift timescales"
  visible: a thin cap is stripped, a thick body survives.
- **Fluvial.** Stream power with erosion–deposition (Yuan et al. 2019, implicit); d2_along
  asserts drainage area by Hack's law.
- **Hillslopes.** Linear + nonlinear (Roering) creep; threshold-slope rockfall as a cheap
  margin-retreat process.
- **Landslides.** Limit-equilibrium failure: 2D method of slices (d2_across), 3D
  method-of-columns scoops (d3, exists). Strength sampled from the lithology field along the
  slip surface. Catastrophic vs slow-slump modes (exist in d3).
- **Glaciers (rebuilt).** Steady ice discharge, not time-stepped SIA:
  1. Route surface mass balance (positive above the ELA, negative below) over the ice surface
     with the existing priority-flood + MFD machinery (d3) or integrate along the flowline
     (d2_along). Flux clamps at zero where ablation exhausts it → terminus.
  2. Thickness from the SIA flux law. *Original plan:* invert locally, `H = (q/ΓSⁿ)^(1/(n+2))`.
     *Outcome (d2_along):* that diverges; the working scheme marches upstream from the
     terminus solving `Γ′H_f^(n+2)S_f^n = q_f` for each node's thickness (unique root), with a
     few outer iterations for the surface–balance coupling. In d3 the march becomes a sweep
     in flow order over the routed network (receivers first), the same structure as the
     fluvial stack.
  3. Erosion ∝ sliding speed (E = K_g·U_sˡ, U_s = f_s·q/H), the standard published form.
     Overdeepenings self-limit (filling flattens the surface, thickens the ice, slows it).
     Keep a rate cap as a safety.
  4. Optional **quarrying ∝ U_s × bed convexity** — the knob hypothesis A needs.

  *Why rebuild:* the legacy d3 glacier is an explicit SIA with a fixed diffusivity cap
  (8000 m²/yr on the coarse grid vs 10⁵–10⁷ m²/yr for real valley glaciers). Velocities are
  throttled by 1–3 orders of magnitude, so velocity-based erosion was impossible and the
  fallback (E ∝ basal shear stress, nearly uniform under ice) cannot concentrate erosion in
  trunks or leave tributaries hanging. Erosion was also upsampled from 200 m cells. The
  legacy solver stays as the **Python reference** for the bake-off. The hard-won numerics in
  `legacy/terrain_sandbox/CLAUDE.md` remain the list of things not to retry.

  *Decision gate (Python):* on a cone and a synthetic valley network, thickness within ~30 %
  of the reference SIA; trunk erosion > tributary erosion; U-shaped sections; no runaway at
  K_g × 100. Fallback if it fails: keep the SIA and move it to a worker / WebGPU to drop the
  cap (much bigger job).

## 5. Repository layout

```
geomorph_sandbox/
  core/        forcing functions, process laws, lithology, units   (pure JS, no DOM)
  relief_limit/ limits to relief, R(t): the animated presentation figure (docs/relief_limit.md)
  d1/          column model
  d2_across/   cross-valley profile
  d2_along/    along-valley profile
  d3/          DEM (terrain_sandbox, migrated)
  ui/          shared D3 panels, URL state, presets, A/B lockstep split view
  py/          Python validation mirrors (every scheme, before and after porting)
  docs/        methods (cited references), scenario notes
  legacy/      uplift_sandbox/, terrain_sandbox/ — frozen historic record, recycled from
```

Static bundle, no build step, so any tier drops into a landslidescience.org Django page.

## 6. Build order

1. **Scaffold.** ✓ *done 2026-09-25.* Repo, legacy moved in, `core/` (forcing, noise,
   lithology, laws, units) and shared `ui/` (URL state, controls with asserted badges,
   panels) factored from the legacy code; `py/gs_core.py` mirrors all of core and
   `py/test_core.py` validates it (66 checks); d1 runs on the shared modules. Domain scale
   becomes a parameter (cell size) when d3 is migrated in step 5, so it can run 40 km at
   100 m as well as 20 km at 50 m.
2. **d1 upgrades.** ✓ *done 2026-09-25.* Two lockstep columns A/B with the resistant body
   in the material frame, Gaussian buzzsaw round a cycling ELA, asserted coupling
   `E_sub,B = k z_Aⁿ · f(r_B, c)` (rationale and consequences in `docs/d1.md`); 16 Python
   checks in `py/test_d1_columns.py`. Every control and panel carries its equations on
   mouse-over (`ui/tooltip.js`), a practice that continues in every tier.
3. **d2_along.** ✓ *done 2026-09-25.* Stream power with Hack's law; steady-discharge
   flowline glacier; sliding-based erosion; quarrying knob. **Gate passed**: thickness within
   1 % of the reference explicit SIA on smooth beds, same terminus (`docs/d2_along.md`).
   Two findings that change §4: (a) the pointwise inversion `H = (q/ΓSⁿ)^(1/(n+2))` diverges
   and was replaced by the anticipated fallback, an upstream march solving the face flux law
   node by node (monotone → unique root); (b) the legacy explicit SIA surges over bed steps
   (icefall limit cycle) and is a reference only on smooth beds. Also found and fixed: the
   legacy fluvial under-relaxation applied to the single `G = 0` pass throttled incision to
   ~60 % (d3 must carry the fix).
4. **d2_across.** Harbor-style shaping; creep; threshold slopes; 2D method of slices;
   plateau-edge retreat.
5. **d3.** Swap the glacier to the routed steady-discharge model; per-cell strength fields;
   scoops sampling strength along the slip surface.
6. **Illustration layer (all tiers).** A/B presets, time-forced ELA, lockstep A/B split view
   sharing one seed, slope-vs-elevation diagnostic, "asserted" badges in the UI (✓ badges
   and methodology tooltips exist), and the cross-tier "isolate a point" link (✓ d2_along → d1,
   2026-09-25; d2_across → d1 and d3 → d2/d1 to follow).

## 7. Open questions / tweaks to discuss

*All answered on 2026-09-25; see §9. Kept as the record of what was asked.*

- d2_along before d2_across (as above) or the reverse?
- Domain size and resolution defaults for d3 under an ice cap.
- Whether d1 should be two columns (A/B) or one column with a scenario switch.
- Quarrying-on-convexity: include from the start, or only after the abrasion-only model
  carves convincing valleys?
- Which tiers get the lockstep A/B view first (cheapest in d1 and d2; d3 doubles the cost).

## 8. State of play (2026-12-03) — the one dated snapshot in this file

Two lines of work. The ladder (d1, d2, d3) has been paused since 2026-09-29; the work since
2026-11-21 is a presentation figure, `relief_limit/`, and since 2026-11-26 its glacier
slide, `relief_limit/glacier.html`, then (2026-11-28/29) the buttressed valley wall in
d2_across, published and live on landslidescience.org (see "Buttressed valley wall" below).
The last session (2026-12-02) restyled both relief_limit figures, added rising bedding to the
seven steps' section and doubled the glacier buttressing (B = 1); deployed to the talk deck
`gc_outline_43` (the 16:9 `gc_outline` is still on the older version). Open, not asked for:
with B = 1, "erosion ×0.25, W = 0" no longer fails at termination II; a small R0 raise would
restore it. Everything below is committed, pushed and live at
<https://hig314.github.io/geomorph_sandbox/>.

### The ladder (paused at 2026-09-29)

**Built:** `core/`, `ui/`, d1 (reservoir, two columns A/B, isolated node), d2_along
(steady-discharge glacier validated against a reference SIA, fluvial long profile,
lithology, cell-scale regularisations), the d1 ↔ d2 link (every node isolated in lockstep,
hover the profile to compare), methodology tooltips on every control, panel and curve.
Python mirrors and tests for all of it (`py/test_core.py`, `test_d1_columns.py`,
`test_d1_node.py`, `test_d2_along.py`). Build-order steps 1–3 of §6 are done; 4–6 are not
started, apart from the pieces of 6 marked ✓ there.

**Open question — overdeepenings.** With erosion ∝ sliding and sliding = flux/thickness,
basins self-limit at tens of metres (the ice over a basin thickens until erosion equals
uplift, at ~K_g f_s q/U ≈ 150 m here), and raising K_g erodes the thin-ice head faster than
uplift and kills the glacier. Best setting found:
`elaBase=1&peakUplift=2&lexp=2&KgExp=-5&Hmin=50` → 57 m basin over 3 km at 800 kyr.
Candidate additions, in order: (1) sliding that shuts off in the accumulation zone
(cold-based ice above the ELA; cheap, the flowline analogue of d1's buzzsaw window);
(2) tributary flux convergence (d3); (3) effective pressure / hydrology on adverse slopes.

**Next on the ladder.** Decide on (1), then step 4 (d2_across) with its own isolate-a-point
link. Landslide laws (Bishop slices) go into `core/laws.js` with d2_across. Eventual home:
a static copy inside landslidescience.org, under that site's own dev → test → approve →
deploy rule.

### Buttressed valley wall (`d2_across/buttress.html`, 2026-11-28)

The first d2_across content, a rough-out at the user's request: how glacial buttressing
affects planar, rotational and toppling failure of a rock wall. It is rigid limit equilibrium
with explicit friction. The ice load is the effective pressure p_e = P_i − P_w normal to the
exposed rock. Water permeates the rock hydrostatically, so rock below the water table carries
its buoyant weight. FS curves
against ice height and against water pressure (the Deglaciate animation was removed at the
user's request); a QR code of any view; a pared-down phone layout of the same grid. Python mirror
(`py/test_buttress.py`); JS fingerprint equals Python. Methods, findings and open
choices are in `docs/buttress.md`. By default each mode is one presumed (fixed) landslide and the ice is
varied around it, the user's base case. A switch re-searches the critical surface at every
ice level, where partial ice barely raises FS because the weakest surface moves above the ice.
The failure angles (β, circle chord angle, ψ_b) are tuned so all three toe-at-the-base
surfaces have FS 2.5 with ice to the crest (a target slider and "Tune angles" button). Default
conditions (user): face 45°, water at 80 % of the ice overburden, toppling joints at 80° into
the slope, no tension crack, the steep root of each angle. Toppling then loses its buttress
fastest on deglaciation (FS < 1 below ~450 m of ice); planar ends at FS 1.01 ice-free,
rotational 1.29. The page is Tufte-style small multiples, three columns (flexural topple,
rotation, translation), each landslide dark against the other two in grey. It has locked/free
toggles on every parameter and an Equalize button (Levenberg–Marquardt over the free
parameters, validated in Python). Flexural is the default toppling mode, ψ_b 23.59°.
"Save SVG" exports the figure; `d2_across/buttress_methods.html` is the full methods page with
references (verified 2026-11-28 except two flagged in `docs/buttress.md`). One friction angle
φ = 35° for the rock in all three modes (user), on the shared panel; angles retuned: chord
44.59°, ψ_b 23.09°, β 38.14°. 60 checks. Hide controls (H) and a rows choice for a clean figure;
`?embed=1` makes it a deck slide on the Presentation project's protocol (`ui/deck-embed.js`,
views are the query string, ice changes animate), and "Copy for a deck" gives a live element
to paste in the deck editor (`docs/buttress.md`). Published to landslidescience.org as
`/models/buttressed-failure-style/` by `publish/to_site.py` (from the committed sandbox).
Live there as of 2026-11-29 from sandbox a3f7298: it opens with the ice at the crest (the
equalized state, all three FS 2.50), has a QR code of any view, the phone layout and a "Reset
to defaults" button above the controls. Not yet tried: the live page on a real phone, and the
figure pasted on a real deck slide (no deck or slide chosen yet). Any change goes: commit
here, `publish/to_site.py buttressed-failure-style`, commit in the site, the user tests in dev,
then push and deploy (the site's CLAUDE.md).

### Limits to relief (`relief_limit/`, 2026-11-21 to 2026-11-24)

A seven-step animated 16:9 figure of relief against time, R(t), below d1 on the ladder:
relief grows to a limit, fails by landslides, earthquakes pull the limit down from a static
limit, and damage lowers the static limit until the next landslide strips the damaged rock.
Event-driven and exact. Rules, defaults, figure conventions and the choices left open are
in `docs/relief_limit.md`; `py/test_relief_limit.py` has 90 checks, and the JS fingerprints
(`GS.relief.fingerprint(n)`, `GS.relief.sectionFingerprint(n)`) equal the Python lines on
all seven steps.

The concept is where the user wants it. What the figure has:

- seven steps; in-frame sliders for weakening and uplift rate on the last
- random power-law landslide sizes; a relief floor at 10 % of the graph height
- earthquakes in steps 4–5 stipulated to coincide with relief reaching its limit
- two drawing times, `drawEarly` (steps 1–5) and `drawTime` (6–7), both URL parameters
- step 4 labels "Static limit" and "Limit during earthquakes"; from step 5 one curve,
  "Limit", that dips at each earthquake
- a ridge-and-valley cross-section in a circle at the lower left (2026-11-24), read from
  the same state by three rules: incision at the limiting gradient from the valley up,
  mass-conserving straight-line landslides, a pale mid-slope lens of damaged rock
- line styles (2026-12-02, both this figure and the glacier slide): relief a solid line in
  the rock's brown, the limit / threshold thin solid black over it (earthquake drop-lines
  included), its lasting steps down 2.5 × as thick; the glacier slide's undamaged threshold
  in the ice curve's blue; its cross-section a half-cycle, ridge left and valley right
- rising bedding in the cross-section of the seven steps too (2026-12-02), at the drawn
  surface's mean erosion rate (g/2 in steps 1–3); glacier buttressing B doubled to 1, the
  relief axis keeping its scale (0.55–2.2 T0), so landslide timing changed (docs/relief_limit.md)

**Still open on the figure:**

- the label and axis grey against "dark annotation on white"
- the asserted c = 0.5; distance to the earthquake source is not sampled
- Save SVG leaves out the in-frame sliders
- a drawing time per step, if the early/late split proves too coarse
- in the cross-section: weakening is drawn but does not change the gradient the slope
  steepens to; steps 3 and 4 share R(t) but not the section

### Glacier buttressing (`relief_limit/glacier.html`, 2026-11-26)

*2026-12-06, deployed to `gc_outline_43` the same day (figure files at `32b280c`; slide 42 thick, 44 retreating, `deck.json` untouched):* two more sliders, glacier sensitivity
(B, × 0–2) and mid-Holocene retreat (retreating history: ice-free 10–4.5 ka down to no less
ice than in the Little Ice Age). Rules, checks (164, all pass) and open choices in
`docs/relief_limit.md`. The in-frame slider row is narrower and its type smaller to fit four.
Later the same day (deployed to `gc_outline_43` with an in-frame Replay button and a "Copy for a deck" button under the frame): a rise in buttressing (loading) counts 0.2 of a fall
towards fracturing (it was 1; "Weakening while loading" below the frame), and the section
draws the wall on a base of 1 T0 so the valley stays mountainous. The retreat slider is now "Typical interglacial retreat" (`igr`): all three natural retreats,
not today's. A setting below the frame, "Landslide size" (`size`, × 0.2–3; no in-frame slider, so constant while presenting), multiplies the range the landslide sizes are drawn from (deployed to `gc_outline_43`). A landslide's drop no longer depends on the relief (R ← T − d; the floor and half-relief cap of 2026-11-27 cut ice-free landslides short), except that a drop is trimmed at the foot of the graph so the axis never rescales (`Rmin`). **Flagged for later by the
user: healing** (damage decaying with time rather than standing until a landslide); reasons
and numbers in `docs/relief_limit.md`.

A stand-alone slide beside the seven steps: relief against a threshold over the last 200 kyr
under a dynamic glacier through two glacial cycles, ice thickness in a thin panel below.
Buttressing raises the threshold on a saturating curve of ice thickness, fixed (stretched for
thin ice, compressed for thick); each change in buttressing fractures the rock in small,
regular steps (Weakening slider); glacial erosion raises relief at a constant rate (Erosion
rate slider). Fracture steps drawn solid and black, round-capped (2026-11-27); the ice is thick
(interglacials keep ~40 %) and plunges in the last 600 years (climate change). Starts at relief 1.3 T0, held up by the ice; at erosion × 0.25 and no weakening
relief builds through the glacials. Exact event model, Python mirror and 116
checks; rules and choices in `docs/relief_limit.md`. A second glacier history, `?ice=retreat`
(2026-11-27): gone early in both interglacials (a small stade in the last one), re-advancing
in the late Holocene, then gone;
no erosion and no buttressing while the ice is gone. A cross-section in a circle at the lower left
(2026-11-27): a glacial trough (parabolic U) with its glacier, read from the same history. Landslides there are wedges off the upper wall, relief has a frictional floor (0.7 T0; damage takes only the cohesion above it, and a landslide at most half the relief above it, so landslides near the floor are rarer and smaller, never zero), and bedding drawn in the rock rises at the erosion rate; the rule and the floor follow an exploratory section model, `py/xsection_experiment.py` (not a tier). On production `gc_outline_43` since 2026-11-27:
slide 42 the thick history, slide 44 the retreating one.

Last changes (2026-11-27, commits `ad17812`, `bd80df0`, `0a23e37`; the user: "pretty happy with
where we are"):
- Damage is cohesion-limited, Dmg = Dc (1 - exp(-D/Dc)), Dc = T0 - floor: fracturing never
  stops but its steps shrink as the rock nears fully broken, and landslides near the floor get
  rarer and smaller. Two earlier tries were rejected and should not be retried without asking:
  a hard damage cap with "ravelling" near the floor (the user: damage must keep accumulating),
  and linear uncapped damage (a train of invisible landslides).
- Section: the ice may cover the crests at peak glaciation (ice level factor 1.0, no cap), the
  walls are steeper (56 deg as drawn) and the valley narrower; the line marking the failed
  surface is gone.
- Transport: "Play slow" (5x the time, key S); click or drag in the graphs to move through
  time; left/right arrows step 1 kyr when paused (Shift: 10 kyr). Inside the deck the arrows
  still turn slides and Play slow is not shown; click and drag work.

Flagged to the user and not answered, so still open: the floor at 0.7 T0; the ice level
factor, wall slope and valley width of the section; fracture marks that shrink to dots near
the floor (the alternative is full-size marks with a lower floor); the Weakening slider
saturating (thick ice: 22 landslides at x1 and at x3); details of the rock texture.
Validation: `py/test_glacier_buttress.py`, 116 checks, all pass; the Python and browser
fingerprints agree (stored in the test and in `docs/relief_limit.md`).

### The deck

The figure is presented from a deck on landslidescience.org (slide 37 of
`/decks/gc_outline/`, a private draft edited online), built by a separate project,
`~/Claude_projects/Presentation`, which works in its own sessions (handoff notes in its
`CLAUDE.md`). The deck carries a *copy* of `relief_limit/`, `core/` and `ui/` in its own
`live/geomorph_sandbox/` folder, so pushing this repository updates GitHub Pages but not
the deck. A change reaches the deck only when the user asks for it:

1. commit and push here;
2. `sh ~/Claude_projects/Presentation/tools/sync_live.sh`;
3. compare `Presentation/live/geomorph_sandbox/` with the deck's `live/geomorph_sandbox/`
   on the server by checksum (the server path is `PROD` in `Presentation/tools/site.py`);
4. copy only the files that differ. Leave the deck's `deck.json` alone (it holds the edits
   made online) and do not use `site.py push --replace`.

Keep the message contract in `relief_limit/app.js` (`relief-step` in, `deck-key` out).

State of the copies at 2026-11-28: the production deck in use, `gc_outline_43` (the 4:3 copy
edited since 2026-11-26; relief figure on slide 36, glacier on 42 and 44), matches this
repository at `0a23e37`, deployed 2026-11-27 (two files, `glacier_app.js` and
`glacier_model.js`; verified by checksum and a local scratch-deck run, not by viewing the
deck, which needs the owner's sign-in; the old copies are on the server in
`/root/backup_glacier_<date_time>/`). The older deck `gc_outline` was last matched at `d56122c`
(2026-11-24) and has not had the glacier slide. The dev
site's copy has not been updated since before 2026-11-23. The Presentation repository's `live/` copy matches too
(its commit `8605cf0`).

## 9. Decisions (2026-09-25)

Answers to §7, agreed with the user:

- **d2_along before d2_across.** The glacier is the risky piece and d2_along validates it;
  landslide slices are low risk.
- **d1 is two lockstep columns** (A: weak, B: resistant) sharing one forcing. Coupling:
  B's erosional demand is A's rate, reduced by the lithologic contrast (`docs/d1.md`); the
  upland freezes once the body is stripped, since destruction is a d2_across process.
- **Methodology on mouse-over.** Every control, panel and readout shows its equations,
  what is asserted vs computed, and the source (`ui/tooltip.js`, `method` fields).
- **Abrasion only first.** Quarrying-on-convexity ships as an off-by-default knob once the
  abrasion model carves convincing valleys (the decision gate in §4).
- **Lockstep A/B view** in d1 and both d2 tiers first; d3 later.
- **d3 grid and cell size are constructor parameters**; keep 400 × 50 m until an ice-cap
  scenario needs 100 m.
- **Units:** metres and years internally everywhere; the UI converts (mm/yr, km, Myr) at
  the edge. See `docs/core.md`.
- **Module style:** no build step; IIFEs on the `window.GS` namespace, `module.exports` for
  tests. Every process law lives once in `core/laws.js` and once in `py/gs_core.py`.
- The legacy "don't retry |q|/H" note does not apply to the steady-discharge glacier
  (`docs/core.md` explains why).
