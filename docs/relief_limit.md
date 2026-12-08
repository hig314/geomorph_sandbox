# Limits to relief — R(t)

*Landed 2026-11-21. Page: `relief_limit/index.html`. Model: `relief_limit/model.js` (no DOM).
Mirror: `py/relief_limit.py`. Tests: `py/test_relief_limit.py`.*

A presentation figure more than a model: relief against time, in seven steps that each add
one idea. It sits below d1 on the ladder. d1's relief reservoir (`dR/dt = U − kRⁿ`) with
large n already behaves as a hard ceiling; this page replaces that smooth ceiling with
discrete failures and asks what sets the ceiling.

## The rule

Dimensionless: relief in units of the functional limit L, time in units of L/g₀, where g is
the constant growth rate of relief (uplift and valley incision) and g₀ its reference value.
The "Uplift rate" control sets g/g₀ from 0 to 1 (default 1, the maximum); the earthquake
sequence does not depend on it. At g = 0 relief never grows: a failure needs an earthquake
that reaches the standing relief or, in step 7, enough damage to bring the limit down to it. With ceiling C (L in steps
1–3, the static limit Ls from step 4):

    between events   dR/dt = g; arriving at R = C is a failure
    earthquake       D = f·C, a fraction of the limit as it stands; L_eff = C − D;
                     failure if R ≥ L_eff
    failure          R ← max(L_eff − d, R_floor)      (L_eff = C for a failure at the ceiling)
    floor            R_floor = 10 % of the graph height (1.1 Ls) by default: a landslide never
                     takes relief to zero; a slope at the floor does not fail, and an
                     earthquake that would have failed it leaves no damage
    step 1           no landslide, relief holds at the ceiling
    landslide size   d constant in steps 2–5; in steps 6–7 each failure draws its own d
    damage (step 7)  an earthquake that causes no failure: C ← C − k·D
                     any failure (at an earthquake or at the damaged ceiling): C ← Ls

The solution is piecewise linear, so the model steps from event to event and is exact.
There is no time step and nothing to tune for stability.

## The seven steps

| Step | Adds | Terms on |
|---|---|---|
| 1 | constant limit, relief flatlines | d = 0, no earthquakes |
| 2 | small landslides | d = d_small |
| 3 | large landslides | d = d_large |
| 4 | a static limit above; constant earthquakes explain L | C = Ls, f = (Ls − L)/Ls at each instant R reaches L |
| 5 | the earthquakes drawn: drop-line (the limit, for that instant) from Ls to a dot at Ls·(1 − f) | as 4 |
| 6 | a spectrum of earthquakes | Poisson arrivals (rate λ), Gutenberg–Richter magnitudes, seeded |
| 7 | damage, removed by the next landslide | k > 0 |

(The request numbered two steps "4"; they are 4 and 5 here.)

Steps 3, 4 and 5 are one relief history, so the page keeps the time cursor and fades the
new elements in. In steps 4 and 5 the coincidence is stipulated (user direction,
2026-11-21): an earthquake strikes at each instant relief reaches L, so the recurrence is
the regrowth time of one landslide, d/g, and follows the uplift rate and landslide size
instead of being a control. At g = 0 relief never reaches L and no earthquake is drawn.

## Earthquake sizes (steps 6–7)

Magnitudes are drawn from the doubly truncated Gutenberg–Richter law on
[Mmax − ΔM, Mmax], `N(>M) ∝ 10^(−bM)`, b = 1 by default (Gutenberg & Richter 1944;
truncated form as in Cornell & Vanmarcke 1969). Shaking amplitude at a fixed distance grows
as `10^(cM)`; the fraction of the limit an earthquake removes is taken proportional to it:

    f = f_max · 10^(−c (Mmax − M)),      D = f · Ls(t)

so f follows a truncated power law, `N(>f) ∝ f^(−b/c)` (exponent 2 at the defaults), between
`f_max·10^(−cΔM)` and `f_max`. Only magnitude differences enter, so no absolute magnitude is
needed. **c = 0.5 is asserted** (ground-motion models give roughly 0.3–0.5 for peak
acceleration) and **distance to the source is not sampled**: every earthquake is equally
far away. A site hazard curve, which folds distance in, is the natural replacement.

The depression is relative to the limit as it stands (user direction, 2026-11-21): a
damaged slope is pulled down from its damaged limit by the same fraction, and damage is
`Ls ← Ls − k·D = Ls(1 − k f)`.

## Landslide sizes (steps 6–7)

Each failure draws its increment from a truncated power law (log-log linear in
size–frequency space), by inversion:

    P(d > x) = (x^−α − d_max^−α) / (d_min^−α − d_max^−α),   d_min ≤ d ≤ d_max

Defaults d_min = 0.05 L, d_max = 0.6 L, α = 1. The sizes use their own random stream
(seed + 1000003), consumed in order of occurrence, so they never alter the earthquake
sequence. Power-law size statistics are established for landslide areas and volumes (e.g.
Hovius et al. 1997; Stark & Hovius 2001; Malamud et al. 2004); applying one to the relief
increment is an assertion of this figure. "Constant" restores the step 3–5 size.

## Choices made, open to change

- **A failure leaves relief d below the limit in force**, not d below where it stood. In
  steps 2–5 the two are the same. From step 6 it means a large earthquake removes all the
  relief above its dot and d more, so failure size varies with earthquake size as well as
  timing. The alternative (a fixed drop d from the current relief) is a one-line change.
- **A landslide removes the damaged rock and restores the static limit to its original
  value** (added 2026-11-21 at the user's direction). Damage accumulates over the
  earthquakes a slope survives and lasts until its next failure, of either kind. The
  failure itself is measured from the damaged limit (R ← C_damaged − D − d); the limit is
  restored after it.
- **k ≤ 1**, so damage alone never brings the static limit down to the relief (the
  surviving slope has R < Ls − D < Ls − kD).
- Defaults (rate 30, ΔM 2, f_max 0.6) draw 113 earthquakes of which 9 cause landslides in
  step 6, with mean relief near L.

## The figure

One SVG, viewBox 1920 × 1080, attributes only (the saved SVG is self-contained). The figure is
relief against its limit, both solid lines (user direction, 2026-12-02; before that relief was
the black line and the limits grey dashes, the drop-lines red dashes at half weight). Relief
is the paler, thicker line: weight WR = 1.3·WT = 5.2, in the brown of the cross-section's rock (`rock`,
lightened to #9c7b60 so that it stands apart from black). The limit is thin and black
(WL = 2.5, ink), drawn over the relief so it shows where the two coincide (step 1), and
labelled directly at the right; the earthquake drop-lines are the limit for that instant and
take the same stroke. Where the limit steps down and stays down (damage, step 7) the step is
drawn 2.5 times as thick (WS = 6.25, round caps), on top. The earthquake dots belong to the limit and take its
colour: small solid dots (radius 5.5), black where they fail the slope and grey where they do not (red until 2026-12-02, radius 11, filled and open). The figure has no colour but the rock's brown. No ticks or grid:
the axes are dimensionless. Axes and circle outlines at WT. The same strokes are used by the
glacier slide below. Labels (2026-12-02): the vertical axis is named along itself, "Relief vs.
limit" ("Relief vs. threshold" on the glacier slide); "Relief", in the curve's brown, rides the
tip of the relief curve and ends at the right with the other curve labels, held 40 below the
limit so the two never overlap; labels are capitalised. The vertical frame is the same in every step so
the static limit arrives in empty space. Step 4 shows two lines, "Static limit" above and
"Limit during earthquakes" below. From step 5 the lower line is gone and the upper one is
labelled just "Limit": the limit is one curve, level at the static value and dropping down
each earthquake's vertical line to its dot for that instant. In step 7 the static limit is drawn stepped up to
the time cursor and level beyond it.

**The cross-section** (added 2026-11-24). A circle of radius 125 inside the axes at the
lower left, just above the time axis and roughly under the first landslide, shows the same history as a slope: two thirds of a cycle of a
periodic ridge-and-valley section, rock dark brown, air the slide background, ridge on the left and valley on the right so
that landslides run the way the figure reads. It is a
reading of the model's state at the time cursor (`GS.relief.sectionAt`), not a separate
animation, and has no effect on R(t). Half-section z(x), valley at x = 0, ridge at x = w:

    incision    z(x) = min( z_relict(x), z_valley + (C0 / w)·x ),   z_ridge − z_valley = R(t)
                C0 = the intact ceiling (L in steps 1–3, Ls from step 4): the limit to relief
                is the relief of a slope that stands at the limiting gradient over its whole
                length. The valley cuts down, a slope at that gradient climbs from it, and
                above the point it has reached the older (relict) surface is untouched.
                From a flat surface this is a V that widens until the flat is gone (R = C0).
    landslide   R → R′: the surface becomes a straight line with ∫cut = ∫fill. In steps 2–3
                the line pivots the slope about its midpoint (crest down d/2, floor up d/2,
                gradient (L − d)/w), and recovery then carries the limiting gradient upslope
                to x = w·(R − R′)/(L − R′). If a full-length line would stand above the old
                crest (a small failure on a slope that is steep below and gentle above), the
                crest is left alone, the floor rises by R − R′, and the line ends at the
                point of the old surface where cut = fill.
    weakening   damaged rock is a pale lens under the slope, from the valley floor to the top
                of the slope x_t (the crest, or the edge of what is left of the original
                flat), of vertical depth R·(Ls0 − Ls)/Ls0·4s(1 − s), s = x/x_t: nothing at
                either end and, at mid-slope, the fraction of the slope's height that the
                limit has lost of itself. It deepens at each earthquake survived, in step with
                the limit on the graph, and is removed by the landslide that restores the
                limit. The shape follows studies of fracturing under topographic stress
                (thickest at mid-slope); the size is the model's, not a stress calculation.
    datum       the section's mean elevation, which a landslide conserves. The river's
                export of rock is not shown.
    texture     bedding drawn faintly in the rock (2026-12-02, as on the glacier slide; "Rock
                texture", URL `texture`, its contrast), rising through the section by
                up = −m (the drawn surface's mean elevation; + g/2 per unit time held at the
                limit in step 1, the limit of step 2 as d → 0): the beds rise at the rate the
                drawn surface is lowered on average, and stand still at a landslide, which
                conserves m. Because the debris stays in the valley and the river re-cuts it as
                part of g, a steady saw-tooth lowers the whole surface by d/2 per cycle d/g, so
                the beds rise at g/2 in steps 1–3 and at 0.15–0.4 g in steps 4–7 (more of the
                ridge survives a landslide there). py/test_relief_limit.py checks that up never
                falls, does not jump at a landslide, and runs at exactly g/2 in steps 1–3.

The surface is a concave polyline, so every step is exact except the cut = fill point
(bisection to round-off). For a short time after a landslide (3 % of the record) the
surface that failed is drawn as a thin line. Choices open to change: from step 4 the
limiting gradient is the static one, so steps 3 and 4 share R(t) but not the section (in 4
the slope fails with its upper part still gentle); weakening is drawn (the lens) but does not change
the gradient the slope steepens to; the vertical scale puts the static limit's relief, the
highest possible, at 46 % of the diameter in every step, so its crest and valley floor stand
clear of the rim. The circle is fixed at 17.5 % of the time axis (the first landslide at
the default R0 and g) and stands below the relief line at the defaults; a low start, a slow
uplift rate or a very large landslide can bring the line across it (moved here from the
right margin at the user's direction, 2026-11-24). "Cross-section" (URL `section=off`) hides it.

**In frame and out.** On the last step two sliders sit inside the 16:9 frame, under the
time axis: weakening (the damage fraction k) and uplift rate (g). They are HTML laid over the SVG inside
`#slide`, sized in container units so they scale with the figure and go full screen with
it, and they mirror the controls of the same name below the frame. Every other control is
outside the frame as presenter's notes. "Sliders in frame" switches them to every step or
off. The saved SVG does not include them.

**Pace.** Two drawing times, in seconds for the line to cross the slide: `drawEarly` for
steps 1–5 and `drawTime` for steps 6–7 (both 12 s by default, 1–40 s). Steps 4 and 5 keep
the line of step 3, so `drawEarly` matters for them only when one is opened directly. Both
are URL parameters, so a slide can pin its own pace (`…?embed=1&drawEarly=5`).

**Embedding.** `relief_limit/index.html?embed=1` shows only the 16:9 frame, for use as a
slide inside another deck (the `Presentation` project). The host sets the step with
`postMessage({type: "relief-step", step: n, replay: bool, dur: seconds})`; `dur`, if
positive, is how long that step takes to draw, overriding `drawEarly` / `drawTime` (absent
or zero restores them). Step keys pressed inside the
figure are sent back as `{type: "deck-key", key}`. Other URL parameters still apply.

Keys: ← → (or a clicker's PageUp / PageDown) step, space play / pause, R replay, F full
screen, 1–7 jump. Every parameter is in the URL.

## Validation (`py/test_relief_limit.py`, 90 checks)

- every step: time monotone; each segment is growth at exactly g, a hold, or a drop;
  relief budget `R0 + g·t − Σdrops = R_end` to round-off; relief never above the ceiling;
  after each earthquake `R ≤ Ls − D`
- step 1 reaches L at (L − R0)/g and holds; steps 2–3 have period d/g, drop d, the expected
  count; long-run mean relief L − d/2
- steps 3 = 4 = 5 vertex for vertex; in steps 4–5 every earthquake finds relief exactly at
  L, for a range of uplift rates, landslide sizes, starting reliefs and floors
- negligible earthquakes: failures at the static limit
- step 7: each earthquake pulls down from Ls − k·ΣD over the earthquakes survived since the
  last landslide; every landslide (including one at the damaged ceiling) restores Ls exactly;
  k = 0 is step 6; steps 6 and 7 share the earthquake sequence
- sample rate of a long sequence; magnitudes against the exact truncated Gutenberg–Richter
  exceedance at three levels; f against its definition and bounds; the b/c power-law ratio;
  D = f × the limit in force for every earthquake, including damaged limits
- an independent time-stepped integration of the same rules agrees at dt 1e-3 and 2.5e-4
  (at 4e-3 a step can hold a ceiling failure and an earthquake and misorder them)
- g = 0 in every step: relief non-increasing, no failure without an earthquake, no division
  by zero; in step 7 damage alone brings the limit down to the relief
- landslide sizes: constant in steps 3–5; in steps 6–7 each failure leaves relief its own d
  below the limit in force, within the cut-offs; sampled exceedance against the exact
  truncated power law at α = 0.5, 1, 2; independent of the earthquake stream
- the floor: no landslide leaves relief below it in any step under four stress settings;
  an earthquake is marked as failing the slope only if a landslide happened; floor = 0
  reproduces the unfloored rule
- g = 0.2, 0.6, 1.7: period d/g, and the step-7 budget, growth rate, earthquake bound and
  reference; the earthquake sequence is independent of g
- the cross-section, over 436 landslides in all steps and eight stress settings: every
  landslide conserves area (worst residual 2e-16); ridge-to-valley height equals R(t) and the
  mean elevation is zero at every sampled time (6e-15); the surface is concave, rising, and
  nowhere steeper than the limiting gradient; a landslide raises the floor and never the
  crest; the step 1 V and the step 2–3 pivot and recovery against their closed forms; the
  damage is zero after every landslide and throughout step 6; `GS.relief.sectionFingerprint(n)`
  equals the Python line on all seven steps (2026-11-24)
- fingerprints per step; `GS.relief.fingerprint(n)` in the browser console prints the same
  line (all seven equal to nine decimals, 2026-11-21)

# Glacier buttressing — a stand-alone slide

*Landed 2026-11-26. Page: `relief_limit/glacier.html` (`?embed=1` for a deck). Model:
`relief_limit/glacier_model.js` (no DOM, `GS.glacier`). Mirror: `py/glacier_buttress.py`.
Tests: `py/test_glacier_buttress.py`.*

One slide, not a step of the sequence above: relief against its threshold over the last
200 kyr below a valley glacier that is both dynamic (thickening and thinning over a few
thousand years) and paced by two glacial cycles, with the ice thickness in a thin panel
under the main graph. Three effects of the glacier, as the user specified them:

    ice          H(t) = max(Hmin, envelope(t) + σ·(0.4 + 0.6·envelope)·ξ(t))
                 envelope: penultimate glacial (MIS 6) → termination II (~130 ka) → last
                 interglacial → stepped growth to the LGM (~24 ka) → termination I → Holocene →
                 climate change, piecewise linear through fixed points (ICE_KEYS). A thick
                 glacier: the interglacials keep ~40 % of the glacial maximum, and in the last
                 600 years the ice plunges from 0.38 to 0.04, lower than in any interglacial
                 (added 2026-11-26 at the user's direction). A second history, "retreating"
                 (`ice=retreat`, user direction 2026-11-27): the same glacials, but the ice is
                 gone from 128 to 118 ka (early in the last interglacial) but for a small stade
                 (125–122 ka, to 0.28 at 123.5 ka; user direction 2026-11-27), and from 10 to 4.5 ka
                 (early in the Holocene), re-advances to 0.45 at 0.3 ka (a Little Ice Age
                 maximum) and is gone at the end (RETREAT_KEYS, H ≥ 0, the fluctuation tapered
                 by min(1, envelope/0.15) so the ice-free spans stay ice-free). ξ: Gaussian knots every 1.5–4 kyr (seeded),
                 cosine-interpolated: the glacier's internal dynamics. Polyline on a 0.25 kyr grid.
    buttressing  T = T0 + B·b − D,  b = (1 − e^(−H/Hs)) / (1 − e^(−1/Hs)), Hs = 0.3, at the
                 nodes of the ice polyline and linear between them; B = 1 (fixed, no
                 slider; 0.5 until 2026-12-02, when the user doubled it to stretch the
                 buttressed part of the graph, accepting that the timing of landslides changes
                 with it, since fracturing, erosion and landslide sizes keep their size). Saturating (user direction, 2026-11-27, replacing √H of 2026-11-26):
                 the response is stretched where the ice is thin and compressed where it is
                 thick (b = 0.16, 0.51, 0.76, 0.94, 1 at H = 0.05, 0.2, 0.4, 0.7, 1; slope at
                 H = 0 26× that at H = 1), so the threshold hardly moves through a glacial and
                 falls fast in the terminations and the plunge. Large Hs gives proportional
                 buttressing
    weakening    stress change S = ∫|d(B·b)/dt| dt, the change in buttressing since the last
                 fracture (losing and gaining support both count); when S reaches a quota
                 q = 0.025·(1 ± 0.25, uniform), the rock fractures and D ← D + W·q.
                 W = 1 × the Weakening slider (0–3): at × 1 the damage equals the buttressing
                 change. Small, frequent, regular steps tied to the buttressing (user direction,
                 2026-11-27, replacing a stress of |dH| and an exponential quota of mean 0.2
                 with W = 0.25): they come where the support changes fast (thin ice), rarely
                 under thick ice
    erosion      dR/dt = E = 0.012 T0/kyr × the Erosion rate slider (0–3) wherever there is
                 ice (a grid cell with H > 0 at either end), 0 where it is gone: constant over
                 the whole record for the thick glacier; relief stands still while the
                 retreating one is gone
    failure      where R reaches T (erosion, or T falling as the ice thins) or a fracture
                 steps T to or below R: R ← max(T − d, floor), d from the truncated power law of
                 steps 6–7 (0.05–0.5 T0, α = 1); then D ← 0, the landslide removes the damaged
                 rock (the step-7 rule, carried over: a choice, open to change)
    floor        0.7 T0, a frictional floor (2026-11-27; 0.165, 10 % of the graph height as in
                 the seven steps, before): rock broken to no cohesion still stands at its
                 friction angle, so no landslide leaves less relief than that. Without it,
                 strong weakening took relief to 0.17 for most of the retreating record. The
                 value is a choice; `py/xsection_experiment.py` is where it comes from (below)
    near the floor (2026-11-27, later the same day; replaces a first try the same day that
                 capped the damage and let the slope ravel, under which damage visibly stopped)
                 two rules keep a slope at the floor from "failing" with no drop (before, the
                 damage was cleared and the threshold stepped back up with relief unchanged:
                 28 zero-drop landslides in a 392-run scan of both histories, W and E 0–3,
                 four seeds):
                 damage takes the cohesion, a share of what is left at each fracture:
                   T = T0 − Dc·(1 − exp(−D/Dc)) + B·b,  Dc = T0 − floor,  D = Σ W·q since the
                   last landslide. For small D this is T0 − D + B·b as before; T never falls
                   below floor + B·b; the fracture steps shrink as the rock nears fully
                   broken but never stop. A slope close to the floor needs far more damage
                   to fail (R − floor = 0.03 needs D = 0.69 with no ice, against 0.27 for a
                   linear rule), so its landslides are rarer.
                 a landslide takes at most half the relief above the floor (dFrac = 0.5):
                   R ← max(T − d, floor + (1 − dFrac)·(R − floor)), so relief nears the floor
                   by ever smaller drops and never sits on it.
                 After: no zero-drop landslide in the scan, none under 0.005 T0, 18 of 9807
                 under 0.02 T0; lowest relief 0.708. Cost: weakening can take at most
                 T0 − floor = 0.3 T0 off the threshold, so the Weakening slider saturates
                 (thick glacier, 22 landslides at × 1 and at × 3)

Units: relief and threshold in the intact, ice-free threshold T0; time in kyr. H and b are
linear on each grid cell, so T and R are linear between events and every fracture and failure time
is solved exactly. Three random streams (ice, fracture quotas, landslide sizes) from one
seed, so the sliders never change the ice record or the order of the draws.

**At B = 1 (since 2026-12-02).** The axis keeps the scale it had (1.65 T0 tall), so it now
runs from 0.55 to 2.2 T0 and the buttressed part is drawn twice as tall. R0 = 1.3 is unchanged,
now under the starting threshold (1.82) by much more, so relief first grows for 32 kyr. Thick
glacier (seed 7): 142 fractures (twice as many: the quota is unchanged and the buttressing
changes twice as much; drops 0.006–0.029) and 21 landslides, the first at 168 ka, 4 set off by
a fracture and the other 17 where the ice is thinning, 6 of them in the final plunge (relief
0.95 at the end; at most 1.89). With weakening at zero, 19 of 20 come where the ice thins.
**Erosion × 0.25, weakening 0** no longer shows termination II: relief never reaches the
higher threshold before termination I, and its 6 landslides are at 13.5 and 8.7 ka and in the
final plunge. Retreating glacier: 309 fractures and 23 landslides, 6 set off by a fracture;
cascades at 132.8–122.4 ka (1.76 → 0.80) and 16.5–10.2 ka (1.75 → 0.88), one at 0.1 ka; with
erosion × 0.25 and no weakening, 8, all in the two retreats.

*At B = 0.5 (until 2026-12-02):* The record starts at R0 = 1.3 T0, above its mean relief and above anything the rock could
hold without ice, under the starting threshold (1.41): a slope held up by the glacier
(user direction, 2026-11-26). The case it is set up to show is **erosion × 0.25, weakening
0**: relief builds slowly under the buttressed threshold through the long glacials, to
1.49, and fails only where the buttressing drops (138 and 122 ka in termination II, 56 ka,
18 and 15 ka in termination I, and twice in the climate-change plunge). At the defaults
(seed 7): 70 fractures (drops 0.019–0.031) and 21 landslides, 7 set off by a fracture, the
last four in the plunge. With weakening at zero and the default erosion, 19 of 21 landslides
fall where the ice is thinning (debuttressing); weakening brings failures forward, at lower
relief.

The retreating glacier (seed 7): at the defaults 154 fractures and 24 landslides, one of them
at 122.7 ka, after the stade. Each
complete retreat brings a cascade of failures as the buttressing goes (134–122 ka, relief
1.41 → 0.81; 17–10 ka, 1.42 → 0.92; the last two, 0.98 → 0.81, with the final retreat); relief then
stands still with the glacier gone. The
returning ice fractures the rock fast, because thin ice is where buttressing changes most,
so the fracture marks crowd where the glacier re-advances; the last two failures come with
the final retreat. With erosion × 0.25 and no weakening: relief builds to 1.49, fails in a
cascade at 130–128.7 ka down to 0.83, and then only at 11.1 and 10.3 ka.

The figure keeps the frame and conventions of the seven steps: the same left, right and top
edges, axis weight and grey, the axis label (along the axis) and "Time" (38) where they stand there, curve labels
(34) at the right, the in-frame sliders at the same place, and the same strokes (2026-12-02): relief
solid, WR, in the rock's brown; the threshold solid, thin and black (WL), over the relief, drawn as the step-7 limit is (up to the cursor and
level beyond it, as it stands now) and labelled at the right; its steps down at fractures
black, 2.5 times as thick (WS = 6.25) with round caps (so the smallest is a dot), so the stress-induced weakening pops out from
buttressing (user direction, 2026-11-26, black and thick 2026-11-27, halved and round-capped later that day, 2.5 × the threshold 2026-12-02), while the jump back up at a landslide stays thin; behind both, the threshold without damage
(T0 + B·b; "Threshold without damage" hides it) in the stroke of the ice-thickness curve of the lower graph (blue, WT; a faded grey line at double weight until 2026-12-02), which it follows, so the gap is the damage standing in the
rock; the ice panel (shortening the relief axis to 700) a pale blue area with its own axis,
"200 kyr ago" and "Glacial" and "Interglacial" named under it. Blue for ice is the
one colour the seven steps do not have. Weakening and erosion rate sliders in the
frame. Embedding as `index.html`: `relief-step` or `deck:step` with `replay` (forwards:
draw it, in `dur` seconds if given) or without (from a later slide: the whole record);
clicker keys go back as `deck-key`.

**The cross-section: a glacial trough** (added 2026-11-27 at the user's direction, as the
seven steps have one). A circle of radius 150 inside the axes at the lower left, below the
relief line in both histories, shows the same history as a valley: a little over half a cycle,
from a bit left of the ridge (on the left) to a bit right of the valley axis and its glacier
(on the right), as the seven steps have it (2026-12-02; ridge to ridge with the valley in the
middle before that). The half-spacing is 1.36 radii and a full trough (T0 + B, whatever B is) spans 0.62 of
the diameter (0.62 radii and 0.46 before), so the section is drawn 2.2 times as wide and 1.35
times as tall, and its walls less steep. Rock and damage in the colours of the relief figure,
the glacier a mid blue. A reading of the state at the time cursor (`GS.glacier.sectionAt`),
with no effect on R(t). Half-section z(x), valley centre at x = 0, crest at x = 1. The surface
is the lower of two shapes, a U cut by the glacier from the floor up and a straight slope left
by landslides from the crest down:

    incision    z(x) = min( z_relict(x), z_floor + C·x² ),  z_crest − z_floor = R(t),
                C = T0 + B, the highest threshold: a full U, floor to crest, stands at it.
                The parabola is the usual shape of a glacial trough (a power law of exponent
                about 2); it is a polyline on 32 cells and the min is exact for polylines.
                As the floor goes down the U climbs the wall: the glacier oversteepens it.
                No erosion, so no incision, while the glacier is gone.
    landslide   R → R′: the crest comes down by R − R′, the floor stays. A wedge off the upper
                wall: the failure surface is a plane from the new crest down to the wall,
                z(x) = min( z(x), z_crest′ − s·(1 − x) )  for x ≥ x_cut,  s = min(S, s_tan),
                S = 1.0·C (in units of the full trough C = T0 + B per half-spacing, so the section
                draws the same at any B; 1.5 in section units at B = 0.5; 42° as drawn since the half-cycle view of 2026-12-02; 56° from 2026-11-27, when S went from 1.2 to 1.5 and the half-spacing from 0.8 to 0.62 radii, both for steeper walls), s_tan the steepest slope at which a line from the new
                crest still meets the old surface (the tangent to the trough), x_cut the
                highest point where the plane meets the old surface. Below x_cut nothing
                changes, so the floor is always a U. s < S only after a very large drop (R′
                below about 0.96); at the frictional floor, R′ = 0.7, s = 0.81 (39° as drawn),
                the gentlest slope the section can show. The debris is not kept in the
                section: it lands on the glacier and is carried away.
    ice         the glacier fills the trough to C·H(t) above the floor, so the thickest ice stands as high as the highest crest and covers the crests wherever it is thicker than the relief (before 2026-11-27: min(0.6·C·H, 0.9·R), kept below the crest);
                flat-topped
    weakening   a pale lens under the upper wall, from a quarter of the way up to the crest,
                of depth R·D/T_intact·6.75·s²(1 − s): thinning out smoothly downwards,
                thickest two thirds of the way up, where the next slab comes off
                and at most half the height above the floor (so the sound rock under it
                still rises from the valley centre)
    datum       the floor, at a fixed level in the circle (−0.45·C): erosion shows as the
                walls growing taller above the glacier
    texture     bedding drawn faintly in the rock ("Rock texture", URL `texture`, its contrast;
                0 hides it): 18 beds of uneven spacing and weight per period, folded (two
                wavelengths, the long one asymmetric), cut by three short steep faults whose
                throw dies out to their tips and sideways. Period 1.2 circle diameters, so no
                repeat is in view. It moves up at the erosion rate: offset = erosion so far
                (R(t) − R0 + the drops so far), the rock's uplift past the fixed floor; it
                stands still while the glacier is gone. Drawn, not modelled (user direction,
                2026-11-27)

(Until 2026-11-27 the failed part of the surface lingered as a thin line after each landslide;
removed as distracting.) "Cross-section" (URL `section=off`) hides it. Choices open to change: C, the parabola,
the failure slope S, the ice depth factor, the debris leaving the section, the
flat ice surface, the floor as datum.

Free navigation (2026-11-27): a click or drag inside either graph moves the time cursor there (playing carries on from it), and with the figure paused ← and → step it by 1 kyr (shift: 10 kyr); inside a deck the arrows still turn the slides. "Play slow" (key S, 2026-11-27) plays the record in 5 × the drawing time; Play and Replay return to normal speed. `?t=<kyr from the start>` opens the figure paused at that time (to look at, or point at, one
moment; the address bar then drops it).

**Where the landslide rule and the floor come from** (`py/xsection_experiment.py`, 2026-11-27,
at the user's suggestion to look at a 2D section before simplifying). There is no
across-valley tier yet (d2_across is unbuilt), so this is an exploratory script, not a
validated model: a half-section under uplift, a parabolic trough cut under the ice (asserted;
a first try with erosion ∝ ice depth² cut a V-notch, and the real pattern needs Harbor's
ice-flow solution), and Culmann wedge failures searched over toe and dip with the ice thrust
on the wedge's face (c = 0.7–1.3 MPa, φ = 35°, 3 km half-spacing, the figure's two ice
histories, with and without cohesion lost to damage). What it gave, in every run:
- failures are wedges whose toe sits at the ice surface (toe minus ice level 0.00 of the
  relief, area-weighted), on planes of 40–47°; the trough under the ice is never touched;
- most do not reach the crest (6 of 18 with damage); the largest lower relief by 10–16 %;
- relief never collapses, even with cohesion cut by 90 %: friction alone holds the slope.
Taken into the figure: the wedge off the upper wall on a plane of fixed dip, the untouched
trough, and the frictional floor. Not taken: the toe following the ice surface (the figure's
toe is where the plane from the new crest meets the wall, since the crest drop is given by the
graph), and the small size of the drops (the graph's are schematic, up to 0.5 T0).

The first version (2026-11-27, earlier the same day) drew a landslide as the relief figure
does, a straight line of equal area across the half-valley (cut = fill, debris kept), about
the mean elevation. Replaced at the user's direction: after a large drop that line was at a
very low angle (7° at the lowest relief), and the two damage lenses, pinching out at the
valley centre, left a peak of dark rock under the middle of the glacier.

Validation (`py/test_glacier_buttress.py`, 116 checks over 14 settings, three of them the
retreating glacier): relief budget R0 + E·(time with ice) − Σdrops = R_end (8e-14); relief grows at exactly E with ice and not at all without; the threshold reconstructed as
T0 + B·b − (fracture drops since the last failure) at every vertex (2e-16); each fracture
after exactly its quota of ∫|d(B·b)| (8e-15), the quota within qMean·(1 ± qJit), and drops W·q; relief never above the threshold or
below the floor; failures to max(T − d, floor) with d inside the cut-offs; W = 0 gives the
buttressed threshold exactly and only thinning-ice or erosion failures (most on thinning
ice); b saturating (b(0) = 0, b(1) = 1, rising, slope falling), and large Hs gives proportional buttressing; E = 0 relief never rises; the ice is independent of W and E; an independent
time-stepped integration converges to the exact solution at first order with the same
failure count for both histories (worst failure time 0.15 → 0.03 → 0.011 → 0.0026 kyr for
dt 0.01 … 0.00015625 with no weakening; the errors fall in steps, set by where single events
land on the step grid, so the test asks for an order ≥ 0.5 over the 64-fold refinement; the
four settings give 0.62–1.03). The retreating glacier: ice-free 127.5–125.5, 121.5–118.5 and 9–5 ka, the stade between, ice in
the late Holocene, none at the end; no fracture while the ice is gone; the threshold there at
most T0. The thick history's fingerprint is unchanged by the option. The cross-section, over the
landslides of 17 settings (the 14, and three extremes: retreating with weakening × 3, weakening
and erosion × 3, initial relief 0.2): every landslide keeps the floor and lowers the crest by
exactly R − R′ (1e-15), only removes rock, and cuts one stretch, from where the plane meets the
wall to the crest, leaving one plane at slope S or, if gentler, tangent to the trough; floor to
crest equals R(t) at sampled times (9e-16) with the floor the datum; no benches or flat floor,
and the slope into the crest never gentler than the last landslide left it; the surface rises
from the valley centre to the crest, with no notch at the centre; carving only removes rock;
the ice fills to C·H above the floor; the lens fraction is in [0, 1) and 0
without weakening; the texture's offset rises at E with ice, not at all without, and equals
E·(time with ice) at the end (1e-9). The convergence test's condition on the end relief was
loosened with the frictional floor: its error must be smallest at the finest step, not fall at
every step (retreating history: 1.2e-2 → 3.1e-2 → 2.9e-2 → 1.5e-5, an event order near the end
that coarse steps get wrong). With cohesion-limited damage and the half-of-what-is-left rule the
coarsest step (0.01 kyr) runs a different event sequence for two settings (failure count off by
one for E × 2 and the retreating history), so the count must match, and the 8-fold improvement
hold, over the three finer steps (retreating history: time error 5.4 → 0.055 → 0.0041 → 0.0015 kyr,
end relief 1.9e-2 → 6.1e-3 → 6.3e-4 → 1.7e-4). The fracture check is now: each step equals the
cohesion lost to W·q more damage, and the loss between landslides never exceeds T0 − floor. `GS.glacier.sectionFingerprint()` equals the Python line for three
settings (2026-11-27). `GS.glacier.fingerprint()` equals the Python line for
three settings (2026-11-27).

**Two more sliders (2026-12-06, roughed out at the user's request).** In the frame beside
weakening and erosion rate, and in the controls below:

    glacier sensitivity   `sens`, × 0–2 (default 1): B = sens × 1.0 T0, the buttressing at the
                          largest thickness. The whole response of the threshold to the ice
                          scales with it, and so does the fracturing (the quota is in threshold
                          units: 70 / 142 / 285 fractures at B = 0.5 / 1 / 2, thick glacier,
                          seed 7). At 0 the glacier only erodes: T = T0, no fractures. Hs is
                          not changed. The top of the relief axis is 1.1·(T0 + B) at any B: for
                          B ≤ 1 the scale is fixed, so a lower B lifts the curves' lower side
                          clear of the cross-section (user direction 2026-12-06); above, the
                          foot stays at 0.55 T0 and the scale shrinks; the section is drawn in units
                          of T0 + B, so its vertical scale moves with B.
    mid-Holocene retreat  `holo`, r in 0–1 (default 1), retreating history only (shown in the
                          frame only there): the envelope from 10 to 4.5 ka is (1 − r)·0.45,
                          0.45 being the Little Ice Age maximum at 0.3 ka (`iceKeys`). r = 1 is
                          RETREAT_KEYS as written (ice-free for 5.5 kyr); r = 0 holds the Little
                          Ice Age thickness from 10 ka to the final retreat. The last
                          interglacial is not changed. With r < 1 there is ice, so erosion and
                          fracturing, through the whole Holocene.

Checks added (`py/test_glacier_buttress.py`, now 164 checks over 21 settings, all pass): the
seven new settings (B = 0, 0.25, 2; r = 0, 0.5, 0.9; r on the thick history) through every
budget, threshold, quota and failure check and the section checks; the mid-Holocene envelope
equals (1 − r)·0.45 and nothing else moves; r = 1 reproduces the retreating history and the
thick history ignores r; r < 1 leaves no ice-free Holocene; B = 0 gives T = T0 and no fractures;
fractures scale with B; the ice does not depend on B. The earlier fingerprints are unchanged,
and `GS.glacier.fingerprint()` / `sectionFingerprint()` equal the Python lines for the nine /
four settings the test prints (browser, 2026-12-06). One test tolerance was loosened: at B = 0
the trough meets the crest exactly and the section's last point is at x = 1 − 1e-16.
Not yet decided: whether the slider should also act on the last interglacial, and the range of
the sensitivity slider.

**Loading counts for less, and a base under the section (2026-12-06, user direction).**
What prompted it: at weakening × 2.4, erosion × 0.1, sensitivity × 0.4 (retreating glacier) the
fracture steps of the last glacial were dots beside those of the penultimate one. Cause: damage
takes a share of the cohesion left (Dc = T0 − floor = 0.3), and the stress budget is far larger
than that: 7.7 T0 of buttressing change over the record at the defaults, 0.86 in the re-advance
of 118–110 ka alone, when the slope is growing more stable and cannot shed damage by failing. So
the rock was saturated (> 80 % of the cohesion gone) for 35 % of the retreating record, and
between landslides that was the model's normal state. The user's judgement: real systems
rarely reach that; cut the damage done while loading to about 20 %.

    weakening   S = ∫ w·|d(B·b)|,  w = 1 where the buttressing falls (unloading),
                w = `load` = 0.2 where it rises (loading). Quota, W and the cohesion-limited
                loss are unchanged; `load` = 1 is the rule as it was. A control below the
                frame ("Weakening while loading", 0–1), not in the frame.
                At the defaults (seed 7): fractures 142 → 94 (thick), 309 → 198 (retreating);
                landslides 21 → 20 and 23 → 24; share of the record with > 80 % of the
                cohesion lost 35 → 27 % (retreating; > 50 %: 55 → 39 %), 0 % for the thick
                glacier (> 50 %: 22 → 8 %). The retreating glacier still saturates in its
                terminations: the fall of buttressing there (1.0 T0) is three times the cohesion.
    healing     not modelled. Flagged by the user (2026-12-06) as consistent with how these
                systems are understood and worth exploring later: damage decaying with time
                (under thick, stable ice, say) instead of standing until a landslide.
    base        the section's wall is drawn SEC_BASE·T0 = 1 T0 taller than the relief on the
                graph, and C = T0 + B + SEC_BASE·T0. The rules use only differences of relief
                (checked: T0, floor and R0 raised by 9 give the same events and curves shifted
                by 9, to 1e-9), so the plotted relief can be the top of a wall that stays
                mountainous; the section now draws that. Lowest / highest drawn wall at the
                defaults: 0.62 (retreating; 0.42 without the base), 0.72 (thick; 0.57). The
                value 1 keeps the changes easy to see (user: "retain some drama"). Drawing
                only; angles as drawn are unchanged (slopes are in units of C).

Checks (201, all pass): five more settings (load 1, 0, 0.5 and the user's screenshot) through
every check; the fracture-quota check weights rises by `load`; `load` = 1 reproduces the two
fingerprints of before the change; `load` = 0 gives no fracture while the buttressing rises;
fracture counts equal (falls + load × rises) / mean quota; the shift invariance above; the
section's height equals R + base. The time-stepped reference has a fifth, finer step
(0.0000390625 kyr) and is judged over the three finest: with loading discounted its two
coarsest steps run a different sequence for the retreating history (23 landslides for 24); it
converges to the exact solution at first order for all four settings. Browser fingerprints
equal Python's for the nine / four printed settings (2026-12-06).

**Replay in the frame, Copy for a deck (2026-12-06).** A "↻ Replay" button sits in the frame,
right of "Time" and level with the sliders, so a slide (`?embed=1`) can redraw the record after
the sliders have been moved (hidden with "Sliders in frame"; not in the saved SVG). Under the
frame, "Copy for a deck" puts `{"type": "live", "src": "live/geomorph_sandbox/relief_limit/glacier.html?embed=1&…"}`
on the clipboard with every setting that differs from the defaults, for pasting on a slide in
the deck editor (decks that hold a copy of the page; no size, so the editor fills the slide).
The paste itself has not been tried in the editor.

**Typical interglacial retreat; "Time" centred (2026-12-06, user direction).** The mid-Holocene
retreat slider (`holo`, above) became "Typical interglacial retreat" (`igr`, r in 0–1, default
1) and sets all three natural retreats of the retreating history alike, not the last,
anthropogenic one: the envelope from 128 to 125, 122 to 118 and 10 to 4.5 ka is (1 − r)·0.45
(0.45 the Little Ice Age maximum), and the stade at 123.5 ka stands r·0.28 above that, so it
keeps its 0.28 at r = 1 and fades into the level at r = 0 (my choice; the alternative was to
leave it at 0.28, a dip below the level for r < 0.38). The final retreat ends at H = 0 for any
r. A page opened with the old `?holo=` takes it as `igr`. Checks (202, all pass): the envelope
in the three retreats and at the stade; the glacials, the Little Ice Age maximum and the final
retreat unchanged; r = 1 reproduces the retreating history; for r < 1 there is no ice-free
time at all (12.5 kyr at r = 1) and the ice in each retreat thins as r grows. Browser
fingerprints equal Python's for the three `igr` settings printed and the defaults.
The "Time" label moved from the right end of the slider row to the middle of the axis, between
the stage labels and the sliders (34 px); the slider row moved down 17 px to make room, and the
retreat slider is wider (22 cqw) for its longer name.

**Landslide size (2026-12-06, user direction).** A setting below the frame, with no slider in the
frame (it was there for one deploy; the user wants it constant while presenting and set from
the deck editor's Settings… panel, which reads the controls below the frame): `size`,
× 0.2 to × 3, default 1. It multiplies the range the landslide sizes are drawn from, d from the
power law on size·[dMin, dMax] = size·[0.05, 0.5] T0, and nothing else: the ice, the fracture
quotas and the order of the random draws are as before, and size = 1 is the model as it was.
The cap is not scaled: a landslide still takes at most half the relief above the frictional
floor (dFrac), so large sizes are cut short on a low wall and the slider saturates towards its
upper end (the largest drop is 0.40, 0.53, 0.56 T0 at × 1, 2, 3, thick glacier). The lower end
stops at × 0.2 because d = 0 would never clear a failure (the model keeps size above 0.01).
Landslides over the record, thick / retreating: 70 / 77 at × 0.2, 39 / 40 at × 0.5, 20 / 24 at
× 1, 11 / 14 at × 2, 9 / 12 at × 3; mean drop 0.037 to 0.31 T0 (thick). Checks (228, all pass):
the general checks on four size settings; size = s gives the fingerprint of dMin, dMax scaled
by s; fewer and larger landslides as size grows, in both histories. Browser fingerprints equal
Python's for three size settings and the defaults.

**Landslide size does not scale with relief (2026-12-06, user direction).** The user: the
limit to how high the mountain can stand varies, and a mountain that passes it may fail big;
the figure had large failures under thick ice and mostly tiny ones with no ice, which is
wrong. The cause was the rule of 2026-11-27, R ← max(T − d, floor + (1 − dFrac)·(R − floor)):
with no ice the threshold is at most 0.3 T0 above the frictional floor, so the floor and the
half-of-what-stands-above-it cap cut the drops short there and nowhere else. The rule is now
R ← T − d: the drop is the size drawn, at any relief, ice or damage. The floor remains what
damage cannot take (Dc = T0 − floor, so T ≥ floor + B·b); relief can now go below it, to
floor − size·dMax at the lowest (0.2 T0 at × 1), and the graph's foot follows where it does.
`capped = 1` (model only, no control) is the old rule. Over 40 seeds of the retreating
history, the mean drop with little or no ice (H < 0.2) against that under thick ice (H ≥ 0.6):
0.133 against 0.132 T0 now, no drop cut short; 0.109 against 0.133 before, 107 cut short. The
default thick record is unchanged (the cap never bound there); the default retreating record
has 22 landslides for 24. The numbers under "Landslide size" above were taken with the old
rule: the upper end no longer saturates (× 3: 8 landslides in either history, the largest
0.84 T0 against 0.56). Checks (249, all pass): every drop is the size drawn (more only where a fracture
stepped the threshold below the relief); relief never below floor − size·dMax; capped = 1
reproduces the earlier fingerprints; the comparison by ice above. The time-stepped reference
for the default retreating history now agrees only at its finest step: a landslide falls
0.0002 kyr before a fracture, and a coarser step takes them in the other order and loses a
later landslide; a retreating history without such a tie (seed 5) converges at every step and
carries the order check. Browser fingerprints equal Python's.

**Landslides trimmed at the foot of the graph (2026-12-07, user direction).** So that the
vertical axis never has to rescale (it followed the lowest relief for one deploy), a drop that
would take relief below the foot of the graph is trimmed there:
R ← max(T − d, min(Rmin, T − size·dMin)), Rmin = the foot of the relief axis + 0.05 T0 (0.6 T0
at B ≥ 1, the model's default; the figure passes its own, lower for B < 1, where the axis has
more room below: 0.05 T0 at × 0.5). The inner min keeps every landslide at least the smallest
size, which also rules out a zero-drop failure; it can take relief below Rmin only where the
threshold is within size·dMin of it (size above × 2 at B ≥ 1), and then to the foot of the
axis at the lowest (× 3). This is a display limit in the model, not physics; `Rmin` far below
is the untrimmed rule. Over 40 seeds of the retreating history at × 1: 13 landslides trimmed
(of 347 with little or no ice and 190 under thick ice), mean drop 0.131 against 0.132 T0;
relief never below 0.6 T0 at × 1 or × 2. The default records (thick and retreating) are
unchanged. Checks (270, all pass): the rule at every failure; an untrimmed drop is the size
drawn and a trimmed one at least the smallest size; relief never below Rmin (or floor −
size·dMin where that is lower); Rmin far below reproduces the fingerprints of 2026-12-06; the
shift test shifts Rmin too. Browser fingerprints equal Python's.

**Fracture marks fade out at zero weakening (2026-12-07, user direction).** Drawing only: the
heavy marks on the threshold are drawn at an opacity of weakening / 0.25 (full from × 0.25 up)
and not at all at × 0, where each fracture takes nothing off the threshold and showed as a
dot. The model still counts the fractures (they depend on the ice, not on W); the readout
below the frame still gives their number.

**Erosion rate slider exponential (2026-12-07, user direction).** The in-frame slider's travel
u in 0–1 is the logarithm of the rate: E = 0.02·150^u (× 0.02 to × 3, × 1 at u = 0.78), to two
significant figures, so it is finer the lower the rate and never reaches zero. The quantity,
its name in the address (`erosion`, the multiple itself) and the control below the frame are
unchanged in kind, so saved addresses and the deck editor's Settings… panel read as before;
the control below the frame stays linear, now from 0.02 (it was 0) in steps of 0.01. An address
with `erosion=0` is read as 0.02. The model still takes E = 0 (checked in Python).

Asserted, open to change: the ice envelope and fluctuation amplitude; B = 1 (now a slider) and the
saturating form with Hs = 0.3; that the stress change is the change in buttressing alone (no
lag); the near-fixed quota (0.025 ± 25 %) and W = 1; damage
removed by any landslide; relief growth by erosion only (no uplift, no fluvial phase).
