# Buttressed valley wall (`d2_across/buttress.html`)

First d2_across content (2026-11-28): a rough-out of how glacial buttressing affects three
rigid failure modes of a rock valley wall. Limit equilibrium only. Nothing evolves; the
ice surface is a slider, and the FS-ice row shows every ice level at once. (A "Deglaciate"
button that swept the ice down was removed 2026-11-28 at the user's request: not informative.)

Files: `d2_across/buttress_model.js` (model, no DOM), `d2_across/buttress_app.js` (UI),
`py/buttress.py` (mirror), `py/test_buttress.py` (60 checks). The browser fingerprint
`GS.buttress.fingerprint()` equals `python3 py/buttress.py`:

```
1.012359 1.132213 0.757863 | 1.127599 1.373328 0.866432 | 1.127599 1.313610 0.866432 | 4.172965 2.628467 10.000000 | 1.012359 1.164948 0.757863 | 1.646329 2.000829 1.079914 | 1.280834 1.503837 0.873134 | 4.172965 3.960996 10.000000 | 38.137051 44.592749 23.091765 | 373430.1238 750879.2290 6755032.3397 0.000087
```
(planar, rotational, toppling FS at (z_i, f_w) = (0, 0), (300, 0), (300, 0.8), (650, 0.5),
defaults: first the critical (searched) surfaces, then the fixed default landslide; last,
the angles tune(p, 2.5) finds: beta, chord angle, psi_b; last, equalize() over c_j, c_m,
sigma_t to FS 3.0, the solution and its error.)

## The page: small multiples (2026-11-28, the user's design)

The page uses Tufte-style small multiples in three columns, in the user's order:
**flexural topple**, **rotation**, **translation**.

Each column has:
- a to-scale section, the same in all three columns
- FS against the ice surface (0 to 1.3 H_w)
- FS against the water pressure at the current ice

In every panel the column's own landslide is a dark line and the other two are grey, for
reference. The panels have range-frame axes and a dotted FS = 1 line. Labels are direct,
with no legend and no frames. The current state is a dot, red below FS 1, and the column
title carries the current FS.

The shared parameters sit on the right: wall height, face angle, rock density, ice surface
and water pressure. Each column's own parameters sit below it, with its tuned angle first.
The rotational landslide is now set by its chord angle, and the entry distance follows from
it, so all three tuned parameters are angles.

The critical-surface switch and the "ice-free critical" button are no longer on the page.
The model still has both (`surf: "critical"`); the user's base case is the fixed landslide.

**Save SVG and methods page (2026-11-28).** "Save SVG" writes the three columns as one
SVG figure: each live section and panel is nested with its own viewBox under the column title
and subtitle, with the row captions, the page's text styles inlined, the invisible hover
targets removed, and a line of the parameters at the foot. `GS_buttress_svg()` returns the
string without downloading. `d2_across/buttress_methods.html` holds the full methods:
equations (1)–(13), numerics, the validation table, assumptions and references.

The references were checked by a web-search pass on 2026-11-28 and no errors were found,
though search confirmed few of them directly. DOIs were added where found. Two remain open:
McColl et al. (2010) pages 467–474 are unconfirmed, and Goodman & Bray's 1976 conference
proceedings were printed in 1977. Kos et al. (2016) is cited "et al." because its full author
list was not confirmed.

**One friction angle (2026-11-28, the user's request).** One φ, on the shared panel, sets
the friction angle in all three modes: φ_j (joint), φ_m (rock mass), φ_d (column faces) and φ_p
(column bases). The default is 35°, where the earlier values were 35°, 40° and 33°. The
equalizer treats "phi" as one variable. With the rock mass at 35° instead of 40° (cohesion
still 400 kPa), the rotational landslide retunes to its steep root at chord 44.59°, entering
8.65 m behind the crest; its steep branch tops out at FS 2.58. Toppling retunes to
ψ_b = 23.09°. δ = 80° meets Goodman's test exactly (90° − 45° + 35°). At φ = 33° the steep
rotational root disappears.

Deglaciation at the defaults (f_w 0.8):

| z_i (m) | topple (flexural) | rotation | translation |
|---|---|---|---|
| 600 | 2.50 | 2.50 | 2.50 |
| 450 | 1.09 | 1.96 | 1.70 |
| 300 | 0.87 | 1.50 | 1.28 |
| 150 | 0.79 | 1.24 | 1.08 |
| 0 | 0.76 | 1.16 | 1.01 |

**Locks and Equalize.** Every lockable slider has a locked/free toggle. Equalize varies the
free parameters, within their slider ranges, until the three FS agree at the matching ice
level: either the crest (fully buttressed) or the current ice. With the target FS locked
they must equal it; with it free they need only agree with each other.

By default only the three tuned angles are free. Equalize over them reproduces the angle
scan of `tune()` to 0.001° (tested).

The algorithm (`equalize()` in the model and in `py/buttress.py`) is Levenberg–Marquardt:
- variables scaled to [0, 1] by their bounds and clamped there
- forward-difference Jacobian
- a weak pull back to the starting values, with weight decaying to zero, which picks the
  smallest change when the problem is underdetermined

It is local and does not cross a minimum of FS. For example, target 3.0 with the angles
free cannot be reached on the steep rotational branch, which tops out at about 2.97 before
the circle would enter at the crest; it stops at the bound and the page reports the miss.

**Flexural default.** The toppling column defaults to the flexural mode (the user's
"flexural topple"), with σ_t = 1 MPa and t = 15 m. Its base angle is tuned to ψ_b = 23.59°
for FS 2.5 at full ice. Deglaciation looks much like block toppling: FS 0.71 with no ice,
and below 1 once the ice drops under about 450 m. Switching to block mode does not retune;
press Equalize.

## Hiding the controls, and a slide in a deck (2026-11-28, the user's request)

**Hide controls** (button, or key H) leaves only the title and the three columns; a faint
"controls" button at the top right (or H) brings them back. **Show** picks the rows: section,
FS against ice, FS against water (`rows=all`), without the water row (`rows=ice`), or the
section alone (`rows=sec`). Both are kept in the URL (`ui=figure`, `rows=…`) but are not
model parameters: Reset, Equalize and the sweeps ignore them.

**Embedding.** `buttress.html?embed=1` (or any framing of the page) is a slide in a deck of
the Presentation project. The page keeps a fixed layout width (1180 px, 1480 px with the
controls) and is scaled to fit the frame, centred, so its text grows with the slide; the
background is white. It speaks the deck's protocol, `ui/deck-embed.js` (a copy of
`Presentation/lib/deck-embed.js`, whose header is the specification): the view is this page's
query string without the "?", sent as `deck:state` after every change and applied when the
deck sends one. A view that differs from the one shown only in the ice surface is reached by
moving the ice (ease in-out, up to 2.5 s for the full range), so a slide's steps can thin or
thicken the glacier; any other change cuts. Arrows, PageUp/Down, E and M go to the deck; H
shows the controls inside the frame, for the deck editor's Use. Controls are hidden in a frame
unless the view says `ui=full`. A view string may be partial (`zi=0&rows=ice`); what it leaves
out takes the defaults.

**Copy for a deck** puts this view on the clipboard as a live element, `{type: "live", src:
<this page>?embed=1&<view>, states: [<view>], x: 0, y: 0, w: 1920, h: 1080}`, with the
controls hidden. Paste it on a slide in the deck editor; pasting another view onto the selected
figure adds it as the next step. `src` is the address the page was opened from, so copy from
the site's page (landslidescience.org/models/buttressed-failure-style/, below): decks frame
that one public copy. (A copy inside each deck's folder via `Presentation/tools/sync_live.sh`
was tried and dropped the same day in favour of `/models/`; it would be the route only if a
deck must work offline.) The script tags carry
`?v=2` so a deck or browser holding an old `ui/urlstate.js` cannot pair it with the new page
(the shared file gained `read(search)` and `query(state)`).

Tested 2026-11-28 in `Presentation/tools/embed_test.html` (16:9 frame), from the sandbox server
and from the deck's synced copy: `deck:ready` on load, an animated step from 300 m to 600 m
and to 0 m, the view sent back, fingerprint equal to Python's. Not tested: the deck editor's
paste and Use, a 4:3 slide (the page should fit by height), a published deck.

## A QR code of the view, and a phone layout (2026-11-28, the user's request)

**QR code** (button under the view tools; *QR* on a phone): a dialog with a QR code of a
link to the current view, the link itself, *Copy link* and *Save SVG*. The link carries only
the values that differ from the defaults (`url.query(state, true)` in `ui/urlstate.js`;
`read()` fills in the rest), so the default view is the bare address and the code stays
coarse; the controls' visibility is left out. The dialog is `ui/qr.js` (shared, any tier can
call `GS.ui.qr.show(url)`); the encoder is qrcode-generator 1.4.4 (MIT) from cdn.jsdelivr.net,
error correction M. A link to localhost or a file is flagged, since a phone cannot open it.
Checked: a code decoded by the browser's BarcodeDetector returns the exact link.

**Phone** (`body.mobile`): a screen under 700 px wide, or a touch screen under 500 px tall
(a phone held sideways); `?mobile=1` / `?mobile=0` force it (not kept in the URL); never in
an embed. The user found the full page loads on a phone but the text takes over and the
subtitles of different lengths push the figures down by different amounts. A first try (one
combined FS-ice plot over stacked sections) was dropped: the user wants the small-multiple
grid kept, small, since the graphs are simple enough to read at that size. So on a phone:
- the title and one sentence with a Methods link, nothing else above the figure;
- the same 3 × 3 grid; short titles (Topple, Rotation, Translation) with the FS under them,
  no subtitles, so every row lines up; one caption per row, running across the columns;
- the FS plots drawn in a 160-wide frame instead of 340 (about twice the text size on
  screen), with fewer ticks (0 / crest; dry / float); no labels in the sections;
- every control below the figure, to scroll to: the readout, the shared controls, each
  landslide's own parameters (the same nodes, moved under the shared ones, and back on a
  wide screen), Equalize;
- fixed at the foot of the screen: the ice surface and water sliders, Reset and QR.
Save SVG, Hide controls and Copy for a deck are hidden on a phone.

**Reset to defaults** (2026-11-29, the user's request): one full-width button directly above
the controls, on both layouts (it was a small *Reset* in the top button row, hidden on a
phone). Every parameter, lock and the Equalize settings go back to the defaults; the view
(rows, controls shown or hidden) is kept. The phone's bar at the foot keeps its own Reset.

## Published at landslidescience.org/models/buttressed-failure-style/ (2026-11-28)

The user chose the site path `/models/` for sandbox models and the name
`buttressed-failure-style` for this one. `publish/to_site.py buttressed-failure-style` writes
the model into the site checkout (`~/Claude_projects/landslidescience/modelpages/site/<name>/`)
from the committed sandbox (git HEAD; it refuses uncommitted files): `index.html` (this page),
`methods.html`, the two scripts and the `ui/` files it loads, with the tier navigation replaced
by links to `/models/` and to the source on GitHub at that commit (`SOURCE.json` records it).
The site then needs its own commit, a test in its dev server, and the user's go-ahead to push
and deploy (its `docs/MODELS.md`). A deck frames the site's copy with `?embed=1`, so one copy
serves every deck; "Copy for a deck" on the site's page gives that address.

## Equal FS when fully buttressed (2026-11-28, the user's request)

All three fixed surfaces toe out at the base of the wall. Each mode's failure angle is tuned
so that its FS is the same with the ice up to the crest (z_i = H_w, at the current water
fraction). The angles are:
- planar: the joint dip β
- rotational: the chord angle from the toe to the entry point, set through the entry
  distance at fixed depth
- toppling: the base angle ψ_b

`tune(p, target)` scans each angle for every crossing of FS = target, takes the crossing
nearest the current angle and bisects. FS is not monotonic in the angle. Planar FS at full
ice bottoms out at about 2.12 near β = 32°, and rotational at about 1.92 near a chord of 36°
(at the defaults).
Lower targets therefore have no planar or rotational solution, which the page reports.

**Default conditions (user, 2026-11-28):**
- face angle α = 45°
- water at 80 % of the ice overburden at the foot (f_w = 0.8)
- toppling joints dipping δ = 80° into the slope, which meets Goodman's kinematic condition
  δ ≥ 90° − α + φ_d = 78°
- no tension crack, for simplicity: the planar joint runs from the toe to the bench, and
  the crack controls are hidden (still settable through the URL)
- the steep root for each angle (agreed with the user)
- the page opens with the ice at the crest (z_i = H_w = 600 m), the state the angles were
  equalized at, so all three columns open at FS 2.5 (user, 2026-11-28; it was 300 m)

The angles, tuned to 2.5 and kept to two decimals, are β = 38.14°, entry 61 m behind the
crest (chord 42.24°) and ψ_b = 18.90°. FS at full ice is then 2.500, 2.499 and 2.501. On the
page, a target slider and a "Tune angles" button redo this for any setting.

Planar (β ≈ 28.7° or 38.1°) and rotational (chord ≈ 29° or 42°) each have two roots; the
gentler ones are stable with no ice. With δ = 80°, toppling FS at full ice rises
monotonically with ψ_b (1.15 at 10.5°, 3.1 at 20°), so its root is unique. The base at
18.9° is long: it reaches the bench about 1750 m out, and the section widens to show it.

The three then deglaciate differently (f_w = 0.8):

| z_i (m) | planar | rotational | toppling |
|---|---|---|---|
| 600 | 2.50 | 2.50 | 2.50 |
| 450 | 1.70 | 1.96 | 1.05 |
| 300 | 1.28 | 1.56 | 0.82 |
| 150 | 1.08 | 1.35 | 0.73 |
| 0 | 1.01 | 1.29 | 0.67 |

Toppling loses its stability first and fastest, failing below about 460 m of ice. On the
45° wall, planar ends at the margin (FS 1.01 ice-free) and rotational stays stable (1.29) at
these strengths.

Earlier defaults (α 45°, δ 70°, ψ_b 31.07°, tension crack on but inactive) had toppling
failing only below about 150 m of ice, and failed the kinematic test.
The first-draft table (α 60°, f_w 0.5, β 37.3°, chord 51.7°, ψ_b 35.2°) had toppling below 1
from 450 m of ice down, and planar and rotational near 0.95 ice-free.

## Fixed or critical surface (changed 2026-11-28 at the user's request)

**Fixed (default, the base case):** one presumed landslide per mode, and the ice is varied
around it, from burying it to leaving it fully exposed. The user's reasoning: you presume a
failure surface and change the ice; re-searching the surface at every ice level answers a
different question. The geometry is set by sliders:
- planar: daylight height z_e and crack distance behind the crest
- rotational: exit height, entry distance behind the crest, and sagitta/chord
- toppling: toe height

The geometry was first set to the ice-free critical surfaces, rounded (the angles have since
been tuned; see above): all at the toe, crack 170 m, entry
110 m. The exception is the circle, deepened from sagitta 0.05 to 0.10 so it reads as
rotational (ice-free FS 0.934 against 0.924). The button "Fixed = ice-free critical" resets
all of them from a search at z_i = 0. A fixed circle that leaves the face too steeply is
reported as inadmissible (Bishop's m_θ < 0.2), not given an FS. At the defaults this
happens from about sagitta 0.2.

**Critical:** every mode is re-searched at every ice level (the first draft's behaviour).

## Geometry

Section (x, z) per unit width. Valley floor z = 0 for x < 0; the face rises from the toe
(0, 0) at α to the crest (H_w / tan α, H_w); a flat bench behind. Rock is
z ≤ min(H_w, x tan α), x ≥ 0, a convex set, so clipping any body by the two half-planes is exact.

## Loads (asserted vs computed)

| Load | Rule | Status |
|---|---|---|
| weight | ρ_r g A at the centroid | computed |
| buoyancy | ρ_w g A_sub upward at the centroid of the part below z_w | computed |
| water level | z_w = f_w (ρ_i/ρ_w) z_i; f_w = P_w/P_i at the foot of the wall | asserted (f_w) |
| ice stress | σ_i = ρ_i g (z_i − z), cryostatic, deviatoric stress and drag neglected | asserted |
| buttress | p_e = max(0, σ_i − ρ_w g (z_w − z)_+) normal to every exposed rock edge, inward | computed |

**Why buoyancy replaces the base, crack and face water forces.** The water permeates the rock
freely and is hydrostatic, so the pore pressure on the closed boundary of any rigid body
integrates to its buoyancy. In total stress, the face carries σ_i = p_w + p_e. Splitting it
that way leaves buoyant weight plus p_e on the exposed edges plus effective contact forces
on the internal surfaces. Tests check this against explicit total-stress calculations: a
planar block with U on the base, and Bishop with pore pressure u on each slice base. Both
agree within 2×10⁻⁴.

**p_e is the glaciological effective pressure on the wall.** At flotation (f_w = 1) it is
zero at the foot but grows upward as (ρ_w − ρ_i) g z up to z_w, because water pressure falls
off with height faster than ice pressure does. Above z_w the full overburden acts.

An edge counts as exposed only if both ends **and its midpoint** lie on the ground. A basal
plane from the toe to the bench has both ends on the ground and must not be loaded; this
was a bug in the first draft. The p_e integral is exact: each edge is split at z_i and z_w,
and each linear piece's resultant is placed at its centre of pressure.

## Modes

FS is a strength reduction throughout: c, tan φ and σ_t are divided by the same F.

- **Planar.** A rigid block on a joint dipping β, daylighting at z_e, with a vertical
  tension crack (optional). FS = (c_j L + N′ tan φ_j)/T, with T and N′ the resultant
  resolved along and normal to the joint. Search: 40 daylight heights × 30 crack positions.
- **Rotational.** A rigid circular body in the rock mass, solved by Bishop's simplified
  method with external loads. Vertical load components go into each slice's normal force;
  all components go into the moment M_d about the centre.
  F = R Σ[(c b + W′_v tan φ)/m_θ] / M_d. Circles with m_θ < 0.2 are rejected. Search: 12
  exits on the face × 12 entries on the bench × 8 sagittas. Slice boundaries include the
  crest.
- **Toppling, block** (Goodman & Bray 1976). Columns lie between joints dipping δ into the
  slope, on cross-joint bases stepping up at ψ_b, and are clipped to the real ground, so
  their tops follow the face and bench. The sweep runs top-down. Each column takes the
  larger of its toppling requirement (moments about the downslope base corner) and its
  sliding requirement; failure when P_0 > 0. Every load, weight included, enters through
  generic resultants and moments: the tests reproduce the textbook terms
  (W/2)(y sin ψ − Δx cos ψ) and −W sin ψ, −W cos ψ. The contact on each column face is at
  the top of the shorter side. The toe height is searched at 12 levels.
- **Toppling, flexural** (after Aydan & Kawamoto 1992, derived here, not copied). The base
  is intact rock: moments are taken about the base centre, against the section capacity
  M = (σ_t + N/t) t²/6, with N from the force balance normal to the base. There is no base
  sliding. Result:
  P_{n−1} = [τ_O + (t/6)F₂ − σ_t t²/6 + P_n(M_n − (2t/3) tan φ_d)] / (L_n + (t/3) tan φ_d).
  For tall columns this comes out *weaker* than block toppling. The elastic section resists
  with N t/6 where a rigid corner pivot resists with N t/2, and σ_t t²/6 is small against
  the weight moments of 100 m columns.

## What the defaults show

Fixed landslides at the current defaults: see the table above.

Critical surfaces (the switch). These notes are from the first draft: α 60°, f_w 0.5,
β 38° (φ_j 35°, c_j 100 kPa), rock mass φ 40°, c 400 kPa, toppling δ 70°, ψ_b 30°, t 15 m.

- **Partial ice barely helps.** The critical surface of every mode climbs to start just
  above the ice surface, where the wall carries no buttress. FS rises steeply only once the
  ice nears and covers the crest. This illustrates the trimline: buttressing the lower wall
  does not stop failure of the bare wall above it.
- **Water cuts the buttress.** Under 700 m of ice, f_w from 0 to 1 drops FS from about 2.8
  to about 1.1 (planar), 3.2 to 1.2 (rotational) and 2.7 to 0.65 (toppling, back to its
  ice-free value).

## Open, for the user


- Rotational circles exit only on the face, not through the valley floor.
- Only one joint set per mode. Real walls combine sets, and planar search over β is not
  done.
- The ice is a static load. No drag of flowing ice, no time-dependent debuttressing, no
  stress-release damage (the relief_limit glacier slide asserts those).
- The flexural form is our own derivation. Check it against Aydan & Kawamoto's equation
  before using it for numbers.
