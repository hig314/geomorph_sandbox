/*
 * relief_limit/glacier_app.js — the stand-alone 16:9 slide "Glacier buttressing": relief and
 * threshold over the last 200 kyr, with ice thickness in a thin panel below. Depends on
 * relief_limit/glacier_model.js, core/noise.js, ui/*.js (window.GS) and d3 v7.
 *
 * Same conventions as app.js: one SVG with a fixed 1920 × 1080 viewBox styled by attributes
 * only (Save SVG is self-contained); the model is solved once per parameter change
 * (GS.glacier.simulate, exact) and the animation moves a time cursor tc across it, revealing
 * relief, threshold and ice together. Sliders in the frame: weakening, erosion rate, glacier
 * sensitivity (B) and, for the retreating glacier, typical interglacial retreat (2026-12-06).
 */
(function () {
  "use strict";
  var GS = window.GS, GL = GS.glacier;

  // The frame of app.js (X0, X1, Y1, labels, line weights, slider row) with the relief axis
  // shortened to make room for the ice panel between it and the slider row.
  var W = 1920, H = 1080, X0 = 130, X1 = 1590, Y0 = 700, Y1 = 90, IY0 = 900, IY1 = 760, HMAX = 1.15;
  var THEMES = {
    light: { bg: "#ffffff", ink: "#1a1a1a", axis: "#9a9a9a", text: "#555555", ice: "#3f7cb0", iceFill: "#d5e5f2", rock: "#9c7b60", weak: "#e2d6c6", secIce: "#a9cbe8", tex: "#5c4636" },
    dark:  { bg: "#111111", ink: "#f2f2f2", axis: "#777777", text: "#b8b8b8", ice: "#86b8e0", iceFill: "#1f3547", rock: "#a8896f", weak: "#efe6d8", secIce: "#4f7fa8", tex: "#4a3d33" }
  };
  // The cross-section (as app.js): a circle inside the axes at the lower left, below the relief
  // line, showing the glacial trough whose relief the graph plots (GL.sectionAt): a bit over
  // half a cycle, as app.js has it, from a little left of the ridge (on the left) to a little
  // right of the valley axis and its glacier (on the right); the half-spacing is SEC_W radii,
  // centred on the circle. The highest threshold plus the base relief, T0 + B + SEC_BASE·T0 (a
  // full trough; GL.secC), spans SEC_FILL of the diameter. Rock and the damage lens in the relief figure's colours (the rock's brown is the
  // relief line's), the glacier a mid blue so it reads on the rock.
  var SEC_R = 150, SEC_X = 130 + (1590 - 130) * 0.175, SEC_Y = 700 - 150 - 14, SEC_W = 1.36, SEC_FILL = 0.62;
  // Line weights and colours, shared with app.js: relief WR (1.3 × WT) in the rock's brown; the threshold
  // thin (WL) and black, drawn over the relief; its steps down at fractures 2.5 times as thick
  // (WS). Axes and circle outlines WT.
  var REL_SPAN = 1.65, WT = 4, WR = 1.3 * WT, WL = 2.5, WS = 2.5 * WL, FONT = "Helvetica Neue, Helvetica, Arial, sans-serif";
  var W_REF = GL.DEFAULTS.W; // weakening at "× 1"
  var B_REF = GL.DEFAULTS.B; // glacier sensitivity at "× 1"
  function igrFmt(v) { return v >= 1 ? "ice-free" : v <= 0 ? "none" : Math.round(100 * v) + " %"; }
  // glacial stages, labelled under the ice panel's time axis: [age at the label, text, anchor]
  var PHASES = [[155, "Glacial", "middle"], [123, "Interglacial", "middle"], [62, "Glacial", "middle"], [0, "Interglacial", "end"]];

  // ---- Methodology text (same helper as app.js) -----------------------------
  function M(title, eqs, text, src, tag) {
    var h = "<h4>" + (tag ? '<span class="tag ' + tag + '">' + tag + "</span>" : "") + title + "</h4>";
    (eqs || []).forEach(function (e) { h += '<span class="eq">' + e + "</span>"; });
    if (text) h += "<div>" + text + "</div>";
    if (src) h += '<div class="src">' + src + "</div>";
    return h;
  }
  var SRC = "relief_limit/glacier_model.js · py/test_glacier_buttress.py";
  var m = {
    weak: M("Weakening", ["stress change since the last fracture = change in buttressing:  S = ∫ w·|d(B·b)/dt| dt,   w = 1 while it falls (unloading),  w = " + GL.DEFAULTS.load + " while it rises (loading; the control below)", "fracture when S reaches q,  q = 0.025 × (1 ± 0.25, uniform):  D ← D + W·q", "W = (slider) × " + W_REF + ",   T = T<sub>0</sub> − D<sub>c</sub>·(1 − e<sup>−D/D<sub>c</sub></sup>) + B·b(H),   D<sub>c</sub> = T<sub>0</sub> − floor"],
      "How much the rock beside the glacier is weakened by changes in the support the ice gives it. Every change in buttressing changes the stress in the rock: a fall (the ice thinning, the wall losing support) counts in full, a rise (the ice thickening against the wall) for a fifth as much, since loading presses the rock together and does far less damage than unloading (Weakening while loading, below). The change accumulates until the rock fractures, after a nearly fixed amount, and the threshold then steps down by W times that amount. So the steps are small and regular, and they follow the buttressing: frequent where the ice is thin and its support changes fast (the terminations, the interglacials, the final plunge), rare under thick ice, whose fluctuations hardly change the support. The damage stays until a landslide removes the damaged rock, after which the threshold is back to its buttressed value. At × 1 the threshold loses as much to damage as the buttressing has fallen (plus a fifth of what it has risen) since the last landslide, until most of the cohesion is gone: each fracture takes a share of the cohesion that is left, so the steps shrink as damage builds up and are large again after a landslide. At zero the threshold is set by buttressing alone and failures come only where erosion reaches it or the ice thins under the relief; raise it and failures come earlier, at lower relief, and more of them are set off by a fracture. The heavy marks on the threshold are the fractures; they fade out as the slider nears zero (below × 0.25) and are not drawn at zero, where a fracture takes nothing off the threshold.", SRC, "asserted"),
    load: M("Weakening while loading", ["S = ∫ w·|d(B·b)/dt| dt,   w = 1 where d(B·b)/dt < 0,   w = (slider) where d(B·b)/dt > 0"],
      "How much a rise in buttressing (the glacier thickening against the wall) counts towards fracturing, as a share of what an equal fall counts. At 1 loading and unloading damage the rock alike, the rule until 2026-12-06: the rock then arrives at each glacial maximum with most of its cohesion already gone, from the advance alone, at a time when the slope is growing more stable and cannot shed the damage by failing. At the default, 0.2, an advance does a fifth of the damage of a retreat of the same size, and fracturing is concentrated in the terminations and the downward half of the glacier's own fluctuations. At 0 only unloading fractures the rock. There is no healing: damage stays until a landslide removes the rock (flagged for later).", SRC, "asserted"),
    erosion: M("Erosion rate", ["dR/dt = E = (slider) × " + GL.DEFAULTS.Eref + " T<sub>0</sub> per kyr"],
      "Glacial erosion deepening the valley and so raising the relief of its walls, at a constant rate wherever there is ice: the whole record for the thick glacier, and not while the retreating glacier is gone (relief then stands still). At the default, relief would grow by 2.4 times the ice-free threshold over the 200 kyr if nothing failed. Faster erosion brings relief up to the threshold sooner after each landslide, so failures are more frequent and relief stays close to the threshold; at the lowest rates relief hardly grows, and only the thinning ice or fracturing fails the slope. The slider in the frame is exponential: equal travel multiplies the rate by the same factor, from × 0.02 to × 3 (× 1 a little past three quarters of the way), so it is finer the lower the rate and never reaches zero. The control below the frame is the same quantity on a linear scale.", SRC, "asserted"),
    size: M("Landslide size", ["R ← max(T − d,  min(R<sub>min</sub>, T − d<sub>min</sub>)),   R<sub>min</sub> = foot of the graph + 0.05 T<sub>0</sub>", "d from a power law (exponent 1) on (slider) × [" + GL.DEFAULTS.dMin + ", " + GL.DEFAULTS.dMax + "] T<sub>0</sub>"],
      "How much relief a landslide takes. When relief meets the threshold the slope fails and relief drops to d below the threshold; d is drawn from a power law, so small landslides are common and large ones rare, and the slider multiplies the whole range (at × 1, 0.05 to 0.5 of the ice-free threshold). Larger landslides leave relief further below the threshold, so erosion takes longer to bring it back and failures are fewer: about 70, 20 and 8 over the record at × 0.2, × 1 and × 3 with the thick glacier. The size does not depend on how much relief there is, on the ice or on the damage: a wall that passes its limit may fail big whether it stands high against thick ice or low with none (until 2026-12-06 a landslide took at most half the relief above the frictional floor, which made landslides on an ice-free wall small). The one exception keeps the graph's scale fixed: a drop that would take relief below the foot of the graph is trimmed there (it still takes at least the smallest size). That is rare at × 1 (about 1 landslide in 40 with the retreating glacier) and commoner the larger the size. The setting changes nothing in the ice or the fracturing, only what each failure removes (and, by removing damaged rock sooner or later, how long damage stands). It is a setting below the frame only, with no slider in the frame: it stays constant while presenting.", SRC, "asserted"),
    sens: M("Glacier sensitivity", ["T = T<sub>0</sub> + B·b(H) − damage,   B = (slider) × " + B_REF + " T<sub>0</sub>", "b = (1 − e<sup>−H/H<sub>s</sub></sup>) / (1 − e<sup>−1/H<sub>s</sub></sup>),   H<sub>s</sub> = 0.3"],
      "How strongly the glacier acts on the slope: B, the buttressing at the largest ice thickness, as a share of the ice-free threshold. At × 1 the thickest ice doubles the relief the wall can hold (it was × 0.5 until 2026-12-02). Everything the glacier does to the threshold scales with it: the height the threshold gains under ice and loses in a termination, and with it the weakening, because the rock fractures after a fixed amount of change in buttressing (the quota is in threshold units), so twice the sensitivity gives twice the fractures over the same ice history. At zero the glacier only erodes: the threshold is the ice-free one throughout and nothing fractures. Raise it and relief climbs higher under the glacials and more of it is left unsupported when the ice thins. The highest threshold always sits just under the top of the relief axis: up to × 1 the axis keeps its scale, so with a lower sensitivity the curves close up towards the top (clear of the cross-section); above × 1 the scale shrinks to keep the frictional floor in view. The shape of the response (H<sub>s</sub>) is not changed. The cross-section is drawn in units of the highest threshold, T<sub>0</sub> + B, so its vertical scale changes with this slider.", SRC, "asserted"),
    igr: M("Typical interglacial retreat", ["envelope(128 … 125 ka,  122 … 118 ka,  10 … 4.5 ka) = (1 − r) × 0.45,   r = slider;   0.45 = the Little Ice Age maximum (0.3 ka)", "stade at 123.5 ka:  (1 − r) × 0.45 + r × 0.28", "r = 1:  H = 0 in all three;   r = 0:  as much ice as in the Little Ice Age"],
      "How far the retreating glacier goes back in a typical interglacial retreat, as the share of its Little Ice Age thickness that is lost. It sets all three of the glacier's natural retreats alike: the two early in the last interglacial (128–125 and 122–118 ka, with a small stade between them) and the one in the early and middle Holocene (10–4.5 ka). The last retreat, the anthropogenic one that ends the record, is not touched: the glacier is gone today at any setting. At <b>ice-free</b> (the default) the glacier is gone in each of the three for thousands of years: no buttressing, no erosion, nothing to fracture the rock, and each re-advance then loads a slope that has stood without ice. Lower values leave a thinner glacier in the valley through each retreat: erosion carries on, the threshold stays partly buttressed, and the stade and the Little Ice Age are smaller changes. At <b>none</b> the glacier holds its Little Ice Age thickness through all three, and only today's retreat takes it lower. Thin ice is where buttressing is most sensitive, so a small remnant already holds much of the support, and the slider then also says how unusual today's ice-free valley is. It acts on the retreating history only (the thick glacier keeps ~40 % of its glacial maximum through the interglacials), and only there is it shown in the frame.", SRC, "asserted"),
    drawTime: M("Drawing time", ["t<sub>cursor</sub> advances 200 kyr / (drawing time) per second"],
      "How many seconds the record takes to draw across the slide. It changes nothing in the model, only the pace of the animation.", null),
    theme: M("Slide background", [], "Light or dark, to match the deck. Colours only; the saved SVG uses the theme shown.", null),
    frame: M("Sliders in the frame", [], "The sliders (weakening, erosion rate, glacier sensitivity and, for the retreating glacier, typical interglacial retreat) sit inside the 16:9 frame under the ice panel, where they stay visible in full screen, with a Replay button at the right that draws the record again from the start. They are the same quantities as the controls of the same name below and move together with them. The saved SVG does not include them. Hidden, the Replay button goes too.", null),
    section: M("Cross-section", ["z(x) = min( z<sub>relict</sub>(x),  z<sub>floor</sub> + C·x² ),   C = T<sub>0</sub> + B + base,   z<sub>crest</sub> − z<sub>floor</sub> = R(t) + base,   base = " + GL.SEC_BASE + " T<sub>0</sub>", "landslide R → R′:  z ← min( z,  z<sub>crest</sub>′ − s·(1 − x) )  above where they meet,   z<sub>crest</sub>′ = z<sub>floor</sub> + R′,   s = min( 1.5,  s<sub>tangent</sub> )", "ice level:  z<sub>floor</sub> + C·H(t);   damaged depth:  R · D / T<sub>intact</sub> · 6.75·s²(1 − s)"],
      "The same history drawn as a valley, in the circle at the lower left: a little more than half of a glacial trough, the crest on the left and the valley axis with its glacier on the right, rock brown (the colour of the relief line) and the glacier blue. The height from the valley floor to the crest is the relief on the graph at the time cursor plus a fixed base of " + GL.SEC_BASE + " T<sub>0</sub>, at every instant: the graph's rules use only differences of relief (shift the threshold, the floor and the relief together and the curves do not change), so what is plotted can be the top of a wall that stays mountainous throughout, and the section is drawn that way. Changes in the crest's height are exactly the changes on the graph; the base keeps them from flattening the valley. The surface is the lower of two shapes. <b>Glacial erosion:</b> the glacier cuts the floor down and a U, a parabola z ∝ x² (the usual shape of a glacial trough), climbs from it; above where it meets the older surface, that surface is untouched. As the floor goes down the U climbs the wall and steepens it, to a full U, floor to crest, at the highest threshold. Erosion stops while the glacier is gone. <b>Landslide:</b> a wedge off the upper wall. The crest comes down by the drop in relief, the failure surface is a plane from the new crest down to the wall (42° as drawn; after a very large drop, the steepest plane that still meets the trough, down to about 26°), and the trough below it is never touched, so the floor stays a U. The debris is not kept in the section: it lands on the glacier and is carried away. This is what a stability analysis of such a section gives (py/xsection_experiment.py: wedges above the ice surface on planes of 40–47°, the trough below surviving). <b>Glacier:</b> fills the trough to a depth set by the ice thickness on the graph; the thickest ice stands as high as the highest crest, so where it is thicker than the relief it covers the crests. <b>Weakening:</b> damaged rock is a pale lens under the upper wall, thinning out downwards and thickest two thirds of the way up; its depth there is the same fraction of the wall's height as the threshold has lost to damage (and at most half the height above the floor), and the landslide that removes the damage removes it. The floor is held at a fixed level in the circle, so erosion shows as the walls growing taller above the glacier and the bedding rising through them (Rock texture). It is a reading of R(t), with no effect on it.", SRC, "asserted"),
    texture: M("Rock texture", ["offset(t) = ∫ E dt  (glacial erosion so far), upwards;   period 1.2 × the circle's diameter"],
      "Bedding drawn faintly in the rock of the cross-section: folded beds of uneven thickness, cut by a few short faults whose throw dies out towards their tips. It moves upwards past the valley floor at the erosion rate: the floor is held still in the circle, so rock uplift equal to the glacier's downcutting shows as the beds rising through the walls, and they stand still while the glacier is gone. The pattern repeats every 1.2 circle diameters, so no repeat is in view at once. It is decoration that carries one fact (uplift = erosion); the folds and faults are drawn, not modelled. The slider is its contrast; 0 hides it.", SRC, "asserted"),
    ref: M("Threshold without damage", ["T<sub>intact</sub> = T<sub>0</sub> + B·b(H),   b = (1 − e<sup>−H/H<sub>s</sub></sup>) / (1 − e<sup>−1/H<sub>s</sub></sup>),   H<sub>s</sub> = 0.3"],
      "A line in the blue of the ice-thickness curve in the lower graph, which it follows: what the threshold would be with buttressing alone and no fracturing. The gap between it and the black threshold is the damage standing in the rock at that moment; it closes at every landslide.", SRC, null),
    R0: M("Initial relief R<sub>0</sub>", ["R(200 ka) = R<sub>0</sub>"],
      "Relief at the start of the record, 200 kyr ago, as a multiple of the ice-free threshold T<sub>0</sub>. The default, 1.3, is above what the rock could hold without ice, so the slope starts out held up by the glacier, and below the threshold under thick ice, so relief first grows for some 30 kyr before the first landslide. With weakening at zero and a slow erosion rate (about 0.25) relief then builds slowly under the buttressed threshold through the long glacials and fails when the ice thins. A low value gives a long ramp of growing relief before the first failure.", SRC, "asserted"),
    ice: M("Glacier history", ["thick:  H ≥ 0.05 throughout;  interglacials keep ~40 % of the glacial maximum; plunge in the last 600 years", "retreating (Typical interglacial retreat at ice-free):  H = 0 from 128 to 118 ka but for a small stade, and from 10 to 4.5 ka;  re-advance to a maximum at 0.3 ka;  H = 0 today"],
      "Which ice history the slope lives through. Both share the two glacials and the glacier's own few-thousand-year fluctuations. <b>Thick</b>: the glacier never leaves; it thins in the interglacials and plunges with climate change at the end. <b>Retreating</b>: the glacier retreats completely early in the last interglacial and early in the Holocene (how far it goes back in these retreats is the Typical interglacial retreat slider), re-advances in the late Holocene (a Little Ice Age maximum about 300 years ago) and then retreats completely. With no ice there is no buttressing (the threshold is the ice-free one, less any damage), no glacial erosion (relief stands still) and no change in buttressing to fracture the rock.", SRC, "asserted"),
    seed: M("Random sequence", ["mulberry32(seed): ice fluctuations; seed + 2000003: fracture quotas (± 25 %); seed + 1000003: landslide sizes"],
      "Which realisation is drawn: the glacier's internal fluctuations, the small spread in the buttressing change each fracture takes, and the landslide sizes, each from its own stream. The same seed always gives the same figure. The glacial–interglacial envelope is fixed.", "core/noise.js", null)
  };

  var specs = [
    { id: "weak", label: "Weakening", type: "range", val: 1, min: 0, max: 3, step: 0.05, fmt: function (v) { return "× " + v.toFixed(2); }, group: "Glacier", method: m.weak },
    { id: "load", label: "Weakening while loading", type: "range", val: GL.DEFAULTS.load, min: 0, max: 1, step: 0.05, fmt: function (v) { return "× " + v.toFixed(2); }, group: "Glacier", method: m.load },
    { id: "erosion", label: "Erosion rate", type: "range", val: 1, min: 0.02, max: 3, step: 0.01, fmt: function (v) { return "× " + v.toFixed(2); }, group: "Glacier", method: m.erosion },
    { id: "sens", label: "Glacier sensitivity", type: "range", val: 1, min: 0, max: 2, step: 0.05, fmt: function (v) { return "× " + v.toFixed(2); }, group: "Glacier", method: m.sens },
    { id: "size", label: "Landslide size", type: "range", val: 1, min: 0.2, max: 3, step: 0.05, fmt: function (v) { return "× " + v.toFixed(2); }, group: "Glacier", method: m.size },
    { id: "igr", label: "Typical interglacial retreat", type: "range", val: 1, min: 0, max: 1, step: 0.05, fmt: igrFmt, group: "Glacier", method: m.igr },
    { id: "R0", label: "Initial relief", type: "range", val: 1.3, min: 0.2, max: 2, step: 0.05, fmt: function (v) { return v.toFixed(2) + " T₀"; }, group: "Glacier", method: m.R0 },
    { id: "ice", label: "Glacier history", type: "select", val: "thick", group: "Glacier", method: m.ice,
      options: [{ v: "thick", t: "thick" }, { v: "retreat", t: "retreating" }] },
    { id: "seed", label: "Random sequence", type: "range", val: 7, min: 1, max: 99, step: 1, group: "Glacier", method: m.seed },
    { id: "drawTime", label: "Drawing time", type: "range", val: 15, min: 1, max: 60, step: 1, unit: "s", group: "Figure", method: m.drawTime },
    { id: "theme", label: "Background", type: "select", val: "light", group: "Figure", method: m.theme,
      options: [{ v: "light", t: "light" }, { v: "dark", t: "dark" }] },
    { id: "frame", label: "Sliders in frame", type: "select", val: "on", group: "Figure", method: m.frame,
      options: [{ v: "on", t: "shown" }, { v: "off", t: "hidden" }] },
    { id: "ref", label: "Threshold without damage", type: "select", val: "on", group: "Figure", method: m.ref,
      options: [{ v: "on", t: "shown" }, { v: "off", t: "hidden" }] },
    { id: "section", label: "Cross-section", type: "select", val: "on", group: "Figure", method: m.section,
      options: [{ v: "on", t: "shown" }, { v: "off", t: "hidden" }] },
    { id: "texture", label: "Rock texture", type: "range", val: 0.35, min: 0, max: 1, step: 0.05, fmt: function (v) { return v ? v.toFixed(2) : "off"; }, group: "Figure", method: m.texture }
  ];
  var url = GS.ui.urlState(GS.ui.toUrlSpecs(specs));
  var state = url.read();
  // ?holo= was this slider's name while it set the mid-Holocene retreat alone (a few hours of 2026-12-06)
  var HOLO_OLD = /[?&]holo=([0-9.]+)/.exec(window.location.search);
  if (HOLO_OLD && !/[?&]igr=/.test(window.location.search)) state.igr = Math.max(0, Math.min(1, +HOLO_OLD[1]));
  // Keep only what differs from the defaults in the address bar, so a reload picks up a changed
  // default instead of the value the page wrote there itself.
  var urlWriteAll = url.write;
  url.write = function (st) {
    urlWriteAll(st);
    var q = new URLSearchParams(window.location.search);
    specs.forEach(function (c) { if (st[c.id] === c.val) q["delete"](c.id); });
    var qs = q.toString();
    try { window.history.replaceState(null, "", window.location.pathname + (qs ? "?" + qs : "")); } catch (e) { /* nicety only */ }
  };

  // Embed mode (?embed=1), as app.js: only the 16:9 frame; the host sends
  // {type: "relief-step" | "deck:step", step, replay, dur} and gets {type: "deck-key", key} back.
  var EMBED = /[?&]embed=1\b/.test(window.location.search);
  var T_AT = /[?&]t=([0-9.]+)/.exec(window.location.search); // read before the URL is rewritten
  if (EMBED) { document.body.classList.add("embed"); url.write = function () {}; }

  // ---- Figure ---------------------------------------------------------------
  var slide = d3.select("#stage").append("div").attr("id", "slide");
  var svg = slide.append("svg").attr("xmlns", "http://www.w3.org/2000/svg")
    .attr("viewBox", "0 0 " + W + " " + H).attr("font-family", FONT);
  var bg = svg.append("rect").attr("width", W).attr("height", H);
  var clip = svg.append("defs").append("clipPath").attr("id", "gb-clip").append("rect").attr("x", 0).attr("y", 0).attr("height", H);
  var iceArea = svg.append("path").attr("clip-path", "url(#gb-clip)");
  var iceLine = svg.append("path").attr("fill", "none").attr("stroke-width", WT).attr("stroke-linejoin", "round").attr("clip-path", "url(#gb-clip)");
  var axis = svg.append("path").attr("fill", "none").attr("stroke-width", WT)
    .attr("d", "M" + X0 + "," + Y1 + "V" + Y0 + "H" + X1 + "M" + X0 + "," + IY1 + "V" + IY0 + "H" + X1);
  // the axis is named along itself; the relief curve carries its own label (relLab)
  var yLab = svg.append("text").attr("transform", "translate(" + (X0 - 30) + "," + (Y0 + Y1) / 2 + ") rotate(-90)").attr("text-anchor", "middle").attr("font-size", 38).text("Relief vs. threshold");
  var iceLab = svg.append("text").attr("x", X1 + 18).attr("font-size", 34);
  iceLab.append("tspan").attr("x", X1 + 18).attr("y", (IY0 + IY1) / 2 - 8).text("Ice");
  iceLab.append("tspan").attr("x", X1 + 18).attr("dy", 40).text("thickness");
  var tLeft = svg.append("text").attr("x", X0).attr("y", IY0 + 46).attr("font-size", 34).text("200 kyr ago");
  var xLab = svg.append("text").attr("x", (X0 + X1) / 2).attr("y", 994).attr("text-anchor", "middle").attr("font-size", 34).text("Time"); // centred, between the stage labels and the sliders (user direction 2026-12-06; app.js has it at the right of the slider row)
  var phaseG = svg.append("g").attr("font-size", 34);
  // the threshold without damage: the stroke of the ice-thickness curve below, which it follows
  var refLine = svg.append("path").attr("fill", "none").attr("stroke-width", WT).attr("stroke-linejoin", "round").attr("clip-path", "url(#gb-clip)");
  var refLab = svg.append("text").attr("x", X1 + 18).attr("font-size", 34).attr("dy", "0.34em").attr("fill-opacity", 0.6).text("Undamaged");
  // relief under the threshold, so the thin black line shows where the two coincide
  var relief = svg.append("path").attr("fill", "none").attr("stroke-width", WR).attr("stroke-linejoin", "round").attr("clip-path", "url(#gb-clip)");
  // "Relief", in the curve's colour, rides the tip of the curve, never nearer the threshold than its label is tall
  var relLab = svg.append("text").attr("font-size", 34).attr("dy", "0.34em").style("pointer-events", "none").text("Relief");
  // the threshold, drawn as app.js draws the step-7 limit: up to the cursor and level beyond it
  // (as it stands now), thin and black; its steps down at fractures drawn thick on top
  var thrLine = svg.append("path").attr("fill", "none").attr("stroke-width", WL);
  var fracG = svg.append("g"), FRAC_FADE = 0.25;
  var thrLab = svg.append("text").attr("x", X1 + 18).attr("font-size", 34).attr("dy", "0.34em").text("Threshold");
  function hit(node) {
    return svg.append(node).attr("fill", "none").attr("stroke", "transparent").attr("stroke-width", 28)
      .attr("clip-path", "url(#gb-clip)").style("pointer-events", "stroke").style("cursor", "help");
  }
  var hitIce = hit("path"), hitRef = hit("path"), hitThr = hit("path"), hitRelief = hit("path");
  // the cross-section
  svg.select("defs").append("clipPath").attr("id", "gb-sec").append("circle").attr("cx", SEC_X).attr("cy", SEC_Y).attr("r", SEC_R);
  var secG = svg.append("g").style("pointer-events", "none");
  var secAir = secG.append("circle").attr("cx", SEC_X).attr("cy", SEC_Y).attr("r", SEC_R);
  var secIn = secG.append("g").attr("clip-path", "url(#gb-sec)");
  var secRockClip = svg.select("defs").append("clipPath").attr("id", "gb-rock").append("path");
  var secRock = secIn.append("path");
  var secTexG = secIn.append("g").attr("clip-path", "url(#gb-rock)"), secTex = secTexG.append("g");
  var secWeak = secIn.append("path"), secIce = secIn.append("path");
  var secIceTop = secIn.append("path").attr("fill", "none").attr("stroke-width", WT / 2);
  var secRing = secG.append("circle").attr("cx", SEC_X).attr("cy", SEC_Y).attr("r", SEC_R).attr("fill", "none").attr("stroke-width", WT);
  var hitSec = svg.append("circle").attr("cx", SEC_X).attr("cy", SEC_Y).attr("r", SEC_R).attr("fill", "transparent").style("pointer-events", "all").style("cursor", "help");
  var secStates = null;

  var sim = null, pal = THEMES.light, tc = 0, playing = false, lastNow = 0, yMax = 2.2, yMin = 0.55, pace = 0, slow = 1, SLOW = 5;
  function x(t) { return X0 + (X1 - X0) * t / sim.p.tmax; }
  function y(r) { return Y0 - (Y0 - Y1) * (r - yMin) / (yMax - yMin); }
  function yi(h) { return IY0 - (IY0 - IY1) * h / HMAX; }
  function poly(pts, fy) {
    var s = "", i;
    for (i = 0; i < pts.length; i++) s += (i ? "L" : "M") + x(pts[i][0]).toFixed(2) + "," + fy(pts[i][1]).toFixed(2);
    return s;
  }
  function bAt(t) { // the buttressing at t: node values, linear between (as glacier_model.js)
    var i = Math.max(0, Math.min(Math.floor(t / sim.p.dtH), sim.ice.length - 2)), a = sim.ice[i], b = sim.ice[i + 1];
    var ba = sim.p.B * GL.butt(a[1], sim.p), bb = sim.p.B * GL.butt(b[1], sim.p);
    return ba + (bb - ba) * (t - a[0]) / (b[0] - a[0]);
  }
  function modelParams() {
    return { W: state.weak * W_REF, E: state.erosion, B: state.sens * B_REF, Rmin: axisFoot(state.sens * B_REF) + 0.05 * GL.DEFAULTS.T0, size: state.size, igr: state.igr, load: state.load, R0: state.R0, seed: state.seed, ice: state.ice };
  }

  // the foot of the relief axis for a sensitivity B (see rebuild)
  function axisFoot(B) { var T0 = GL.DEFAULTS.T0; return Math.min(1.1 * (T0 + B), 1.1 * (T0 + B_REF)) - REL_SPAN * T0; }

  function rebuild() {
    sim = GL.simulate(modelParams());
    var p = sim.p, ice = sim.ice;
    pal = THEMES[state.theme] || THEMES.light;
    // The top of the relief axis is always 1.1·(T0 + B), so the highest threshold stays just
    // under it whatever the sensitivity slider makes B. Up to the default B = 1 the axis is
    // REL_SPAN·T0 tall (one scale; 0.55 T0 at its foot at B = 1, below the floor), so a lower B
    // lifts the curves' lower side towards the top, clear of the cross-section, rather than
    // bringing the top down onto it (user direction 2026-12-06); the foot may be below zero, the
    // axis carries no values. Above B = 1 the foot stays at 0.55 T0 and the scale shrinks.
    // The axis never rescales to a landslide (user direction 2026-12-07): the model trims a drop at
    // Rmin = axisFoot + 0.05 T0 (modelParams), so relief stays on the graph.
    yMax = 1.1 * (p.T0 + p.B); yMin = axisFoot(p.B);
    d3.select("#stage").style("background", pal.bg);
    bg.attr("fill", pal.bg);
    axis.attr("stroke", pal.axis);
    [yLab, iceLab, tLeft, xLab, thrLab].forEach(function (s) { s.attr("fill", pal.text); });
    refLab.attr("fill", pal.text);

    var dIce = poly(ice, yi);
    iceLine.attr("stroke", pal.ice).attr("d", dIce); hitIce.attr("d", dIce);
    iceArea.attr("fill", pal.iceFill).attr("d", dIce + "L" + x(p.tmax) + "," + IY0 + "L" + x(0) + "," + IY0 + "Z");
    phaseG.selectAll("text").remove();
    PHASES.forEach(function (ph) {
      phaseG.append("text").attr("x", ph[2] === "end" ? X1 : x(p.tmax - ph[0])).attr("y", IY0 + 46)
        .attr("text-anchor", ph[2]).attr("fill", pal.text).text(ph[1]);
    });

    var dRef = poly(ice.map(function (v) { return [v[0], p.T0 + p.B * GL.butt(v[1], p)]; }), y); // node values, linear between, as the model
    refLine.attr("stroke", pal.ice).attr("d", dRef).style("display", state.ref === "off" ? "none" : null);
    hitRef.attr("d", dRef).style("display", state.ref === "off" ? "none" : null);
    thrLine.attr("stroke", pal.ink);
    hitThr.attr("d", poly(sim.thr, y));
    fracG.selectAll("line").remove();
    fracG.selectAll("line").data(sim.fracs).enter().append("line")
      .attr("x1", function (d) { return x(d.t); }).attr("x2", function (d) { return x(d.t); })
      .attr("y1", function (d) { return y(d.from); }).attr("y2", function (d) { return y(d.to); })
      .attr("stroke", pal.ink).attr("stroke-width", WS).attr("stroke-linecap", "round");
    // The fracture marks fade out as weakening goes to zero (user direction 2026-12-07): a fracture
    // that takes nothing off the threshold would otherwise still show as a dot. Full from × FRAC_FADE up.
    fracG.attr("opacity", Math.min(1, state.weak / FRAC_FADE)).style("display", state.weak > 0 ? null : "none");
    var dRel = poly(sim.path, y);
    relief.attr("stroke", pal.rock).attr("d", dRel); relLab.attr("fill", pal.rock); hitRelief.attr("d", dRel);
    secStates = GL.sectionStates(sim);
    secG.style("display", state.section === "off" ? "none" : null);
    hitSec.style("display", state.section === "off" ? "none" : null);
    secAir.attr("fill", pal.bg); secRock.attr("fill", pal.rock); secWeak.attr("fill", pal.weak);
    if (!texBuilt) buildTexture();
    secTexG.style("display", state.texture > 0 ? null : "none");
    secTex.selectAll("path.bed").attr("stroke", pal.tex).attr("stroke-opacity", state.texture);
    secTex.selectAll("path.fault").attr("stroke", pal.tex).attr("stroke-opacity", Math.min(1, 1.5 * state.texture));
    secIce.attr("fill", pal.secIce); secIceTop.attr("stroke", pal.ice); secRing.attr("stroke", pal.axis);
  }

  // The cross-section at the time cursor (GL.sectionAt): the half-section x in [0, 1] (valley
  // centre to ridge) mirrored about the centre and about the ridges, x from −2 to 2, and drawn
  // right to left (the ridge x = 1 left of the circle's centre, the valley x = 0 right of it).
  function secPath(pts, lead) {
    var wpx = SEC_W * SEC_R, v = 2 * SEC_FILL * SEC_R / GL.secC(sim.p), s = "", i;
    for (i = 0; i < pts.length; i++) s += (i ? "L" : lead) + (SEC_X - (pts[i][0] - 0.5) * wpx).toFixed(2) + "," + (SEC_Y - pts[i][1] * v).toFixed(2);
    return s;
  }
  function secCycle(pts) { // valley, ridge, valley, ridge, valley: x from −2 to 2
    var right = pts.slice(), n = pts.length, i, out = [];
    for (i = n - 2; i >= 0; i--) right.push([2 - pts[i][0], pts[i][1]]);
    for (i = right.length - 1; i > 0; i--) out.push([-right[i][0], right[i][1]]);
    return out.concat(right);
  }
  // Rock texture: bedding, folded and faulted, one period TEX_P high (more than the circle's
  // diameter), drawn in copies stacked up the circle and shifted up by the erosion so far.
  // Beds: y = base_k + fold(x), spacing and weight uneven. Faults: short, steep, each displacing
  // the beds by ±throw/2·sin(π·s) (s along the fault, so nothing at its tips), dying out
  // sideways over TEX_DRAG. Everything is periodic in y with period TEX_P.
  var TEX_P = 2.4 * SEC_R, TEX_DRAG = 70, texBuilt = false;
  function buildTexture() {
    var rnd = GS.noise.mulberry32(20261127), n = 18, i, k, sum = 0, gaps = [], beds = [], faults = [], y = 0;
    for (i = 0; i < n; i++) { gaps.push(0.45 + rnd() * 1.1); sum += gaps[i]; }
    for (i = 0; i < n; i++) { beds.push({ y: y, w: 1.2 + 3.2 * rnd() * rnd() }); y += gaps[i] * TEX_P / sum; }
    [[-0.45, 0.20, 68, 22], [0.30, 0.55, -62, 28], [-0.05, 0.88, 74, 16]].forEach(function (f) {
      faults.push({ xc: SEC_X + f[0] * SEC_R, yc: f[1] * TEX_P, m: 1 / Math.tan(f[2] * Math.PI / 180), h: 0.55 * TEX_P, throw: f[3] });
    });
    function fold(x) {
      var a = 2 * Math.PI * (x - SEC_X) / (1.75 * SEC_R) + 0.6, b = 2 * Math.PI * (x - SEC_X) / (0.62 * SEC_R) + 2.1;
      return 0.26 * SEC_R * Math.sin(a + 0.55 * Math.sin(a)) + 0.06 * SEC_R * Math.sin(b);
    }
    // displacement and the side of each active fault at (x, y); y wraps with period TEX_P
    function shift(x, y) {
      var d = 0, sig = "", j, f, dy, xf, side;
      for (j = 0; j < faults.length; j++) {
        f = faults[j]; dy = ((y - f.yc) % TEX_P + 1.5 * TEX_P) % TEX_P - 0.5 * TEX_P;
        if (Math.abs(dy) >= 0.5 * f.h) { sig += "0"; continue; }
        xf = f.xc + dy * f.m; side = x >= xf ? 1 : -1; sig += side > 0 ? "+" : "-";
        d += side * 0.5 * f.throw * Math.sin(Math.PI * (dy / f.h + 0.5)) * Math.exp(-Math.abs(x - xf) / TEX_DRAG);
      }
      return [d, sig];
    }
    var x0 = SEC_X - SEC_R - 6, x1 = SEC_X + SEC_R + 6, d = "", dthin = "", pen, last, xx, yy, sh, seg;
    beds.forEach(function (bd) {
      pen = false; last = null; seg = "";
      for (xx = x0; xx <= x1 + 1e-9; xx += 3) {
        yy = bd.y + fold(xx); sh = shift(xx, yy);
        seg += (pen && sh[1] === last ? "L" : "M") + xx.toFixed(1) + "," + (yy + sh[0]).toFixed(1);
        pen = true; last = sh[1];
      }
      bd.d = seg;
    });
    var traces = "";
    faults.forEach(function (f) {
      traces += "M" + (f.xc - 0.5 * f.h * f.m).toFixed(1) + "," + (f.yc - 0.5 * f.h).toFixed(1) + "L" + (f.xc + 0.5 * f.h * f.m).toFixed(1) + "," + (f.yc + 0.5 * f.h).toFixed(1);
    });
    secTex.selectAll("*").remove();
    // copies: local y = 0 at the top of the circle less one period, four periods down
    for (k = -1; k <= 2; k++) {
      var g = secTex.append("g").attr("transform", "translate(0," + (SEC_Y - SEC_R + k * TEX_P).toFixed(1) + ")");
      beds.forEach(function (bd) { g.append("path").attr("class", "bed").attr("d", bd.d).attr("fill", "none").attr("stroke-width", bd.w).attr("stroke-linecap", "round"); });
      g.append("path").attr("class", "fault").attr("d", traces).attr("fill", "none").attr("stroke-width", 1.6).attr("stroke-linecap", "round");
    }
    texBuilt = true;
  }
  // Damaged rock: a lens under the upper wall, from a quarter of the way up the wall (xs) to the
  // crest, of vertical depth lost · 6.75·s²(1 − s), s = (x − xs) / (1 − xs): it thins out
  // smoothly downwards and is thickest two thirds of the way up, where the next slab comes off.
  // lost = weak · R, and never more than half the height above the floor, so the sound rock
  // under the lens still rises from the valley centre. The wall starts at the end of any flat floor (x0).
  function secLens(pts, lost) {
    var n = pts.length, x0 = 0, i, j = 0, xs0, xs = [], top = [], bot = [], xx, z, sx, a, b, d = "";
    if (!(lost > 0)) return null;
    for (i = 1; i < n; i++) if (pts[i][1] - pts[0][1] < 1e-9) x0 = pts[i][0];
    xs0 = x0 + 0.25 * (1 - x0);
    for (i = 0; i <= 24; i++) xs.push(xs0 + (1 - xs0) * i / 24);
    for (i = 1; i < n - 1; i++) if (pts[i][0] > xs0) xs.push(pts[i][0]);
    xs.sort(function (u, w) { return u - w; });
    for (i = 0; i < xs.length; i++) {
      xx = xs[i];
      while (j + 2 < n && pts[j + 1][0] < xx) j++;
      a = pts[j]; b = pts[j + 1];
      z = a[1] + (b[1] - a[1]) * (xx - a[0]) / (b[0] - a[0]); sx = (xx - xs0) / (1 - xs0);
      top.push([xx, z]); bot.push([xx, z - Math.min(lost * 6.75 * sx * sx * (1 - sx), 0.5 * (z - pts[0][1]))]);
    }
    [function (q) { return q; }, function (q) { return [-q[0], q[1]]; }, function (q) { return [2 - q[0], q[1]]; }, function (q) { return [q[0] - 2, q[1]]; }]
      .forEach(function (tf) { d += secPath(top.map(tf), "M") + secPath(bot.map(tf).reverse(), "L") + "Z"; });
    return d;
  }
  // The glacier: below the ice level, between the surface and a flat top, in each valley.
  function secGlacier(pts, zi) {
    var n = pts.length, k, xi, q = [], top = "", fill = "";
    if (!(zi > pts[0][1] + 1e-9)) return { fill: null, top: null };
    for (k = 0; k + 1 < n && pts[k + 1][1] < zi; k++) q.push(pts[k]);
    if (k + 1 < n) { xi = pts[k][0] + (pts[k + 1][0] - pts[k][0]) * (zi - pts[k][1]) / (pts[k + 1][1] - pts[k][1]); q.push(pts[k]); }
    else { xi = 1; q.push(pts[n - 1]); }           // thicker than the relief: the ice stands over the crests
    q.push([xi, zi]);
    [-2, 0, 2].forEach(function (c) {
      var half = q.map(function (v) { return [c + v[0], v[1]]; }), mirror = q.map(function (v) { return [c - v[0], v[1]]; }).reverse();
      fill += secPath(mirror.concat(half.slice(1)), "M") + "Z";
      top += secPath([[c - xi, zi], [c + xi, zi]], "M");
    });
    return { fill: fill, top: top };
  }
  function drawSection() {
    if (state.section === "off") return;
    var sec = GL.sectionAt(sim, secStates, tc), f = secCycle(sec.pts), top = secPath(f, "M");
    var xa = SEC_X - 2.5 * SEC_R, xb = SEC_X + 2.5 * SEC_R, yb = SEC_Y + 2 * SEC_R, gl = secGlacier(sec.pts, sec.zIce);
    var dRock = top + "L" + xa + "," + yb + "L" + xb + "," + yb + "Z"; // the surface ends at the left
    secRock.attr("d", dRock); secRockClip.attr("d", dRock);
    if (state.texture > 0) {
      // rock uplift past the fixed floor = erosion so far, in px (the vertical scale of secPath)
      var upPx = sec.up * 2 * SEC_FILL * SEC_R / GL.secC(sim.p);
      secTex.attr("transform", "translate(0," + (-(upPx % TEX_P)).toFixed(2) + ")");
    }
    secWeak.attr("d", secLens(sec.pts, sec.weak * sec.R));
    secIce.attr("d", gl.fill); secIceTop.attr("d", gl.top);
  }

  // Everything that follows the time cursor.
  function draw() {
    var p = sim.p, T = GL.valueAt(sim.thr, tc), Ti = p.T0 + bAt(tc);
    clip.attr("width", tc >= p.tmax ? W : x(tc));
    var pts = [], i;
    for (i = 0; i < sim.thr.length && sim.thr[i][0] <= tc; i++) pts.push(sim.thr[i]);
    pts.push([tc, T]); pts.push([p.tmax, T]);
    thrLine.attr("d", poly(pts, y));
    fracG.selectAll("line").style("display", function (d) { return d.t <= tc ? null : "none"; });
    thrLab.attr("y", y(T));
    relLab.attr("x", (tc >= p.tmax ? X1 : x(tc)) + 18).attr("y", Math.max(y(GL.valueAt(sim.path, tc)), y(T) + 40));
    refLab.attr("y", y(Ti)).style("display", state.ref === "off" || Math.abs(y(Ti) - y(T)) < 40 ? "none" : null);
    drawSection();
  }

  // ---- In-frame sliders (as app.js) ------------------------------------------
  var frame = slide.append("div").attr("id", "frame-controls");
  var frameCtl = [
    { id: "weak", label: "Weakening", fmt: function (v) { return "× " + v.toFixed(2); } },
    // exp: the slider's travel is the logarithm of the rate (user direction 2026-12-07), finer the lower it is, never zero
    { id: "erosion", label: "Erosion rate", exp: true, fmt: function (v) { return "× " + v.toFixed(2); } },
    { id: "sens", label: "Glacier sensitivity", fmt: function (v) { return "× " + v.toFixed(2); } },
    // landslide size is not here (user direction 2026-12-06): a setting below the frame, constant while presenting
    { id: "igr", label: "Typical interglacial retreat", fmt: igrFmt, only: "retreat", w: 22 } // the retreating history only; a long label
  ];
  frameCtl.forEach(function (fc) {
    var c = specs.filter(function (s) { return s.id === fc.id; })[0];
    var box = fc.box = frame.append("label").attr("class", "fc").style("width", fc.w ? fc.w + "cqw" : null); // w: wider than the 15.6cqw of the stylesheet, for a long label
    var head = box.append("span").attr("class", "fc-head");
    head.append("span").text(fc.label);
    fc.val = head.append("span").attr("class", "fc-val");
    // exp: position u in [0, 1] ↔ value min·(max/min)^u, to two significant figures
    fc.toVal = fc.exp ? function (u) { return Math.max(c.min, Math.min(c.max, +(c.min * Math.pow(c.max / c.min, u)).toPrecision(2))); } : function (u) { return u; };
    fc.toPos = fc.exp ? function (v) { return Math.log(Math.max(v, c.min) / c.min) / Math.log(c.max / c.min); } : function (v) { return v; };
    fc.inp = box.append("input").attr("type", "range").attr("min", fc.exp ? 0 : c.min).attr("max", fc.exp ? 1 : c.max).attr("step", fc.exp ? 0.005 : c.step)
      .on("input", function () { state[fc.id] = fc.toVal(+this.value); controls.refresh(); onChange(fc.id); })
      .on("change", function () { this.blur(); }); // hand the keys back to the slide
  });
  // Replay, in the frame (so a slide has it too): right of "Time", level with the sliders.
  var replayBtn = slide.append("button").attr("id", "frame-replay").attr("type", "button")
    .attr("title", "Draw the record again from the start, with the sliders as they are (key R)").text("↻ Replay")
    .on("click", function () { setSlow(false); replay(); this.blur(); }); // blur: hand the keys back to the slide
  function syncFrame() {
    replayBtn.style("display", state.frame === "off" ? "none" : null)
      .style("--fc-text", pal.text).style("--fc-line", pal.axis);
    frame.style("display", state.frame === "off" ? "none" : null)
      .style("--fc-text", pal.text).style("--fc-line", pal.axis).style("--fc-ink", pal.ink);
    frameCtl.forEach(function (fc) {
      fc.box.style("display", fc.only && fc.only !== state.ice ? "none" : null);
      // while an exp slider is being dragged its thumb stays where the hand put it (the value is rounded)
      if (!(fc.exp && document.activeElement === fc.inp.node() && fc.toVal(+fc.inp.property("value")) === state[fc.id])) fc.inp.property("value", fc.toPos(state[fc.id]));
      fc.val.text(fc.fmt(state[fc.id]));
    });
  }

  // ---- Curve tooltips, readout ---------------------------------------------
  function kyr(t) { var a = sim.p.tmax - t; return a < 0.05 ? "today" : a.toFixed(1) + " ka"; }
  GS.ui.tip.attach(hitRelief, function () {
    return GS.ui.curveTip("Relief", pal.rock, "solid",
      "Grows at a constant rate by glacial erosion wherever there is ice (it stands still while the glacier is gone) and drops at each landslide, to d below the threshold in force (d from a truncated power law, as in the relief figure; the Landslide size setting multiplies it). The size of a landslide does not depend on the relief or the ice: the limit the wall can stand at varies, and a wall that passes it may fail big at any height. Damage can only take the rock's cohesion, the part of the threshold above a frictional floor of 0.7 T<sub>0</sub>, so the threshold itself never falls below that floor plus the buttressing. " + sim.fails.length + " landslides in this record.",
      "dR/dt = E with ice, 0 without;  failure where R = T:  R ← T − d, trimmed at the foot of the graph");
  });
  GS.ui.tip.attach(hitThr, function () {
    return GS.ui.curveTip("Threshold", pal.ink, "solid",
      "The relief the valley wall can hold. The ice buttresses it, on a saturating curve: the response is stretched where the ice is thin and compressed where it is thick, so the threshold hardly moves through the glacials and drops fast in the terminations and when the ice is nearly gone. Each change in buttressing stresses the rock (a fall in full, a rise for " + sim.p.load + " as much), which fractures after a nearly fixed amount of change and steps the threshold down (the heavy marks). A landslide removes the damaged rock and the threshold returns to its buttressed value. Right of the cursor it is drawn level, as it stands now.",
      "T = T<sub>0</sub> + B·b(H) − D,   B = " + sim.p.B + ",   H<sub>s</sub> = " + sim.p.Hs + ";   fracture (after ∫ w·|d(B·b)| = q,  w = 1 falling, " + sim.p.load + " rising): D ← D + W·q;   landslide: D ← 0");
  });
  GS.ui.tip.attach(hitRef, function () {
    return GS.ui.curveTip("Threshold without damage", pal.ice, "solid", "Buttressing alone: what the threshold would be without fracturing. The gap below it is the damage standing in the rock.", "T<sub>0</sub> + B·b(H)");
  });
  GS.ui.tip.attach(hitSec, function () {
    var sec = GL.sectionAt(sim, secStates, tc);
    return GS.ui.curveTip("Cross-section", pal.rock, "fill",
      "A glacial trough of the slope whose relief the graph plots: valley floor to crest is the relief on the graph, " + sec.R.toFixed(2) + " T<sub>0</sub> at the time cursor, on a base of " + GL.SEC_BASE + " T<sub>0</sub>" +
      (sec.H > 0 ? ", with the glacier " + Math.round(100 * sec.H) + " % of its largest thickness." : ", and the glacier is gone.") +
      " The glacier cuts a U from the floor up and steepens the wall; each landslide takes a slab off the upper wall and lowers the crest, leaving a straight slope." +
      (sec.weak > 0.005 ? " The pale lens is damaged rock: " + Math.round(100 * sec.weak) + " % of the threshold lost to fracturing; the next landslide removes it." : "") + " Details on the Cross-section control below.",
      "z(x) = min( z<sub>relict</sub>,  z<sub>floor</sub> + C·x² )");
  });
  GS.ui.tip.attach(hitIce, function () {
    return GS.ui.curveTip("Ice thickness", pal.ice, "solid",
      "Two glacial cycles: the penultimate glacial, the last interglacial, the last glacial to its maximum about 24 ka, and the Holocene, on a fixed schematic envelope; on top of it, the glacier thickens and thins over a few thousand years by its own dynamics (random, seeded). " +
      (sim.p.ice === "retreat" ? "A retreating glacier: in its interglacial retreats, early in the last interglacial (128–118 ka, with a small stade) and early in the Holocene (10–4.5 ka), it " + (sim.p.igr >= 1 ? "is gone" : sim.p.igr <= 0 ? "holds its Little Ice Age thickness (Typical interglacial retreat: none)" : "thins to " + Math.round(100 * (1 - sim.p.igr)) + " % of its Little Ice Age thickness") + "; it re-advances to a Little Ice Age maximum about 300 years ago, and then retreats completely, whatever it did before." :
        "A thick glacier: it keeps about 40 % of its glacial maximum through the interglacials, until climate change takes it, in the last 600 years, lower than in any interglacial.") + " In units of the largest glacial thickness.",
      sim.p.ice === "retreat" ? "H = max(0, envelope + σ·(0.4 + 0.6·envelope)·min(1, envelope/0.15)·ξ(t))" : "H = max(H<sub>min</sub>, envelope + σ·(0.4 + 0.6·envelope)·ξ(t))");
  });

  function readout() {
    var n = sim.fails.length, nf = 0, nd = 0;
    sim.fails.forEach(function (f) {
      if (f.cause === "fracture") nf++;
      else if (GL.valueAt(sim.ice, Math.min(f.t + 0.25, sim.p.tmax)) < GL.valueAt(sim.ice, Math.max(f.t - 0.25, 0))) nd++;
    });
    var h = "<b>Glacier buttressing" + (sim.p.ice === "retreat" ? ", a retreating glacier" : "") + ".</b> The ice raises the threshold, most sensitively where it is thin (saturating); each change in buttressing fractures the rock and steps the threshold down (heavy marks); erosion raises relief steadily.<br>";
    h += "Landslides: <b>" + n + "</b> (" + nf + " set off by a fracture, " + nd + " as the ice thinned, " + (n - nf - nd) + " reached by erosion)  ·  fractures: <b>" + sim.fracs.length + "</b>";
    if (n) h += "  ·  first landslide " + kyr(sim.fails[0].t);
    d3.select("#readout").html(h);
  }

  // ---- Animation and transport ----------------------------------------------
  function tick(now) {
    if (!playing) return;
    // the first frame's timestamp can precede the performance.now() taken in play(): never step back
    var dt = Math.max(0, Math.min((now - lastNow) / 1000, 0.1)); lastNow = Math.max(lastNow, now);
    tc = Math.min(sim.p.tmax, tc + dt * sim.p.tmax / ((pace || state.drawTime) * slow));
    draw();
    if (tc >= sim.p.tmax) { playing = false; buttons(); } else requestAnimationFrame(tick);
  }
  function play() {
    if (tc >= sim.p.tmax) tc = 0;
    if (!playing) { playing = true; lastNow = performance.now(); requestAnimationFrame(tick); }
    buttons();
  }
  function pause() { playing = false; buttons(); }
  function replay() { tc = 0; draw(); playing = false; play(); }
  // Free navigation: go to a time (kyr from the start); playing carries on from there.
  function seek(t) { tc = Math.max(0, Math.min(sim.p.tmax, t)); lastNow = performance.now(); draw(); buttons(); }
  // A click or drag inside the graphs (relief or ice thickness) moves the time cursor there.
  var scrub = null;
  function svgPoint(ev) {
    var m = svg.node().getScreenCTM(), pt;
    if (!m) return null;
    pt = svg.node().createSVGPoint(); pt.x = ev.clientX; pt.y = ev.clientY;
    return pt.matrixTransform(m.inverse());
  }
  svg.on("pointerdown", function (ev) {
    var q = svgPoint(ev);
    if (ev.button || !q || q.x < X0 || q.x > X1 || q.y < Y1 || q.y > IY0) return;
    scrub = { was: playing }; playing = false;
    if (svg.node().setPointerCapture) svg.node().setPointerCapture(ev.pointerId);
    seek(sim.p.tmax * (q.x - X0) / (X1 - X0)); ev.preventDefault();
  }).on("pointermove", function (ev) {
    var q = scrub && svgPoint(ev);
    if (q) seek(sim.p.tmax * (q.x - X0) / (X1 - X0));
  }).on("pointerup pointercancel", function () {
    var was = scrub && scrub.was; scrub = null;
    if (was && tc < sim.p.tmax) play();
  });
  // Play slow: the same record in SLOW times the drawing time; Play and Replay go back to normal speed.
  function setSlow(on) { slow = on ? SLOW : 1; }
  function fullscreen() {
    var el = document.getElementById("stage");
    if (document.fullscreenElement) document.exitFullscreen(); else if (el.requestFullscreen) el.requestFullscreen();
  }
  function saveSvg() {
    var src = '<?xml version="1.0" encoding="UTF-8"?>\n' + new XMLSerializer().serializeToString(svg.node());
    var a = document.createElement("a");
    a.href = URL.createObjectURL(new Blob([src], { type: "image/svg+xml" }));
    a.download = "glacier_buttressing.svg";
    document.body.appendChild(a); a.click(); document.body.removeChild(a);
    setTimeout(function () { URL.revokeObjectURL(a.href); }, 1000);
  }

  var tp = d3.select("#transport"), playBtn;
  playBtn = tp.append("button").on("click", function () { if (playing) pause(); else { setSlow(false); play(); } this.blur(); });
  tp.append("button").text("Play slow").attr("title", "Play at one fifth of the speed (" + SLOW + " × the drawing time); from the start if the record has finished")
    .on("click", function () { setSlow(true); play(); this.blur(); });
  tp.append("button").text("Replay").on("click", function () { setSlow(false); replay(); this.blur(); });
  tp.append("button").text("Full screen").on("click", function () { fullscreen(); this.blur(); });
  tp.append("button").text("Save SVG").attr("title", "The frame as shown, 1920 × 1080, self-contained").on("click", function () { saveSvg(); this.blur(); });
  // Copy for a deck: this view as a live element for the deck editor's clipboard (Presentation,
  // lib/editor.js: paste on a slide). src is the deck's own copy of this page
  // (live/geomorph_sandbox/, as tools/sync_live.sh lays it out) with every setting that differs
  // from the defaults; no size, so the editor makes it fill the slide.
  function liveElement() {
    var q = new URLSearchParams();
    q.set("embed", "1");
    specs.forEach(function (c) { if (state[c.id] !== c.val) q.set(c.id, state[c.id]); });
    return { type: "live", src: "live/geomorph_sandbox/relief_limit/glacier.html?" + q.toString() };
  }
  var copyBtn = tp.append("button").text("Copy for a deck")
    .attr("title", "Put this figure, with the settings shown, on the clipboard as a live figure: in the deck editor, go to a slide without a figure and paste (Cmd-V). For decks that hold a copy of this page (live/geomorph_sandbox/).")
    .on("click", function () {
      var txt = JSON.stringify(liveElement()), btn = this;
      function said(t) { copyBtn.text(t); setTimeout(function () { copyBtn.text("Copy for a deck"); }, 2500); btn.blur(); }
      function fallback() {
        var ta = document.createElement("textarea"), ok = false;
        ta.value = txt; document.body.appendChild(ta); ta.select();
        try { ok = document.execCommand("copy"); } catch (e) { ok = false; }
        document.body.removeChild(ta);
        if (!ok) console.log(txt);
        said(ok ? "Copied: paste on a slide" : "Could not copy (see console)");
      }
      if (navigator.clipboard && navigator.clipboard.writeText) navigator.clipboard.writeText(txt).then(function () { said("Copied: paste on a slide"); }, fallback); else fallback();
    });
  window.GS_glacier_live = liveElement;
  tp.append("span").attr("class", "keys").html("<kbd>space</kbd> play / pause  ·  <kbd>←</kbd> <kbd>→</kbd> step when paused  ·  click or drag in the graphs to move  ·  <kbd>S</kbd> play slow  ·  <kbd>R</kbd> replay  ·  <kbd>F</kbd> full screen");
  function buttons() { playBtn.text(playing ? "Pause" : "Play"); }

  d3.select(window).on("keydown", function (ev) {
    var tag = ev.target && ev.target.tagName;
    if (tag === "INPUT" && ev.target.type !== "range" || tag === "SELECT" || tag === "TEXTAREA" || ev.metaKey || ev.ctrlKey || ev.altKey) return;
    var k = ev.key;
    if (EMBED && (k === "ArrowRight" || k === "ArrowLeft" || k === "PageDown" || k === "PageUp" || k === " " || k === "e" || k === "E" || k === "m" || k === "M")) {
      window.parent.postMessage({ type: "deck-key", key: k }, "*");
      ev.preventDefault();
      return;
    }
    if (tag === "INPUT") return;
    if (k === " ") { if (playing) pause(); else play(); }
    else if (k === "s" || k === "S") { setSlow(true); play(); }
    else if (k === "r" || k === "R") { setSlow(false); replay(); }
    else if (k === "f" || k === "F") fullscreen();
    else if (k === "ArrowRight" || k === "ArrowLeft") {            // paused: step the time cursor (shift: ten times as far)
      if (playing) return;
      seek(tc + (k === "ArrowRight" ? 1 : -1) * (ev.shiftKey ? 10 : 1) * sim.p.tmax / 200);
    }
    else return;
    ev.preventDefault();
  });

  // ---- Controls -------------------------------------------------------------
  function onChange(id) {
    rebuild();
    if (id !== "theme" && id !== "drawTime" && id !== "frame" && id !== "ref" && id !== "section" && id !== "texture") { playing = false; tc = sim.p.tmax; } // tuning: show the whole record
    draw(); syncFrame(); readout(); buttons(); url.write(state);
  }
  var controls = GS.ui.buildControls(d3.select("#controls"), specs, state, onChange);

  rebuild(); draw(); syncFrame(); readout(); buttons(); url.write(state);
  // ?t=<kyr from the start>: open paused at that time (to look at one moment, or point at it)
  if (T_AT) { tc = Math.min(sim.p.tmax, +T_AT[1]); draw(); buttons(); } else play();

  // A deck drives the slide: arriving going forwards replays it (in dur seconds if given),
  // arriving from a later slide shows the whole record.
  window.addEventListener("message", function (ev) {
    var d = ev.data;
    if (!EMBED || !d || (d.type !== "relief-step" && d.type !== "deck:step")) return;
    pace = +d.dur > 0 ? +d.dur : 0; slow = 1;
    if (d.replay) replay(); else { playing = false; tc = sim.p.tmax; draw(); buttons(); }
  });
})();
