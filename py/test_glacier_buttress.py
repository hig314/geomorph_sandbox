import math
"""
test_glacier_buttress.py — the glacier buttressing slide (relief_limit/glacier_model.js mirror).
Run: /opt/anaconda3/bin/python3 py/test_glacier_buttress.py
"""
import sys, os, math
sys.path.insert(0, os.path.dirname(__file__))
import glacier_buttress as gb

fails = []
def check(name, ok, detail=""):
    print(("PASS " if ok else "FAIL ") + name + ("  [" + detail + "]" if detail else ""))
    if not ok: fails.append(name)

def ice_at(ice, t):
    n = len(ice) - 1; tmax = ice[-1][0]
    i = min(int(t / tmax * n), n - 1)
    while i > 0 and ice[i][0] > t: i -= 1
    while i < n - 1 and ice[i + 1][0] < t: i += 1
    a, b = ice[i], ice[i + 1]
    return a[1] + (b[1] - a[1]) * (t - a[0]) / (b[0] - a[0])

def butt_poly(s):
    """the buttressing B·b(H) at the ice nodes (the model interpolates it linearly)"""
    return [[v[0], s["p"]["B"] * gb.butt(v[1], s["p"])] for v in s["ice"]]

def stress(ice, ta, tb, load=1.0):
    """exact integral of |dy| over [ta, tb] on a polyline, rises weighted by load"""
    s = 0.0
    for a, b in zip(ice, ice[1:]):
        lo, hi = max(a[0], ta), min(b[0], tb)
        if hi > lo: s += abs(b[1] - a[1]) / (b[0] - a[0]) * (hi - lo) * (load if b[1] > a[1] else 1.0)
    return s

def erosion_on(ice, t):
    """glacial erosion acts on a grid cell with ice at either end (the cell holding t)"""
    n = len(ice) - 1; i = min(max(int(t / ice[-1][0] * n), 0), n - 1)
    return ice[i][1] > 0 or ice[i + 1][1] > 0

def ice_time(ice):
    return sum(b[0] - a[0] for a, b in zip(ice, ice[1:]) if a[1] > 0 or b[1] > 0)

SETS = [{}, {"W": 0}, {"W": 1}, {"E": 0}, {"E": 3}, {"E": 3, "W": 1}, {"seed": 3}, {"seed": 41, "W": 0.6},
        {"dMax": 1.2, "W": 0.8}, {"floor": 0.5, "E": 2}, {"sigma": 0.25, "seed": 11},
        {"ice": "retreat"}, {"ice": "retreat", "W": 0, "E": 0.25}, {"ice": "retreat", "E": 3, "W": 1.5, "seed": 5},
        # the two sliders of 2026-12-06: glacier sensitivity B and typical interglacial retreat igr
        {"B": 0}, {"B": 0.25, "ice": "retreat"}, {"B": 2}, {"B": 2, "ice": "retreat", "igr": 0.5, "W": 2},
        {"ice": "retreat", "igr": 0}, {"ice": "retreat", "igr": 0.9, "seed": 3}, {"igr": 0.3},
        # loading counts for less than unloading (default 0.2): the old rule, none, and the user's screenshot of 2026-12-06
        {"load": 1}, {"load": 1, "ice": "retreat"}, {"load": 0, "ice": "retreat"}, {"load": 0.5, "seed": 12},
        # landslide size (slider of 2026-12-06): the ends of the slider, and large slides with strong weakening
        # the landslide rule until 2026-12-06 (drops cut short near the floor)
        {"capped": 1}, {"capped": 1, "ice": "retreat"}, {"capped": 1, "ice": "retreat", "size": 2, "E": 2},
        {"Rmin": -1e9, "ice": "retreat", "size": 2}, {"Rmin": 0.05, "B": 0.5, "ice": "retreat", "W": 3, "E": 0.15}, {"floor": 0.5, "E": 2, "ice": "retreat"},
        {"size": 0.2}, {"size": 3, "ice": "retreat"}, {"size": 2, "W": 2, "seed": 9}, {"size": 0.5, "ice": "retreat", "E": 2},
        {"ice": "retreat", "W": 2.4, "E": 0.1, "B": 0.4}]

worst = dict(budget=0, thr=0, quota=0, slope=0)
for c in SETS:
    s = gb.simulate(c); p = s["p"]; path = s["path"]; thr = s["thr"]; ice = s["ice"]
    E = p["E"] * p["Eref"]; tag = str(c)
    # relief: time monotone; every segment grows at exactly E (0 where the ice is gone) or is a vertical drop
    mono = all(b[0] >= a[0] for a, b in zip(path, path[1:]))
    for a, b in zip(path, path[1:]):
        if b[0] > a[0] + 1e-12:
            worst["slope"] = max(worst["slope"], abs((b[1] - a[1]) / (b[0] - a[0]) - (E if erosion_on(ice, 0.5 * (a[0] + b[0])) else 0.0)))
        else:
            mono = mono and b[1] <= a[1] + 1e-12
    check(tag + " time monotone, drops only downward", mono)
    # budget
    drops = sum(f["frm"] - f["to"] for f in s["fails"])
    r = abs(path[0][1] + E * ice_time(ice) - drops - path[-1][1]); worst["budget"] = max(worst["budget"], r)
    # threshold reconstructed from the event lists: T0 + B·H − Dmg, Dmg = Σ fracture drops since the last failure
    ev = sorted([(f["t"], 0, f["drop"]) for f in s["fracs"]] + [(f["t"], 1, 0) for f in s["fails"]])
    ok = True
    for (t, T) in thr:
        dm = 0.0
        for (te, kind, dr) in ev:
            if te < t - 1e-9: dm = 0.0 if kind == 1 else dm + dr
        alt = dm  # just before any event at t; just after a fracture or failure at t the value differs
        dm2 = 0.0
        for (te, kind, dr) in ev:
            if te <= t + 1e-9: dm2 = 0.0 if kind == 1 else dm2 + dr
        base = p["T0"] + ice_at(butt_poly(s), t)
        e = min(abs(T - (base - alt)), abs(T - (base - dm2)))
        # several events at one instant: any intermediate partial sum is a legitimate vertex
        if e > 1e-9:
            part = alt; best = e
            for (te, kind, dr) in ev:
                if abs(te - t) <= 1e-9:
                    part = 0.0 if kind == 1 else part + dr
                    best = min(best, abs(T - (base - part)))
            e = best
        worst["thr"] = max(worst["thr"], e)
    # relief never above the threshold (at every relief vertex, the threshold after events there)
    above = 0.0
    for (t, R) in path:
        Ts = [T for (tt, T) in thr if abs(tt - t) <= 1e-9]
        if Ts: above = max(above, R - max(Ts))
    check(tag + " relief never above the threshold", above < 1e-9, "max excess %.1e" % above)
    # each fracture: the stress change since the previous one equals its quota
    prev = 0.0
    for f in s["fracs"]:
        worst["quota"] = max(worst["quota"], abs(stress(butt_poly(s), prev, f["t"], p["load"]) - f["q"])); prev = f["t"]
        ok = ok and abs(f["q"] - p["qMean"]) <= p["qJit"] * p["qMean"] + 1e-12
    # damage D = Σ W·q since the last landslide; threshold lost = Dc·(1 − exp(−D/Dc)), Dc = T0 − floor
    Dc = max(p["T0"] - p["floor"], 0.0); Dr = 0.0; lost = 0.0
    for (te, kind, f) in sorted([(f["t"], 0, f) for f in s["fracs"]] + [(f["t"], 1, f) for f in s["fails"]], key=lambda v: (v[0], v[1])):
        if kind == 1: Dr = 0.0; lost = 0.0
        else:
            Dr += p["W"] * f["q"]; nl = Dc * (1 - math.exp(-Dr / Dc)) if Dc > 0 else 0.0
            ok = ok and abs(f["drop"] - (nl - lost)) < 1e-12 and -1e-15 <= f["drop"] <= p["W"] * f["q"] + 1e-15; lost = nl
            ok = ok and lost <= Dc
    check(tag + " fracture drop = the cohesion lost to W × quota more damage; never more than the cohesion in all", ok)
    # failures: at the threshold, to T − d (capped: max(T − d, floor + (1 − dFrac)·(R − floor))), d within the cut-offs, damage cleared
    okf = all(abs(f["frm"] - f["lim"]) < 1e-9 or f["frm"] >= f["lim"] - 1e-9 for f in s["fails"])
    okf = okf and all(abs(f["to"] - (max(f["lim"] - f["d"], p["floor"] + (1 - p["dFrac"]) * max(f["frm"] - p["floor"], 0)) if p["capped"] else max(f["lim"] - f["d"], min(p["Rmin"], f["lim"] - max(p["size"], 0.01) * min(p["dMin"], p["dMax"]))))) < 1e-12 for f in s["fails"])
    # the drop is the size drawn, whatever the relief (plus, where a fracture stepped the threshold below the relief, that step)
    # unless trimmed at Rmin, and then it is still at least the smallest size
    okf = okf and (p["capped"] or all((abs(f["frm"] - f["to"] - f["d"]) < 2e-9 if f["cause"] == "limit" else f["frm"] - f["to"] > f["d"] - 2e-9) if f["to"] < f["lim"] - f["d"] + 1e-12
                                      else f["frm"] - f["to"] > p["size"] * p["dMin"] - 2e-9 for f in s["fails"]))
    okf = okf and all(p["size"] * p["dMin"] - 1e-12 <= f["d"] <= p["size"] * p["dMax"] + 1e-12 for f in s["fails"])
    check(tag + " failures at the threshold, to T − d (capped: max(T − d, floor + half of what stands above it))", okf, "%d failures, %d fractures" % (len(s["fails"]), len(s["fracs"])))
    check(tag + " relief never below Rmin, or floor − size·dMin if that is lower (capped: the floor)", min(v[1] for v in path) >= min(p["floor"] if p["capped"] else min(p["Rmin"], p["floor"] - p["size"] * p["dMin"]), p["R0"]) - 1e-12)
    check(tag + " ice ≥ Hmin", min(v[1] for v in ice) >= gb.ICE[p["ice"]]["Hmin"] - 1e-15)

print("worst: budget %.1e, threshold reconstruction %.1e, quota vs ∫|d(B·b)| %.1e, growth slope − E %.1e" %
      (worst["budget"], worst["thr"], worst["quota"], worst["slope"]))
check("relief budget R0 + E·(time with ice) − Σdrops = R_end", worst["budget"] < 1e-9)
check("threshold = T0 + B·b(H) − damage since the last failure", worst["thr"] < 1e-9)
check("each fracture after exactly its quota of buttressing change ∫|d(B·b)|, rises weighted by load", worst["quota"] < 1e-9)
check("relief grows at exactly E with ice, not at all without", worst["slope"] < 1e-9)

# W = 0: no damage, the threshold is the buttressed one; fractures still drawn at the same times
s0 = gb.simulate({"W": 0}); s1 = gb.simulate({})
check("W = 0: threshold = T0 + B·b(H) (node values, linear between) everywhere",
      max(abs(T - (1 + ice_at(butt_poly(s0), t))) for t, T in s0["thr"]) < 1e-9)
# buttressing saturates: b(0) = 0, b(1) = 1, increasing, slope falling with thickness
pp = gb.simulate()["p"]; hs = [i / 100 for i in range(101)]; bs = [gb.butt(h, pp) for h in hs]
sl = [b - a for a, b in zip(bs, bs[1:])]
check("buttressing saturating: b(0) = 0, b(1) = 1, rising, slope falling", abs(bs[0]) < 1e-15 and abs(bs[-1] - 1) < 1e-15 and all(v > 0 for v in sl) and all(b < a for a, b in zip(sl, sl[1:])),
      "slope at H = 0 vs 1: %.2f vs %.2f" % (sl[0] * 100, sl[-1] * 100))
pl = dict(pp); pl["Hs"] = 1e4
check("large Hs is linear buttressing", max(abs(gb.butt(h, pl) - h) for h in hs) < 1e-4)
check("ice independent of W and E", s0["ice"] == s1["ice"] == gb.simulate({"E": 2.5})["ice"])
# E = 0: relief never rises
sE = gb.simulate({"E": 0})
check("E = 0: relief non-increasing", all(b[1] <= a[1] + 1e-12 for a, b in zip(sE["path"], sE["path"][1:])))
# with no weakening every failure is at the threshold reached by erosion or by thinning ice
check("W = 0: no failure caused by a fracture", all(f["cause"] == "limit" for f in s0["fails"]))
th = [f for f in s0["fails"] if f["cause"] == "limit"]
thin = 0
for f in th:
    H0 = ice_at(s0["ice"], max(f["t"] - 0.25, 0)); H1 = ice_at(s0["ice"], min(f["t"] + 0.25, 200))
    thin += H1 < H0
check("W = 0: failures fall where the ice is thinning (debuttressing), most of them", thin >= 0.6 * len(th), "%d of %d" % (thin, len(th)))

# the retreating glacier: gone early in both interglacials, back in the late Holocene, gone at the end
sr = gb.simulate({"ice": "retreat"}); ir = sr["ice"]
gone = lambda a0, a1: all(v[1] == 0 for v in ir if 200 - a0 <= v[0] <= 200 - a1)
stade = max(v[1] for v in ir if 200 - 125 <= v[0] <= 200 - 122)
check("retreat: no ice 127.5-125.5 ka, a small stade 125-122 ka, none 121.5-118.5 and 9-5 ka, ice in the late Holocene, none at the end",
      gone(127.5, 125.5) and 0.15 < stade < 0.45 and gone(121.5, 118.5) and gone(9, 5) and max(v[1] for v in ir if v[0] >= 199) > 0.3 and ir[-1][1] == 0,
      "stade max %.2f, ice-free %.2f kyr" % (stade, 200 - ice_time(ir)))
check("retreat: no fracture where the ice is gone (buttressing unchanged)",
      all(erosion_on(ir, f["t"] - 1e-9) or erosion_on(ir, f["t"] + 1e-9) for f in sr["fracs"]))
check("retreat: without ice the threshold is at most T0 (no buttressing)",
      all(T <= 1 + 1e-12 for t, T in sr["thr"] if not erosion_on(ir, t) and not erosion_on(ir, t - 0.25)))
# typical interglacial retreat: the envelope in the three interglacial retreats is (1 - igr)·LIA, the stade igr·0.28 above it; nothing else moves
def ig_env(h, a): return gb.envelope(200 - a, 200, gb.ice_keys(dict(gb.DEFAULTS, ice="retreat", igr=h)))
check("igr: envelope in the three interglacial retreats (128-125, 122-118, 10-4.5 ka) = (1 − igr)·0.45, the stade igr·0.28 above it",
      all(abs(ig_env(h, a) - (1 - h) * gb.IG_LIA) < 1e-12 for h in (0, 0.25, 0.5, 0.9, 1) for a in (128, 126.5, 125, 122, 120, 118, 10, 8, 6, 4.5))
      and all(abs(ig_env(h, 123.5) - ((1 - h) * gb.IG_LIA + h * 0.28)) < 1e-12 for h in (0, 0.25, 0.5, 0.9, 1)))
check("igr: the glacials, the Little Ice Age maximum and the final (anthropogenic) retreat are not changed",
      all(abs(ig_env(h, a) - ig_env(1, a)) < 1e-12 for h in (0, 0.5) for a in [0, 0.3] + list(range(19, 111)) + list(range(135, 201))))
check("igr = 1 is the retreating history as it was; the thick history ignores igr",
      gb.simulate({"ice": "retreat", "igr": 1})["ice"] == gb.simulate({"ice": "retreat"})["ice"] and gb.fingerprint({"igr": 0.3}) == gb.fingerprint()
      and gb.fingerprint({"ice": "retreat", "load": 1, "capped": 1}) == "1150 1482 309 23 1528.863128015 2265.358640284 502.180123418")
runs = [gb.simulate({"ice": "retreat", "igr": h})["ice"] for h in (0, 0.5, 0.9, 1)]
free = [200 - ice_time(r_) for r_ in runs]
def low(r_, a0, a1): return min(v[1] for v in r_ if 200 - a0 <= v[0] <= 200 - a1)
lows = [[low(r_, a0, a1) for r_ in runs[:3]] for a0, a1 in ((127.5, 125.5), (121.5, 118.5), (9, 5))]
check("igr < 1: ice through all three interglacial retreats (no ice-free time at all; 12.5 kyr at igr = 1), thinner the larger igr; gone at the end whatever igr",
      free[0] == free[1] == free[2] == 0 and free[3] == 12.5 and all(l[0] > l[1] > l[2] > 0 for l in lows) and all(r_[-1][1] == 0 for r_ in runs),
      "ice-free kyr %s, lowest ice in each retreat at igr 0 / 0.5 / 0.9: %s" % (free, [["%.3f" % v for v in l] for l in lows]))
# B: the threshold's whole response to the ice scales with it; at B = 0 the glacier does nothing to the threshold
sB0 = gb.simulate({"B": 0, "ice": "retreat"})
check("B = 0: threshold = T0 throughout, no fractures, relief starts at T0", all(abs(T - 1) < 1e-12 for t, T in sB0["thr"]) and not sB0["fracs"] and sB0["path"][0][1] == 1)
nfr = [len(gb.simulate({"B": b})["fracs"]) for b in (0.5, 1, 2)]
check("fractures in proportion to B (the quota is in threshold units)", abs(nfr[1] / nfr[0] - 2) < 0.1 and abs(nfr[2] / nfr[1] - 2) < 0.1, str(nfr))
check("ice independent of B", gb.simulate({"B": 0.3})["ice"] == gb.simulate({})["ice"])
# loading counts for less: load = 1 is the rule as it was (fingerprints of 2026-12-06, before the change)
check("load = 1 reproduces the model before loading was discounted (thick and retreating fingerprints)",
      gb.fingerprint({"load": 1, "capped": 1}) == "981 1144 142 21 1582.973815698 2035.905567635 546.738034185"
      and gb.fingerprint({"load": 1, "ice": "retreat", "capped": 1}) == "1150 1482 309 23 1528.863128015 2265.358640284 502.180123418")
# landslide size: a multiple of the size range, nothing else; the ice and the fracture quotas do not depend on it
check("size = s is the size range [s*dMin, s*dMax] (fingerprints equal), and size = 1 the model as it was",
      all(gb.fingerprint({"size": z, "ice": i}) == gb.fingerprint({"dMin": z * 0.05, "dMax": z * 0.5, "ice": i}) for z in (0.2, 0.5, 2, 3) for i in ("thick", "retreat"))
      and gb.fingerprint({"size": 1}) == gb.fingerprint() and gb.simulate({"size": 3})["ice"] == gb.simulate({})["ice"])
szr = []
for z in (0.2, 0.5, 1, 2, 3):
    for i in ("thick", "retreat"):
        fl = gb.simulate({"size": z, "ice": i})["fails"]
        szr.append((z, i, len(fl), sum(f["frm"] - f["to"] for f in fl) / len(fl), max(f["frm"] - f["to"] for f in fl), sum(1 for f in fl if f["frm"] - f["to"] < f["lim"] - f["to"] - 1e-12 or f["to"] > f["lim"] - f["d"] + 1e-12)))
check("larger size: fewer landslides, larger mean drop (both histories)",
      all(szr[k][2] > szr[k + 2][2] and szr[k][3] < szr[k + 2][3] for k in range(len(szr) - 2)),
      "; ".join("x%g %s: %d slides, mean %.3f, max %.3f, %d capped" % r_ for r_ in szr))
# landslides do not scale with relief (2026-12-06): capped = 1 is the rule as it was
check("capped = 1 reproduces the model before the drop was freed from the relief (thick and retreating fingerprints)",
      gb.fingerprint({"capped": 1}) == "927 1041 94 20 1535.975679468 1889.434530619 546.738034185"
      and gb.fingerprint({"capped": 1, "ice": "retreat"}) == "1043 1265 198 24 1435.923458351 2013.873351298 502.180123418")
def ice_near(s, t):
    ice = s["ice"]; n = len(ice) - 1; i = min(max(int(t / 200 * n), 0), n - 1)
    return max(ice[i][1], ice[i + 1][1])
def by_ice(cap, rmin=-1e9):
    lo = []; hi = []; cut = 0
    for sd in range(1, 41):
        s = gb.simulate({"ice": "retreat", "seed": sd, "capped": cap, "Rmin": rmin})
        for f in s["fails"]:
            (lo if ice_near(s, f["t"]) < 0.2 else hi if ice_near(s, f["t"]) >= 0.6 else []).append(f["frm"] - f["to"])
            cut += f["frm"] - f["to"] < f["d"] - 2e-9
    return sum(lo) / len(lo), sum(hi) / len(hi), len(lo), len(hi), cut
bf = by_ice(0); bc = by_ice(1); bt = by_ice(0, 0.6)
check("mean drop with little or no ice (H < 0.2) is that under thick ice (H ≥ 0.6) to 10 %, no drop cut short (retreating, 40 seeds); capped it was a sixth smaller, with drops cut short",
      abs(bf[0] / bf[1] - 1) < 0.1 and bf[4] == 0 and bc[0] / bc[1] < 0.9 and bc[4] > 0,
      "free: %.3f vs %.3f (%d, %d landslides), %d cut short; capped: %.3f vs %.3f, %d cut short" % (bf[:5] + (bc[0], bc[1], bc[4])))
# trimmed at the foot of the graph (2026-12-07): Rmin far below is the rule of 2026-12-06
check("Rmin far below reproduces the untrimmed model (retreating, and size × 3)",
      gb.fingerprint({"ice": "retreat", "Rmin": -1e9}) == "1039 1259 198 22 1391.162509632 1999.570889281 502.180123418"
      and gb.fingerprint({"ice": "retreat", "size": 3, "Rmin": -1e9}) == "1015 1221 198 8 978.457629915 1869.882679766 502.180123418")
check("trimmed at Rmin = 0.6 (the default): mean drop with little or no ice still within 15 % of that under thick ice; a minority trimmed (retreating, 40 seeds)",
      abs(bt[0] / bt[1] - 1) < 0.15 and 0 < bt[4] < 0.15 * (bt[2] + bt[3]), "%.3f vs %.3f (%d, %d landslides), %d trimmed" % bt[:5])
lowR = [min(v[1] for v in gb.simulate({"ice": "retreat", "seed": sd, "size": z})["path"]) for sd in range(1, 41) for z in (1, 2)]
check("relief stays at or above Rmin = 0.6 at size × 1 and × 2 (retreating, 40 seeds)", min(lowR) >= 0.6 - 1e-12, "lowest %.4f" % min(lowR))
def rising(s, t):
    bp = butt_poly(s); return ice_at(bp, min(t + 1e-6, 200)) > ice_at(bp, max(t - 1e-6, 0)) + 1e-15
sl0 = gb.simulate({"load": 0, "ice": "retreat"})
check("load = 0: no fracture while the buttressing rises", sl0["fracs"] and not any(rising(sl0, f["t"]) for f in sl0["fracs"]), "%d fractures" % len(sl0["fracs"]))
for ice in ("thick", "retreat"):
    ss = [gb.simulate({"ice": ice, "load": l}) for l in (0, 0.2, 1)]; bp = butt_poly(ss[0])
    up = stress(bp, 0, 200, 1.0) - stress(bp, 0, 200, 0.0); dn = stress(bp, 0, 200, 0.0)
    nf = [len(s_["fracs"]) for s_ in ss]; ex = [(dn + l * up) / 0.025 for l in (0, 0.2, 1)]
    check("fractures = (falls + load × rises of buttressing) / mean quota, %s" % ice, all(abs(a - b) <= 0.04 * b + 1 for a, b in zip(nf, ex)),
          "falls %.2f, rises %.2f T0; fractures %s, expected %s" % (dn, up, nf, ["%.0f" % v for v in ex]))
    def sat(s_):
        b2 = butt_poly(s_); ls = [1 + ice_at(b2, 0.25 * k) - gb.value_at(s_["thr"], 0.25 * k) for k in range(801)]
        return 100 * sum(l > 0.24 for l in ls) / 801, 100 * sum(l > 0.15 for l in ls) / 801
    print("     %s: share of the record with > 80 %% / > 50 %% of the cohesion lost: load 0.2 %.0f %% / %.0f %%, load 1 %.0f %% / %.0f %%; landslides %d vs %d" % ((ice,) + sat(ss[1]) + sat(ss[2]) + (len(ss[1]["fails"]), len(ss[2]["fails"]))))
# the curves do not know where zero relief is: shift T0, floor and R0 together and they shift with them
for c in [{}, {"ice": "retreat"}, {"ice": "retreat", "W": 2.4, "E": 0.1, "B": 0.4}]:
    a = gb.simulate(c); b = gb.simulate(dict(c, T0=10.0, floor=9.7, R0=10.3, Rmin=9.6))
    check("relief and threshold shift by 9 when T0, floor, R0 and Rmin do (same events) %s" % c, len(a["path"]) == len(b["path"]) and len(a["fails"]) == len(b["fails"]) and len(a["fracs"]) == len(b["fracs"])
          and max(abs(q[1] - p_[1] - 9) for p_, q in zip(a["path"], b["path"])) < 1e-9 and max(abs(q[1] - p_[1] - 9) for p_, q in zip(a["thr"], b["thr"])) < 1e-9)
check("thick history unchanged by the retreat option (fingerprint, at the B = 0.5 of when it was pinned)", gb.fingerprint({"B": 0.5, "load": 1, "capped": 1}) == "909 1001 70 22 1180.597727950 1407.095841027 546.738034185")

# independent time-stepped integration of the same rules (same random streams, same order)
def stepped(params, dt):
    p = dict(gb.DEFAULTS); p.update(params)
    ice = gb.make_ice(p); nd = gb.make_sizes(p); nq = gb.make_quotas(p)
    E = p["E"] * p["Eref"]; t = 0.0; bp = [[v[0], p["B"] * gb.butt(v[1], p)] for v in ice]; R = min(p["R0"], 1 + bp[0][1]); D = 0.0; acc = 0.0; q = nq(); out = []; bo = bp[0][1]
    n = int(round(p["tmax"] / dt))
    for k in range(1, n + 1):
        t = p["tmax"] * k / n; bn = ice_at(bp, t); acc += abs(bn - bo) * (p["load"] if bn > bo else 1.0); bo = bn; R += (E if erosion_on(ice, t - 0.5 * dt) else 0.0) * dt
        if acc >= q: D += p["W"] * q; acc -= q; q = nq()
        Dc = max(1 - p["floor"], 0.0)
        T = 1 - (Dc * (1 - math.exp(-D / Dc)) if Dc > 0 else 0.0) + ice_at(bp, t)
        if R >= T:
            d = nd(); Rn = max(T - d, min(p["Rmin"], T - max(p["size"], 0.01) * min(p["dMin"], p["dMax"])))
            if p["capped"]: Rn = max(Rn, p["floor"] + (1 - p["dFrac"]) * max(R - p["floor"], 0))
            if Rn < R: out.append(t); R = Rn
            D = 0.0
    return out, R
for c in [{}, {"W": 0}, {"E": 2}, {"ice": "retreat"}, {"ice": "retreat", "seed": 5}]:
    ex = gb.simulate(c); tf = [f["t"] for f in ex["fails"]]; errs = []
    for dt in [0.01, 0.0025, 0.000625, 0.00015625, 0.0000390625]:
        ts, Rend = stepped(c, dt)
        errs.append((len(ts) == len(tf), max([abs(a - b) for a, b in zip(ts, tf)] + [0]), abs(Rend - ex["path"][-1][1])))
    # first order, in steps (each error is set by where single events fall on the step grid):
    # failure-time errors fall at every refinement; the R_end error is smallest at the finest
    # step (it can rise in between: with the frictional floor, 2026-11-27, the retreating
    # history's last landslide is pinned to the floor or not according to an event order that
    # coarse steps get wrong); both at an order ≥ 0.5 over the 64-fold refinement (≥ 8×)
    # With cohesion-limited damage and the half-of-what-is-left drop rule (2026-11-27) the
    # coarsest step (0.01 kyr) can miss or merge one event and so run a different sequence
    # (failure count off by one for E × 2 and the retreating history), so the count must match
    # and the ≥ 8× improvement hold over the three finer steps (a 16-fold refinement).
    # With loading discounted (2026-12-06) the two coarsest steps (0.01, 0.0025 kyr) run a different
    # sequence for the retreating history (23 landslides for 24), so a fifth, finer step was added
    # and the count and the ≥ 8× improvement are judged over the three finest (0.000625 … 0.0000390625).
    # With the drop freed from the relief (2026-12-06) the default retreating history has a landslide
    # (189.68362) 0.0002 kyr before a fracture (189.6838): a step coarser than that takes them in the
    # other order, the landslide then clears that fracture's damage and a later landslide (189.95) is
    # missed. Only the finest step resolves the tie, so for that case the count and small errors are
    # required there alone, and a retreating history without such a tie (seed 5) carries the order check.
    fine = errs[2:]
    if c == {"ice": "retreat"}:
        ok = errs[-1][0] and errs[-1][1] < 2e-3 and errs[-1][2] < 2e-4
    else:
        ok = all(e[0] for e in fine) and all(b[1] < a[1] for a, b in zip(fine, fine[1:])) and \
            all(errs[-1][2] <= a[2] * (1 + 1e-9) for a in errs) and \
            errs[-1][1] <= fine[0][1] / 8 and errs[-1][2] <= fine[0][2] / 8
    check("time-stepped reference converges to the exact solution %s" % c, ok,
          "failure count same at " + "/".join("yes" if e[0] else "no" for e in errs) + "; worst time error " + " → ".join("%.2g" % e[1] for e in errs) + " kyr, R_end error " +
          " → ".join("%.1e" % e[2] for e in errs) + " (dt 0.01 … 0.0000390625); order %.2f, %.2f" %
          (math.log(errs[0][1] / errs[-1][1]) / math.log(256), math.log(errs[0][2] / errs[-1][2]) / math.log(256)))

# ---- the cross-section (glacial trough) -------------------------------------------------
S0 = gb.SEC_S
def tan_slope(R, C):
    """slope of the tangent from a crest R above the floor to the full trough (the polyline one, as drawn)"""
    return max((R - v[1]) / (1 - v[0]) for v in gb.sec_trough(0.0, max(C, R))[:-1])
wr = wd = wc = 0.0; ok_mono = ok_rm = ok_scarp = ok_steep = ok_ice = ok_lens = ok_trough = ok_bed = ok_cut = True; nls = 0; removed = 0.0
for c in SETS + [{"ice": "retreat", "W": 3}, {"W": 3, "E": 3}, {"R0": 0.2}]:
    s = gb.simulate(c); states = gb.section_states(s); C = gb.sec_C(s["p"]); S = S0 * C; bs = gb.SEC_BASE * s["p"]["T0"]
    for k in range(1, len(states)):
        pre, rel = states[k]["pre"], states[k]["rel"]; f = [f for f in s["fails"] if f["t"] == states[k]["t"] and f["frm"] - f["to"] > gb.EPS][0]
        nls += 1; removed += gb.sec_area(pre) - gb.sec_area(rel)
        wr = max(wr, abs(pre[-1][1] - pre[0][1] - f["frm"] - bs), abs(rel[-1][1] - rel[0][1] - f["to"] - bs))
        wc = max(wc, abs(rel[0][1] - pre[0][1]), abs((pre[-1][1] - rel[-1][1]) - (f["frm"] - f["to"])))   # floor kept, crest down by R - R'
        xs = sorted(set([v[0] for v in pre] + [v[0] for v in rel]))
        ok_rm = ok_rm and all(gb.sec_value(rel, x) <= gb.sec_value(pre, x) + 1e-12 for x in xs)           # only removes rock
        # where rock was removed, the new surface is the failure plane (slope S) or the floor
        zc, zf = rel[-1][1], rel[0][1]
        # the cut is one stretch, from x_cut to the crest; below x_cut nothing changes
        xc = states[k]["xcut"]
        ok_cut = ok_cut and all((gb.sec_value(rel, x) < gb.sec_value(pre, x) - 1e-12) == (x > xc + 1e-12) or abs(gb.sec_value(rel, x) - gb.sec_value(pre, x)) < 1e-12 and x > xc for x in xs) \
            and states[k]["ghost"][0][0] == xc and states[k]["ghost"][-1] == pre[-1]
        sl = states[k]["slope"]; Rn = zc - zf
        ok_scarp = ok_scarp and all(abs(gb.sec_value(rel, x) - (zc - sl * (1 - x))) < 1e-12
                                    for x in xs if gb.sec_value(rel, x) < gb.sec_value(pre, x) - 1e-12) \
            and sl <= S + 1e-12 and sl >= min(S, tan_slope(Rn, C)) - 1e-9 \
            and (abs(sl - S) < 1e-12 or all(gb.sec_value(pre, x) >= zc - sl * (1 - x) - 1e-12 for x in xs))   # gentler only as the tangent
    for t in [0.0, 3.7, 29.9, 64.2, 78.0, 90.0, 101.9, 123.4, 150.05, 171.3, 188.8, 199.9, 200.0]:
        sec = gb.section_at(s, states, t); p = sec["pts"]; zf, zc = p[0][1], p[-1][1]
        wr = max(wr, abs(zc - zf - sec["R"] - bs), abs(sec["Rd"] - sec["R"] - bs)); wd = max(wd, abs(zf + gb.SEC_DATUM * C))                            # relief = R(t); datum = floor
        ok_mono = ok_mono and all(b[0] > a[0] and b[1] >= a[1] - 1e-12 for a, b in zip(p, p[1:])) and p[0][0] == 0 and abs(p[-1][0] - 1) < 1e-12   # at B = 0 the trough meets the crest exactly and sec_min keeps the crossing's x, 1 - 1e-16
        # no benches (every slope > 0), and the slope into the crest is at least the one the last landslide left
        kk = max(j for j in range(len(states)) if states[j]["t"] <= t); Rk = states[kk]["rel"][-1][1] - states[kk]["rel"][0][1]
        ok_steep = ok_steep and all(b[1] > a[1] for a, b in zip(p, p[1:])) \
            and (p[-1][1] - p[-2][1]) / (p[-1][0] - p[-2][0]) >= min(S, tan_slope(Rk, C)) - 1e-9
        # the glacier's bed is smooth at the valley centre (no notch): flat, or the U's first chord
        ok_bed = ok_bed and (p[1][1] - p[0][1]) / p[1][0] <= C / gb.SEC_N + 1e-9
        # carving only removes rock: the surface is never above the one the last landslide left
        kk = max(j for j in range(len(states)) if states[j]["t"] <= t); cur = gb.sec_surface(states[kk]["rel"], sec["Rd"], C)
        ok_trough = ok_trough and all(v[1] <= gb.sec_value(states[kk]["rel"], v[0]) + 1e-12 for v in cur)
        ok_ice = ok_ice and abs(sec["zIce"] - zf - gb.SEC_ICE * C * sec["H"]) < 1e-12 \
            and (sec["H"] > 0 or sec["zIce"] == zf)
        ok_lens = ok_lens and 0 <= sec["weak"] < 1 and (c.get("W", 1) != 0 or sec["weak"] < 1e-12)
check("section: floor-to-crest height = R(t) + the base (SEC_BASE·T0) before and after every landslide and at sampled times", wr < 1e-9, "worst %.1e" % wr)
check("section: the floor is the datum (drawn at -0.45·C)", wd < 1e-12, "worst %.1e" % wd)
check("section: a landslide keeps the floor and lowers the crest by exactly R - R'", wc < 1e-9, "%d landslides, worst %.1e" % (nls, wc))
check("section: a landslide only removes rock", ok_rm and removed > 0, "area removed in all, %.3f" % removed)
check("section: where a landslide removed rock, the surface is one plane to the crest, at slope S or, if gentler, tangent to the trough", ok_scarp)
check("section: a landslide cuts one stretch, from where the plane meets the wall to the crest; the bed below is kept", ok_cut)
check("section: no benches or flat floor, and the slope into the crest is never gentler than the last landslide left it", ok_steep)
check("section: surface rises from the valley centre to the crest", ok_mono)
check("section: the bed at the valley centre is the U (no notch)", ok_bed)
check("section: carving only removes rock (never above the surface the last landslide left)", ok_trough)
check("section: ice to C·H above the floor (over the crest where thicker than the relief); none when the glacier is gone", ok_ice)
check("section: damage lens 0 ≤ D/T_intact < 1, and 0 with no weakening", ok_lens)
# the rock texture's offset: uplift relative to the floor = erosion so far
ok_up = True; wu = 0.0
for c in SETS:
    s = gb.simulate(c); states = gb.section_states(s); E = s["p"]["E"] * s["p"]["Eref"]; prev = 0.0
    for k in range(0, 801):
        t = 0.25 * k; u = gb.section_at(s, states, t)["up"]
        ok_up = ok_up and -1e-12 <= u - prev <= E * 0.25 + 1e-9 and (k == 0 or erosion_on(s["ice"], t - 0.125) or abs(u - prev) < 1e-12)
        prev = u
    wu = max(wu, abs(prev - E * ice_time(s["ice"])))
check("section: the rock rises past the floor at E with ice, not at all without, and never falls (texture offset = erosion so far)", ok_up and wu < 1e-9, "worst %.1e" % wu)
print("section fingerprint (GS.glacier.sectionFingerprint() in the browser):")
for c in [{}, {"ice": "retreat"}, {"ice": "retreat", "W": 0, "E": 0.25}, {"B": 1.6, "ice": "retreat", "igr": 0.6}]:
    print("  ", c, gb.section_fingerprint(c))

print("fingerprint (GS.glacier.fingerprint() in the browser):")
for c in [{}, {"W": 0}, {"E": 2, "W": 0.6}, {"ice": "retreat"}, {"ice": "retreat", "W": 0, "E": 0.25},
          {"ice": "retreat", "igr": 0}, {"ice": "retreat", "igr": 0.6}, {"B": 0.4}, {"B": 1.6, "ice": "retreat", "igr": 0.6}, {"size": 0.2}, {"size": 3, "ice": "retreat"}, {"size": 2, "W": 2, "seed": 9}]:
    print("  ", c, gb.fingerprint(c))
print("\n%d failed" % len(fails) if fails else "\nall passed")
sys.exit(1 if fails else 0)
