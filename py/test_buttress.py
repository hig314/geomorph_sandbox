"""
test_buttress.py — the buttressed valley wall (d2_across/buttress_model.js mirror).
Run: /opt/anaconda3/bin/python3 py/test_buttress.py
"""
import sys, os, math
sys.path.insert(0, os.path.dirname(__file__))
import buttress as b

G, DEG = b.G, b.DEG
fails = []
def check(name, ok, detail=""):
    print(("PASS " if ok else "FAIL ") + name + ("  [" + detail + "]" if detail else ""))
    if not ok: fails.append(name)

def rel(a, c): return abs(a - c) / max(abs(c), 1e-30)

# ---- polygon utilities
sq = [(0, 0), (2, 0), (2, 1), (0, 1)]
a, cx, cz = b.area_centroid(sq)
check("area/centroid of a 2x1 rectangle", abs(a - 2) < 1e-12 and abs(cx - 1) < 1e-12 and abs(cz - 0.5) < 1e-12)
h = b.clip(sq, 0, 1, 0.25)
check("clip keeps the part below z = 0.25", abs(b.area_centroid(h)[0] - 0.5) < 1e-12)

# ---- hydrostatic closure: pore pressure on the whole boundary = buoyancy (why no U, V terms)
def boundary_water(poly, zw, rho_w=1000.0, n=4000):
    fx = fz = 0.0
    for i in range(len(poly)):
        x0, z0 = poly[i]; x1, z1 = poly[(i + 1) % len(poly)]
        dx, dz = x1 - x0, z1 - z0; ln = math.hypot(dx, dz)
        if ln == 0: continue
        nx, nz = -dz / ln, dx / ln
        for k in range(n):
            z = z0 + (k + 0.5) / n * dz
            pw = rho_w * G * max(0.0, zw - z)
            fx += pw * ln / n * nx; fz += pw * ln / n * nz
    return fx, fz
poly = [(0, 0), (300, 150), (300, 400), (120, 400)]
for zw in [500.0, 200.0]:
    fx, fz = boundary_water(poly, zw)
    asub = b.area_centroid(b.clip(poly, 0, 1, zw))[0]
    check("closed-boundary water force = buoyancy (zw = %g)" % zw, abs(fx) < 1e-3 * fz and rel(fz, 1000 * G * asub) < 1e-4,
          "Fz %.4e vs %.4e" % (fz, 1000 * G * asub))

# ---- ice load
p = b.params(zi=300.0, fw=0.0)
blk = b.planar_block(p, 0.0, 1.0)
L = b.loads(p, blk, 0.0)
ice = [f for f in L[1:]]
fmag = math.hypot(sum(f[2] for f in ice), sum(f[3] for f in ice))
exact = p["rho_i"] * G * 300.0 ** 2 / (2 * math.sin(p["alpha"] * DEG))
check("face load = rho_i g zi^2 / (2 sin alpha) with no water", rel(fmag, exact) < 1e-3, "%.4e vs %.4e" % (fmag, exact))
ang = math.atan2(-sum(f[3] for f in ice), sum(f[2] for f in ice)) / DEG
check("face load acts normal to the face, inward", abs(ang - (90 - p["alpha"])) < 1e-6, "%.6f deg below horizontal" % ang)
ta = math.tan(p["alpha"] * DEG)
check("the basal plane through the toe is not loaded (both ends on the ground)",
      all(abs(f[1] - f[0] * ta) < 1e-6 and f[1] < 300.0 for f in ice), "%d point forces" % len(ice))
L1 = [f for f in b.loads(b.params(zi=257.3, fw=0.7), blk, b.water_level(b.params(zi=257.3, fw=0.7)))[1:] if f[2] != 0]
q = b.params(zi=257.3, fw=0.7); zwq = b.water_level(q); n = 20000; ln = 600.0 / math.sin(q["alpha"] * DEG)
num = sum(b.p_eff(q, (k + 0.5) / n * 600.0, zwq) for k in range(n)) * ln / n
num_m = sum(b.p_eff(q, (k + 0.5) / n * 600.0, zwq) * (k + 0.5) / n * 600.0 for k in range(n)) * ln / n
fe = sum(math.hypot(f[2], f[3]) for f in L1); me = sum(math.hypot(f[2], f[3]) * f[1] for f in L1)
check("face load and its height of action exact at an arbitrary z_i, z_w", rel(fe, num) < 1e-6 and rel(me / fe, num_m / num) < 1e-6,
      "%.6e vs %.6e, z %.3f vs %.3f" % (fe, num, me / fe, num_m / num))
p2 = b.params(zi=700.0, fw=0.0)
blk2 = b.planar_block(p2, 0.0, 0.5)
bench = [f for f in b.loads(p2, blk2, 0.0)[1:] if abs(f[1] - p2["Hw"]) < 1e-6]
check("bench load = ice overburden over the bench", rel(-sum(f[3] for f in bench), p2["rho_i"] * G * 100.0 * (blk2[2][0] - blk2[3][0])) < 1e-9)
# effective pressure at the foot vanishes at flotation, and grows upward below z_w
pf = b.params(zi=300.0, fw=1.0); zwf = b.water_level(pf)
check("flotation: p_e = 0 at the foot", b.p_eff(pf, 0.0, zwf) < 1e-6)
check("flotation: p_e > 0 higher up (water gradient > ice gradient)", b.p_eff(pf, 100.0, zwf) > 0 and
      abs(b.p_eff(pf, 100.0, zwf) - (pf["rho_w"] - pf["rho_i"]) * G * 100.0) < 1e-6)

# ---- planar: analytic limits
pd = b.params(zi=0.0, cj=0.0)
fs_set = [b.planar_fs(pd, b.planar_block(pd, ze, f), 0.0) for ze in [0, 100, 400] for f in [0.2, 0.7, 1.0]]
ex = math.tan(pd["phij"] * DEG) / math.tan(pd["beta"] * DEG)
check("dry, c = 0: FS = tan phi / tan beta for every block", max(abs(x - ex) for x in fs_set) < 1e-9, "%.6f" % ex)
fs_sub = [b.planar_fs(pd, b.planar_block(pd, ze, f), zw) for ze in [0, 200] for f in [0.3, 1.0] for zw in [100.0, 1000.0]]
check("submerged, c = 0: buoyancy leaves FS unchanged", max(abs(x - ex) for x in fs_sub) < 1e-9)

def planar_total_stress(p, poly, zw, n=2000):
    """independent check: saturated weight, water pressure on every edge but the base,
    effective ice on the exposed edges, then N' = N_total - U on the base"""
    bt = p["beta"] * DEG
    a, _, _ = b.area_centroid(poly)
    fx, fz = 0.0, -p["rho_r"] * G * a
    U = 0.0
    tol = 1e-6 * p["Hw"]
    for i in range(len(poly)):
        x0, z0 = poly[i]; x1, z1 = poly[(i + 1) % len(poly)]
        dx, dz = x1 - x0, z1 - z0; ln = math.hypot(dx, dz)
        if ln < tol: continue
        nx, nz = -dz / ln, dx / ln
        exposed = (b.on_ground(p, x0, z0, tol) and b.on_ground(p, x1, z1, tol) and b.on_ground(p, x0 + dx / 2, z0 + dz / 2, tol))
        for k in range(n):
            z = z0 + (k + 0.5) / n * dz
            pw = p["rho_w"] * G * max(0.0, zw - z)
            if i == 0: U += pw * ln / n; continue
            pe = b.p_eff(p, z, zw) if (exposed and p["zi"] > 0) else 0.0
            fx += (pw + pe) * ln / n * nx; fz += (pw + pe) * ln / n * nz
    T = -fx * math.cos(bt) - fz * math.sin(bt)
    N = fx * math.sin(bt) - fz * math.cos(bt) - U
    lb = math.hypot(poly[1][0] - poly[0][0], poly[1][1] - poly[0][1])
    return (p["cj"] * lb + max(N, 0) * math.tan(p["phij"] * DEG)) / T
for zi, fw, ze, f in [(300, 0.6, 0, 0.6), (450, 0.9, 100, 1.0), (700, 0.5, 0, 0.4), (200, 1.0, 50, 0.8)]:
    q = b.params(zi=float(zi), fw=fw)
    zw = b.water_level(q); blk = b.planar_block(q, float(ze), f)
    fa = b.planar_fs(q, blk, zw); fb = planar_total_stress(q, blk, zw)
    check("planar buoyant = total-stress formulation (zi %d, fw %.1f)" % (zi, fw), rel(fa, fb) < 2e-4, "%.6f vs %.6f" % (fa, fb))

# ---- Bishop
pb = b.params(zi=0.0)
E = (0.0, 0.0); B = (b.crest_x(pb) + 300.0, pb["Hw"])
xc, zc, R = b.circle_from(E, B, 1e-4)
sl = b.bishop_slices(pb, xc, zc, R, E, B, 0.0)
fs_flat = b.bishop_fs(pb, sl, R)
th = math.atan2(B[1] - E[1], B[0] - E[0])
blk = [E, B, (b.crest_x(pb), pb["Hw"])]
W = pb["rho_r"] * G * b.area_centroid(blk)[0]; Lc = math.hypot(B[0] - E[0], B[1] - E[1])
ex = (pb["cm"] * Lc + W * math.cos(th) * math.tan(pb["phim"] * DEG)) / (W * math.sin(th))
check("Bishop on a near-flat circle = rigid planar block", rel(fs_flat, ex) < 2e-3, "%.5f vs %.5f" % (fs_flat, ex))
E = (100 / math.tan(pb["alpha"] * DEG), 100.0); B = (b.crest_x(pb) + 400.0, pb["Hw"])
xc, zc, R = b.circle_from(E, B, 0.2)
for zi, fw in [(0.0, 0.0), (400.0, 0.0), (400.0, 0.8), (700.0, 0.6)]:
    fl = []
    for nS in [30, 240]:
        q = b.params(zi=zi, fw=fw, nS=nS); zw = b.water_level(q)
        fl.append(b.bishop_fs(q, b.bishop_slices(q, xc, zc, R, E, B, zw), R))
    check("Bishop converges in slice count (zi %g, fw %.1f): 30 vs 240 slices" % (zi, fw), rel(fl[0], fl[1]) < 5e-3, "%.5f vs %.5f" % tuple(fl))

def bishop_total_stress(p, xc, zc, R, E, Bp, zw, n=400):
    """independent Bishop: saturated slice weights, pore pressure u on the base, water +
    effective ice on the exposed top; vertical loads in N, all loads in the moment"""
    xs = [E[0] + (Bp[0] - E[0]) * k / n for k in range(n + 1)]
    c, tp = p["cm"], math.tan(p["phim"] * DEG)
    rows = []; Md = 0.0
    for k in range(n):
        x0, x1 = xs[k], xs[k + 1]; xm = 0.5 * (x0 + x1)
        zb0 = zc - math.sqrt(R * R - (x0 - xc) ** 2); zb1 = zc - math.sqrt(R * R - (x1 - xc) ** 2)
        zbm = zc - math.sqrt(R * R - (xm - xc) ** 2)
        g0, g1 = b.ground(p, x0), b.ground(p, x1); gm = b.ground(p, xm)
        bw = x1 - x0
        W = p["rho_r"] * G * (gm - zbm) * bw
        # top: total stress (water + effective ice) normal to the ground
        tl = math.hypot(bw, g1 - g0); nx, nz = (g1 - g0) / tl, -bw / tl   # inward normal of the top
        sig = p["rho_w"] * G * max(0.0, zw - gm) + b.p_eff(p, gm, zw)
        Fx, Fz = sig * tl * nx, sig * tl * nz
        u = p["rho_w"] * G * max(0.0, zw - zbm)
        st = (xm - xc) / R; ct = math.sqrt(1 - st * st)
        Wv = W - Fz
        rows.append((bw, st, ct, Wv, u))
        Md += W * (xm - xc) + Fx * (gm - zc) - Fz * (xm - xc)
    F = 1.0
    for _ in range(100):
        num = sum((c * bw + (Wv - u * bw) * tp) / (ct + st * tp / F) for bw, st, ct, Wv, u in rows)
        F = R * num / Md
    return F
for zi, fw in [(0.0, 0.0), (400.0, 0.0), (400.0, 0.8), (300.0, 1.0)]:
    q = b.params(zi=zi, fw=fw, nS=240); zw = b.water_level(q)
    fa = b.bishop_fs(q, b.bishop_slices(q, xc, zc, R, E, B, zw), R)
    fb = bishop_total_stress(q, xc, zc, R, E, B, zw)
    check("Bishop buoyant = total-stress with base pore pressure (zi %g, fw %.1f)" % (zi, fw), rel(fa, fb) < 3e-3, "%.5f vs %.5f" % (fa, fb))

# ---- toppling: the general loads reproduce Goodman & Bray's terms on a rectangle
pt = b.params(zi=0.0, delta=70.0)   # single-column tests pinned to delta = 70 (tan delta = 2.75)
e1, e2 = b.topple_frame(pt)
t, y = 10.0, 60.0
rect = [(0, 0), (t * e1[0], t * e1[1]), (t * e1[0] + y * e2[0], t * e1[1] + y * e2[1]), (y * e2[0], y * e2[1])]
Lr = b.loads(pt, rect, -1e9)
psi = (90 - pt["delta"]) * DEG
W = pt["rho_r"] * G * t * y
tau = sum(f[0] * f[3] - f[1] * f[2] for f in Lr)
check("weight moment about the toe corner = (W/2)(y sin psi - t cos psi)", rel(tau, W / 2 * (y * math.sin(psi) - t * math.cos(psi))) < 1e-9)
F1 = sum(f[2] * e1[0] + f[3] * e1[1] for f in Lr); F2 = sum(f[2] * e2[0] + f[3] * e2[1] for f in Lr)
check("weight components along / normal to the base = -W sin psi, -W cos psi", rel(F1, -W * math.sin(psi)) < 1e-9 and rel(F2, -W * math.cos(psi)) < 1e-9)

def one(y, t, phip, mode="block", sigt=0.0):
    q = b.params(zi=0.0, delta=70.0, phip=phip, phid=30.0, topMode=mode, sigt=sigt)
    W = q["rho_r"] * G * t * y
    c = dict(F1=-W * math.sin(psi), F2=-W * math.cos(psi), tau=W / 2 * (y * math.sin(psi) - t * math.cos(psi)), M=y, L=y)
    q["tcol"] = t
    return q, [c]
for yy, phip, want in [(20.0, 40.0, "s"), (40.0, 40.0, "t"), (20.0, 15.0, "l")]:
    q, cols = one(yy, 10.0, phip)
    P0, modes = b.topple_sweep(q, cols)
    check("single column h/t = %.0f/10 (tan delta = %.2f), phi_p %.0f: mode %s" % (yy, math.tan(pt["delta"] * DEG), phip, want), modes[0] == want)
q, cols = one(20.0, 10.0, 15.0)
check("single sliding column: FS = tan phi_p / tan psi", rel(b.topple_fs(q, cols), math.tan(15 * DEG) / math.tan(psi)) < 1e-6)
# flexural: the column is at the limit when sigma_t = 6 M_O / t^2 - N / t
q, cols = one(80.0, 10.0, 40.0, "flexural")
c = cols[0]; tO = c["tau"] - 0.5 * 10.0 * c["F2"]; N = -c["F2"]
st_lim = 6 * tO / 100.0 - N / 10.0
q["sigt"] = st_lim * 1.001; ok1 = b.topple_sweep(q, cols)[0] == 0
q["sigt"] = st_lim * 0.999; ok2 = b.topple_sweep(q, cols)[0] > 0
check("flexural single column fails just below sigma_t = 6M/t^2 - N/t", ok1 and ok2, "%.3f MPa" % (st_lim / 1e6))

# ---- fixed surface: the presumed landslide
pc = b.params(zi=0.0, surf="critical"); rc = b.evaluate(pc)
blk = rc["planar"][1]; ci = rc["rot"][1]
L = math.hypot(ci[4][0] - ci[3][0], ci[4][1] - ci[3][1])
s_ = ci[2] - math.sqrt(ci[2] ** 2 - L * L / 4)
pf = b.params(zi=0.0, surf="fixed", ze=blk[0][1], dcrack=blk[1][0] - b.crest_x(pc), zE=ci[3][1], dB=ci[4][0] - b.crest_x(pc), rS=s_ / L, zt=rc["topple"][2])
rf = b.evaluate(pf)
check("fixed surface set to the searched critical one gives the searched FS (all modes)",
      rel(rf["planar"][0], rc["planar"][0]) < 1e-9 and rel(rf["rot"][0], rc["rot"][0]) < 1e-6 and rel(rf["topple"][0], rc["topple"][0]) < 1e-9,
      "%.6f %.6f %.6f" % (rf["planar"][0], rf["rot"][0], rf["topple"][0]))
rows = [b.evaluate(b.params(zi=float(zi), fw=0.0)) for zi in range(0, 801, 50)]
for k, nm in [("planar", "planar"), ("rot", "rotational"), ("topple", "toppling")]:
    seq = [r[k][0] for r in rows]
    check("fixed %s FS rises as the ice buries it (dry)" % nm, all(seq[i + 1] >= seq[i] - 1e-9 for i in range(len(seq) - 1)), " ".join("%.2f" % s for s in seq[::4]))
r0 = b.evaluate(b.params(zi=0.0)); rH = b.evaluate(b.params(zi=600.0))
check("the default landslides lose most of their stability without ice (FS(0) < 0.6 FS(crest))",
      all(r0[k][0] < 0.6 * rH[k][0] for k in ["planar", "rot", "topple"]),
      "%.3f %.3f %.3f" % (r0["planar"][0], r0["rot"][0], r0["topple"][0]))
check("an inadmissible fixed circle reports None", b.evaluate(b.params(rS=0.3))["rot"][0] is None)

# ---- tuning the failure angles: equal FS with the ice up to the crest
pd = b.params()
rf = b.evaluate(b.params(zi=pd["Hw"]))
fsf = [rf["planar"][0], rf["rot"][0], rf["topple"][0]]
check("defaults: the three toe-at-the-base surfaces have equal FS (2.5) with ice to the crest",
      max(abs(x - 2.5) for x in fsf) < 2.5e-3, " ".join("%.5f" % x for x in fsf))
for tgt in [2.5, 3.0, 4.0]:
    tu = b.tune(pd, tgt)
    ok = all(tu[k][0] is not None and abs(tu[k][1] - tgt) < 1e-6 for k in tu)
    check("tune hits FS = %.1f at full ice in every mode" % tgt, ok, " ".join("%s %.3f" % (k, tu[k][0]) for k in tu if tu[k][0] is not None))
tu = b.tune(pd, 1.8)
check("tune reports no angle below the planar and rotational minima (FS 1.8; minima 2.12, 1.92)", tu["planar"][0] is None and tu["rot"][0] is None and tu["topple"][0] is not None)
lo = b.tune(b.params(beta=20.0), 2.5)["planar"][0]; hi = b.tune(b.params(beta=44.0), 2.5)["planar"][0]
check("planar FS(beta) has two roots; tune takes the one nearest the current beta", lo < 34 < hi, "%.2f, %.2f" % (lo, hi))
q = b.set_angle(pd, "rot", 45.0)
check("set_angle / chord_angle round trip (rotational)", abs(b.chord_angle(q) - 45.0) < 1e-9)

# ---- equalizing: lock some parameters, vary the rest until the three FS agree
pd = b.params()
ang = [("beta", 10.0, 44.5), ("chord", 5.0, 44.9), ("psib", 1.0, 70.0)]
e = b.equalize(pd, ang, target=2.45)
tu = b.tune(pd, 2.45)
check("equalize over the three angles reproduces tune (target 2.45, steep roots)",
      e["err"] < 1e-4 and abs(e["x"][0] - tu["planar"][0]) < 1e-3 and abs(e["x"][1] - tu["rot"][0]) < 1e-3 and abs(e["x"][2] - tu["topple"][0]) < 1e-3,
      "%s vs %s" % (" ".join("%.4f" % x for x in e["x"]), " ".join("%.4f" % tu[k][0] for k in ["planar", "rot", "topple"])))
st = [("cj", 0.0, 2e6), ("cm", 0.0, 3e6), ("sigt", 0.0, 2e7)]
e = b.equalize(pd, st, target=3.0)
q = e["params"]
same = all(q[k] == pd[k] for k in pd if k not in ("cj", "cm", "sigt", "dB"))
check("equalize over three strengths hits FS 3.0 and leaves every locked parameter alone", e["err"] < 1e-4 and same and abs(b.chord_angle(q) - b.chord_angle(pd)) < 1e-9,
      " ".join("%.4f" % x for x in e["fs"]))
e = b.equalize(pd, [("beta", 10.0, 44.5), ("cm", 0.0, 3e6), ("sigt", 0.0, 2e7), ("phid", 10.0, 60.0)], target=None, match="current")
f = b.evaluate(e["params"]); fsv = [f["planar"][0], f["rot"][0], f["topple"][0]]
check("free target, matched at the current ice: the three FS agree there", max(fsv) - min(fsv) < 2e-4, " ".join("%.5f" % x for x in fsv))
e = b.equalize(pd, ang, target=1.8)
inb = all(v[1] - 1e-12 <= x <= v[2] + 1e-12 for v, x in zip(ang, e["x"]))
check("infeasible target (1.8, below the planar and rotational minima): reports the miss, stays in bounds", e["err"] > 0.1 and inb, "err %.3f" % e["err"])
e = b.equalize(pd, [("Hw", 300.0, 900.0), ("psib", 1.0, 70.0)], target=None)
check("the rotational surface is held by its chord angle when the wall height varies", abs(b.chord_angle(e["params"]) - b.chord_angle(pd)) < 1e-9)

e = b.equalize(pd, [("phi", 20.0, 50.0), ("psib", 1.0, 70.0)], target=None)
q = e["params"]
check("the shared friction angle varies all four friction angles together",
      q["phij"] == q["phim"] == q["phid"] == q["phip"] == e["x"][0] and e["err"] < 1e-3, "phi %.3f, spread %.2e" % (e["x"][0], e["err"]))
check("defaults: one friction angle for the rock", pd["phij"] == pd["phim"] == pd["phid"] == pd["phip"] == 35.0)

# ---- the sweep (critical surfaces): buttressing and buoyancy act the right way, for all three modes
pq = dict(nE=8, nB=8, nR=6, nT=24, nC=12, nZt=8, surf="critical")
rows = []
for zi in [0, 200, 400, 600, 800]:
    r = b.evaluate(b.params(zi=float(zi), fw=0.0, **pq)); rows.append((r["planar"][0], r["rot"][0], r["topple"][0]))
for k, nm in enumerate(["planar", "rotational", "toppling"]):
    seq = [x[k] for x in rows]
    check("%s FS non-decreasing as the dry ice thickens" % nm, all(seq[i + 1] >= seq[i] - 1e-9 for i in range(len(seq) - 1)), " ".join("%.3f" % s for s in seq))
rows = []
for fw in [0.0, 0.3, 0.6, 0.9, 1.0]:
    r = b.evaluate(b.params(zi=700.0, fw=fw, **pq)); rows.append((r["planar"][0], r["rot"][0], r["topple"][0]))
for k, nm in enumerate(["planar", "rotational", "toppling"]):
    seq = [x[k] for x in rows]
    check("%s FS non-increasing as the water rises under thick ice" % nm, all(seq[i + 1] <= seq[i] + 1e-9 for i in range(len(seq) - 1)), " ".join("%.3f" % s for s in seq))
r0 = b.evaluate(b.params(zi=0.0, **pq)); r1 = b.evaluate(b.params(zi=0.0, fw=1.0, **pq))
check("no ice: the water fraction does nothing (z_w = 0)", r0["planar"][0] == r1["planar"][0] and r0["topple"][0] == r1["topple"][0])

print()
print("fingerprint:", b.fingerprint())
print("%d failures" % len(fails))
sys.exit(1 if fails else 0)
