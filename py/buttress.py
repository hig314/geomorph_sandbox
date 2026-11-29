"""
buttress.py — mirror of d2_across/buttress_model.js: limit equilibrium of a rock valley wall
buttressed by a glacier, for three rigid failure modes (methods: docs/buttress.md).

Section (x, z) per unit width along the valley, metres, N/m. The valley floor is z = 0 for
x < 0; the wall face rises from the toe (0, 0) at angle alpha to the crest (xcr, Hw),
xcr = Hw / tan(alpha); the bench z = Hw lies behind it. Rock occupies
z <= min(Hw, x tan(alpha)) for x >= 0 (a convex region, so clipping by its two half-planes
is exact for every body here).

Loads on any rigid body (a polygon of rock):
  weight      rho_r g A at the centroid
  buoyancy    rho_w g A_sub upward at the centroid of the part below the water table z_w.
              Water permeates the rock freely and is hydrostatic, so the pore pressure on
              the whole closed boundary of the body integrates to exactly this force: the
              base, the back crack and the faces need no separate water forces.
  ice         on each boundary edge lying on the ground surface (face or bench) the
              effective normal stress p_e = max(0, rho_i g (z_i - z) - rho_w g (z_w - z)_+),
              pushing inward: the ice overburden (cryostatic, deviatoric stress neglected)
              minus the water pressure already counted in the buoyancy. This is the
              glaciological effective pressure N = P_i - P_w, here on the wall.
  water level z_w = fw (rho_i / rho_w) z_i: fw = P_w / P_i at the foot of the wall
              (fw = 1 is flotation at the floor; p_e there is zero but grows upward,
              since the water pressure gradient exceeds the ice's).

Failure modes (strength reduction: FS divides tan(phi), c and sigma_t alike):
  planar      a rigid block on one joint dipping beta out of the face, daylighting at z_e,
              with an optional vertical tension crack; FS = (c L + N' tan phi) / T.
              Searched over z_e and the crack position.
  rotational  a rigid circular body in the rock mass, Bishop's simplified method of slices
              with external loads (vertical components in each slice's normal force,
              horizontal ones in the moment). Searched over exit height, entry distance and
              sagitta.
  toppling    columns between joints dipping delta into the slope, on a stepped base
              rising at psi_b from a toe at z_t. Goodman & Bray (1976) block toppling, swept
              from the top column down: each column needs a force P_{n-1} from the one below
              to stop it toppling (moments about its downslope base corner) or sliding
              (base friction); P_0 > 0 at the toe means failure. Flexural mode: the base is
              intact rock with tensile strength sigma_t (cantilever, after Aydan & Kawamoto
              1992): moments about the base centre, resisted by the section capacity
              M = (sigma_t + N/t) t^2 / 6; no base sliding.
"""
import math

G = 9.81
DEG = math.pi / 180.0
FSMAX = 10.0

DEFAULTS = dict(
    Hw=600.0, alpha=45.0, rho_r=2700.0, rho_i=917.0, rho_w=1000.0,
    zi=600.0, fw=0.8,  # ice to the crest, as the JS default
    beta=38.14, cj=100e3, phij=35.0, crack=False,
    cm=400e3, phim=35.0,
    delta=80.0, psib=23.09, tcol=15.0, zt=0.0, phid=35.0, phip=35.0, topMode="flexural", sigt=1e6,
    nE=12, nB=12, nR=8, nS=30, nT=40, nC=30, nZt=12,
    # one friction angle for the rock (user, 2026-11-28): phij = phim = phid = phip = 35
    # angles tuned (tune(p, 2.5)) so the three fixed surfaces, all toeing out at the base of
    # the wall, have the same FS = 2.5 with the ice up to the crest
    # failure surface: "fixed" (one presumed landslide, the ice varied around it) or
    # "critical" (each mode re-searched at every ice level)
    surf="fixed", ze=0.0, dcrack=170.0, zE=0.0, dB=8.65, rS=0.10,
)


def params(**kw):
    p = dict(DEFAULTS); p.update(kw)
    return p


# ---------------------------------------------------------------- geometry
def crest_x(p):
    return p["Hw"] / math.tan(p["alpha"] * DEG)


def ground(p, x):
    if x <= 0: return 0.0
    return min(p["Hw"], x * math.tan(p["alpha"] * DEG))


def water_level(p):
    return min(p["zi"], p["fw"] * p["rho_i"] / p["rho_w"] * p["zi"])


def p_eff(p, z, zw):
    """effective normal stress of the ice on the ground at height z (Pa)"""
    pi = p["rho_i"] * G * (p["zi"] - z) if z < p["zi"] else 0.0
    pw = p["rho_w"] * G * (zw - z) if z < zw else 0.0
    return max(0.0, pi - pw)


def area_centroid(poly):
    a = cx = cz = 0.0
    n = len(poly)
    for i in range(n):
        x0, z0 = poly[i]; x1, z1 = poly[(i + 1) % n]
        cr = x0 * z1 - x1 * z0
        a += cr; cx += (x0 + x1) * cr; cz += (z0 + z1) * cr
    a *= 0.5
    if abs(a) < 1e-12: return 0.0, 0.0, 0.0
    return a, cx / (6 * a), cz / (6 * a)


def clip(poly, a, b, c):
    """Sutherland-Hodgman: keep a x + b z <= c"""
    out = []
    n = len(poly)
    for i in range(n):
        P = poly[i]; Q = poly[(i + 1) % n]
        dp = a * P[0] + b * P[1] - c; dq = a * Q[0] + b * Q[1] - c
        if dp <= 0: out.append(P)
        if (dp < 0 < dq) or (dq < 0 < dp):
            t = dp / (dp - dq)
            out.append((P[0] + t * (Q[0] - P[0]), P[1] + t * (Q[1] - P[1])))
    return out


def clip_rock(p, poly):
    ta = math.tan(p["alpha"] * DEG)
    poly = clip(poly, -ta, 1.0, 0.0)        # z <= x tan(alpha)
    return clip(poly, 0.0, 1.0, p["Hw"])    # z <= Hw


def on_ground(p, x, z, tol):
    ta = math.tan(p["alpha"] * DEG)
    if abs(z - p["Hw"]) < tol and x >= crest_x(p) - tol: return True
    return x >= -tol and z <= p["Hw"] + tol and abs(z - x * ta) < tol * (1 + ta)


def loads(p, poly, zw):
    """point forces [(x, z, Fx, Fz)] on a CCW rock polygon: weight, buoyancy, ice"""
    out = []
    a, cx, cz = area_centroid(poly)
    if a <= 0: return out
    out.append((cx, cz, 0.0, -p["rho_r"] * G * a))
    sub = clip(poly, 0.0, 1.0, zw) if zw > -1e30 else []
    if len(sub) >= 3:
        asub, sx, sz = area_centroid(sub)
        if asub > 0: out.append((sx, sz, 0.0, p["rho_w"] * G * asub))
    if p["zi"] <= 0: return out
    tol = 1e-6 * p["Hw"]
    n = len(poly)
    for i in range(n):
        x0, z0 = poly[i]; x1, z1 = poly[(i + 1) % n]
        dx = x1 - x0; dz = z1 - z0
        ln = math.hypot(dx, dz)
        if ln < tol: continue
        # an edge is exposed only if its ends and its midpoint lie on the ground (a chord
        # from the face to the bench, e.g. a basal plane through the toe, has both ends on it)
        if not (on_ground(p, x0, z0, tol) and on_ground(p, x1, z1, tol)
                and on_ground(p, x0 + 0.5 * dx, z0 + 0.5 * dz, tol)): continue
        if min(z0, z1) >= p["zi"]: continue
        nx = -dz / ln; nz = dx / ln        # inward normal of a CCW polygon edge
        # p_e is linear between the kinks at z_i and z_w (fw <= 1: no other zero): split
        # the edge there and put each piece's resultant at its centre of pressure (exact)
        ts = [0.0, 1.0]
        for zk in (p["zi"], zw):
            if abs(dz) > tol and min(z0, z1) < zk < max(z0, z1): ts.append((zk - z0) / dz)
        ts.sort()
        for k in range(len(ts) - 1):
            ta_, tb_ = ts[k], ts[k + 1]
            pa = p_eff(p, z0 + ta_ * dz, zw); pb = p_eff(p, z0 + tb_ * dz, zw)
            if pa + pb <= 0: continue
            f = 0.5 * (pa + pb) * ln * (tb_ - ta_)
            tc = ta_ + (tb_ - ta_) * (pa + 2 * pb) / (3 * (pa + pb))
            out.append((x0 + tc * dx, z0 + tc * dz, f * nx, f * nz))
    return out


def resultant(L):
    fx = sum(f[2] for f in L); fz = sum(f[3] for f in L)
    return fx, fz


# ---------------------------------------------------------------- planar
def planar_block(p, ze, f):
    """polygon of the block daylighting at height ze, crack at fraction f of the way from the
    crest to where the plane meets the bench (f = 1: no crack). None if no block."""
    ta = math.tan(p["alpha"] * DEG); tb = math.tan(p["beta"] * DEG)
    Hw = p["Hw"]; xcr = crest_x(p)
    if tb >= ta or ze >= Hw: return None
    xe = ze / ta
    xp = xe + (Hw - ze) / tb
    xt = xcr + (xp - xcr) * f
    zt = ze + (xt - xe) * tb
    poly = [(xe, ze), (xt, zt)]
    if Hw - zt > 1e-9 * Hw: poly.append((xt, Hw))
    poly.append((xcr, Hw))
    return poly


def planar_fs(p, poly, zw, red=1.0):
    b = p["beta"] * DEG
    L = loads(p, poly, zw)
    fx, fz = resultant(L)
    T = -fx * math.cos(b) - fz * math.sin(b)
    N = fx * math.sin(b) - fz * math.cos(b)
    ln = math.hypot(poly[1][0] - poly[0][0], poly[1][1] - poly[0][1])
    res = (p["cj"] * ln + max(N, 0.0) * math.tan(p["phij"] * DEG)) / red
    if T <= 0: return FSMAX
    return min(FSMAX, res / T)


def planar_search(p, zw):
    best = (FSMAX + 1, None)
    nT, nC = p["nT"], p["nC"]
    for i in range(nT):
        ze = p["Hw"] * 0.95 * i / (nT - 1)
        fs_list = [1.0] if not p["crack"] else [(j + 1) / nC for j in range(nC)]
        for f in fs_list:
            poly = planar_block(p, ze, f)
            if poly is None: continue
            fs = planar_fs(p, poly, zw)
            if fs < best[0]: best = (fs, poly)
    return best


def planar_fixed(p, zw):
    """the presumed block: daylight at ze, crack dcrack behind the crest (no crack, or a crack
    beyond where the plane meets the bench: the plane runs to the bench)"""
    ta = math.tan(p["alpha"] * DEG); tb = math.tan(p["beta"] * DEG)
    ze = min(p["ze"], 0.95 * p["Hw"])
    poly = None
    if tb < ta:
        xp = ze / ta + (p["Hw"] - ze) / tb
        f = min(1.0, p["dcrack"] / (xp - crest_x(p))) if p["crack"] else 1.0
        poly = planar_block(p, ze, max(f, 1e-3))
    if poly is None: return (FSMAX + 1, None)
    return (planar_fs(p, poly, zw), poly)


# ---------------------------------------------------------------- rotational (Bishop)
def circle_from(E, B, r):
    """circle through E (exit) and B (entry), arc below the chord with sagitta r*chord"""
    dx = B[0] - E[0]; dz = B[1] - E[1]
    L = math.hypot(dx, dz); s = r * L
    R = (L * L / 4 + s * s) / (2 * s)
    ux, uz = dx / L, dz / L
    nx, nz = -uz, ux
    mx, mz = (E[0] + B[0]) / 2, (E[1] + B[1]) / 2
    return mx + (R - s) * nx, mz + (R - s) * nz, R


def bishop_slices(p, xc, zc, R, E, B, zw):
    """slices: list of (b, sin th, cos th, Wv, Md) — loads fixed, independent of FS"""
    xcr = crest_x(p)
    nS = p["nS"]
    xs = []
    if E[0] < xcr < B[0]:
        n1 = max(2, int(round(nS * (xcr - E[0]) / (B[0] - E[0]))))
        n2 = max(2, nS - n1)
        xs = [E[0] + (xcr - E[0]) * k / n1 for k in range(n1)] + [xcr + (B[0] - xcr) * k / n2 for k in range(n2 + 1)]
    else:
        xs = [E[0] + (B[0] - E[0]) * k / nS for k in range(nS + 1)]
    out = []
    for k in range(len(xs) - 1):
        x0, x1 = xs[k], xs[k + 1]
        q0 = R * R - (x0 - xc) ** 2; q1 = R * R - (x1 - xc) ** 2
        if q0 < 0 or q1 < 0: return None
        zb0 = zc - math.sqrt(q0); zb1 = zc - math.sqrt(q1)
        if k == 0: zb0 = E[1]
        if k == len(xs) - 2: zb1 = B[1]
        poly = [(x0, zb0), (x1, zb1), (x1, ground(p, x1)), (x0, ground(p, x0))]
        L = loads(p, poly, zw)
        Wv = -sum(f[3] for f in L)
        Md = sum(f[2] * (f[1] - zc) - f[3] * (f[0] - xc) for f in L)
        ln = math.hypot(x1 - x0, zb1 - zb0)
        # base angle th: sin th = -(dz/ds) along x (positive where the base dips toward the valley)
        st = (zb1 - zb0) / ln; ct = (x1 - x0) / ln
        out.append((x1 - x0, st, ct, Wv, Md))
    return out


def rot_search(p, zw):
    best = (FSMAX + 1, None)
    Hw = p["Hw"]; ta = math.tan(p["alpha"] * DEG); xcr = crest_x(p)
    for i in range(p["nE"]):
        ze = Hw * 0.85 * i / (p["nE"] - 1)
        E = (ze / ta, ze)
        for j in range(p["nB"]):
            B = (xcr + Hw * (0.05 + 1.45 * j / (p["nB"] - 1)), Hw)
            for k in range(p["nR"]):
                r = 0.05 + 0.40 * k / (p["nR"] - 1)
                xc, zc, R = circle_from(E, B, r)
                if zc < E[1] or zc < B[1]: continue
                sl = bishop_slices(p, xc, zc, R, E, B, zw)
                if sl is None: continue
                fs = bishop_fs(p, sl, R)
                if fs is not None and fs < best[0]: best = (fs, (xc, zc, R, E, B))
    return best


def rot_fixed(p, zw):
    """the presumed circle: exit at zE on the face, entry dB behind the crest, sagitta rS
    times the chord. FS None if the circle is inadmissible (Bishop's m_alpha < 0.2)"""
    ta = math.tan(p["alpha"] * DEG)
    zE = min(p["zE"], 0.95 * p["Hw"])
    E = (zE / ta, zE); B = (crest_x(p) + p["dB"], p["Hw"])
    xc, zc, R = circle_from(E, B, p["rS"])
    circ = (xc, zc, R, E, B)
    if zc < E[1] or zc < B[1]: return (None, circ)
    return (bishop_fs(p, bishop_slices(p, xc, zc, R, E, B, zw), R), circ)


def bishop_fs(p, sl, R, red=1.0):
    """F = R * sum[(c b + W' tan phi)/m] / Md   (Md: moment of all loads about the centre)"""
    if sl is None: return None
    Md = sum(s[4] for s in sl)
    if Md <= 0: return FSMAX
    c = p["cm"] / red; tp = math.tan(p["phim"] * DEG) / red
    F = 1.0
    for _ in range(60):
        num = 0.0
        for (b, st, ct, Wv, _) in sl:
            m = ct + st * tp / F
            if m < 0.2: return None
            num += (c * b + max(Wv, 0.0) * tp) / m
        Fn = R * num / Md
        if abs(Fn - F) < 1e-7 * F: F = Fn; break
        F = Fn
        if F > 50: return FSMAX
    return min(FSMAX, F)


# ---------------------------------------------------------------- toppling
def topple_frame(p):
    d = p["delta"] * DEG
    e1 = (math.sin(d), math.cos(d))      # along the base, into the slope and up
    e2 = (-math.cos(d), math.sin(d))     # column axis, up and out of the slope
    return e1, e2


def side_height(p, x0, z0, e2):
    """length along e2 from (x0, z0) to the ground surface"""
    ta = math.tan(p["alpha"] * DEG)
    h1 = (p["Hw"] - z0) / e2[1]
    h2 = (x0 * ta - z0) / (e2[1] - e2[0] * ta)
    return max(0.0, min(h1, h2))


def topple_columns(p, zw, zt=None):
    """columns from the toe up: dicts with pivot, side heights, loads (independent of FS)"""
    e1, e2 = topple_frame(p)
    t = p["tcol"]
    ta = math.tan(p["alpha"] * DEG)
    zt = min(p["zt"] if zt is None else zt, 0.95 * p["Hw"]); x0t = zt / ta
    gam = p["psib"] * DEG - (math.pi / 2 - p["delta"] * DEG)
    step = t * math.tan(gam)
    cols = []
    big = 4 * p["Hw"] / e2[1]
    for n in range(2000):
        s0 = n * t; hb = n * step
        px = x0t + s0 * e1[0] + hb * e2[0]; pz = zt + s0 * e1[1] + hb * e2[1]
        qx = px + t * e1[0]; qz = pz + t * e1[1]
        if pz >= p["Hw"] or (px * ta - pz) < 0: break
        rect = [(px, pz), (qx, qz), (qx + big * e2[0], qz + big * e2[1]), (px + big * e2[0], pz + big * e2[1])]
        poly = clip_rock(p, rect)
        a, _, _ = area_centroid(poly) if len(poly) >= 3 else (0, 0, 0)
        if a < 1e-6 * t * t: break
        hd = side_height(p, px, pz, e2); hu = side_height(p, qx, qz, e2)
        L = loads(p, poly, zw)
        F1 = sum(f[2] * e1[0] + f[3] * e1[1] for f in L)
        F2 = sum(f[2] * e2[0] + f[3] * e2[1] for f in L)
        tau = sum((f[0] - px) * f[3] - (f[1] - pz) * f[2] for f in L)   # +k = toppling
        cols.append(dict(px=px, pz=pz, hd=hd, hu=hu, F1=F1, F2=F2, tau=tau, poly=poly))
    # contact heights: Mn on the upslope side, Ln on the downslope side (from each pivot)
    for n, c in enumerate(cols):
        if n + 1 < len(cols):
            c["M"] = min(c["hu"], step + cols[n + 1]["hd"])
        else:
            c["M"] = c["hu"]
        c["L"] = (min(c["hd"], cols[n - 1]["M"] - step) if n > 0 else c["hd"])
        c["L"] = max(c["L"], 1e-3 * t)
    return cols, step


def topple_sweep(p, cols, red=1.0):
    """P_0 and the mode of each column ('s' stable, 't' toppling, 'l' sliding)"""
    t = p["tcol"]
    td = math.tan(p["phid"] * DEG) / red; tpp = math.tan(p["phip"] * DEG) / red
    st = p["sigt"] / red
    flex = p["topMode"] == "flexural"
    P = 0.0
    modes = [""] * len(cols)
    for n in range(len(cols) - 1, -1, -1):
        c = cols[n]
        M, L = c["M"], c["L"]
        if not flex:
            Pt = (P * (M - t * td) + c["tau"]) / L
            Ps = P - (c["F1"] - tpp * c["F2"]) / (1 - tpp * td) if tpp * td < 1 else -1e30
            Pn = max(Pt, Ps)
            modes[n] = "s" if Pn <= 0 else ("t" if Pt >= Ps else "l")
        else:
            tauO = c["tau"] - 0.5 * t * c["F2"]
            Pn = (tauO + t / 6 * c["F2"] - st * t * t / 6 + P * (M - 2 * t / 3 * td)) / (L + t / 3 * td)
            modes[n] = "s" if Pn <= 0 else "t"
        P = max(Pn, 0.0)
    return P, modes


def topple_search(p, zw):
    """toe heights 0 .. 0.85 Hw (nZt levels; nZt = 1: the toe at zt only)"""
    best = (FSMAX + 1, None, None)
    n = p["nZt"]
    for i in range(n):
        zt = p["zt"] if n == 1 else p["Hw"] * 0.85 * i / (n - 1)
        cols, _ = topple_columns(p, zw, zt)
        fs = topple_fs(p, cols)
        if fs < best[0]: best = (fs, cols, zt)
    return best


def topple_fs(p, cols):
    if not cols: return FSMAX
    def unstable(F): return topple_sweep(p, cols, F)[0] > 0
    lo, hi = 0.1, FSMAX
    if unstable(lo): return lo
    if not unstable(hi): return FSMAX
    for _ in range(50):
        mid = math.sqrt(lo * hi)
        if unstable(mid): hi = mid
        else: lo = mid
    return math.sqrt(lo * hi)


# ---------------------------------------------------------------- all modes
def evaluate(p):
    zw = water_level(p)
    if p["surf"] == "fixed":
        fsP, polyP = planar_fixed(p, zw)
        fsR, circ = rot_fixed(p, zw)
        cols, _ = topple_columns(p, zw, p["zt"])
        fsT, zt = topple_fs(p, cols), min(p["zt"], 0.95 * p["Hw"])
    else:
        fsP, polyP = planar_search(p, zw)
        fsR, circ = rot_search(p, zw)
        fsT, cols, zt = topple_search(p, zw)
    if fsR is not None: fsR = min(fsR, FSMAX)
    return dict(zw=zw, planar=(min(fsP, FSMAX), polyP), rot=(fsR, circ), topple=(min(fsT, FSMAX), cols, zt))


# ---------------------------------------------------------------- tuning the failure angles
def chord_angle(p):
    """angle of the fixed circle's chord, from the exit to the entry (deg)"""
    ta = math.tan(p["alpha"] * DEG)
    zE = min(p["zE"], 0.95 * p["Hw"])
    return math.atan2(p["Hw"] - zE, crest_x(p) + p["dB"] - zE / ta) / DEG


def set_angle(p, mode, a):
    """the fixed surface of one mode with its angle set to a (deg): planar beta, rotational
    chord angle (through the entry distance dB), toppling base angle psi_b"""
    q = dict(p)
    if mode == "planar": q["beta"] = a
    elif mode == "rot":
        ta = math.tan(p["alpha"] * DEG); zE = min(p["zE"], 0.95 * p["Hw"])
        q["dB"] = zE / ta + (p["Hw"] - zE) / math.tan(a * DEG) - crest_x(p)
    else: q["psib"] = a
    return q


def angle_of(p, mode):
    return p["beta"] if mode == "planar" else (chord_angle(p) if mode == "rot" else p["psib"])


def angle_range(p, mode):
    """admissible angles: the plane must daylight, the circle enter behind the crest, the
    toppling base step up from the cross-joints"""
    if mode == "planar": return (5.0, p["alpha"] - 0.5)
    if mode == "rot":
        zE = min(p["zE"], 0.95 * p["Hw"])
        top = math.atan2(p["Hw"] - zE, crest_x(p) + 1.0 - zE / math.tan(p["alpha"] * DEG)) / DEG
        return (5.0, top)
    return (90.0 - p["delta"] + 0.5, 80.0)


def fs_mode(p, mode):
    """FS of one mode's fixed surface (None: no admissible surface)"""
    zw = water_level(p)
    if mode == "planar":
        f = planar_fixed(p, zw)[0]
        return None if f > FSMAX else f
    if mode == "rot": return rot_fixed(p, zw)[0]
    return topple_fs(p, topple_columns(p, zw, p["zt"])[0])


def tune(p, target, n=60):
    """for each mode, the angle at which the fixed surface has FS = target with the ice up to
    the crest (z_i = H_w, at the current water fraction). FS is not monotonic in the angle
    (planar and rotational have a minimum), so scan for every crossing and take the one
    nearest the current angle, then bisect. Returns {mode: (angle or None, FS there)}."""
    out = {}
    pf = dict(p); pf["zi"] = p["Hw"]
    for mode in ["planar", "rot", "topple"]:
        lo, hi = angle_range(pf, mode)
        a0 = angle_of(pf, mode)
        grid = [lo + (hi - lo) * k / n for k in range(n + 1)]
        g = []
        for a in grid:
            f = fs_mode(set_angle(pf, mode, a), mode)
            g.append(None if f is None or f >= FSMAX else f - target)
        best = None
        for k in range(n):
            if g[k] is None or g[k + 1] is None or (g[k] > 0) == (g[k + 1] > 0): continue
            a, c = grid[k], grid[k + 1]; ga = g[k]
            for _ in range(50):
                m = 0.5 * (a + c)
                gm = fs_mode(set_angle(pf, mode, m), mode)
                gm = None if gm is None else gm - target
                if gm is None: break
                if (gm > 0) == (ga > 0): a, ga = m, gm
                else: c = m
            root = 0.5 * (a + c)
            if best is None or abs(root - a0) < abs(best - a0): best = root
        out[mode] = (best, None if best is None else fs_mode(set_angle(pf, mode, best), mode))
    return out


# ---------------------------------------------------------------- equalizing the three modes
MODES = ["planar", "rot", "topple"]


def apply_vars(p, keys, x, chord):
    """parameters with the unlocked variables set. The rotational surface is held by its
    chord angle (the key "chord"), so the entry distance dB follows from it after every other
    variable (wall height, face angle, exit height) is set."""
    q = dict(p)
    for k, v in zip(keys, x):
        if k == "chord": chord = v
        elif k == "phi":                     # the one friction angle of the rock
            q["phij"] = q["phim"] = q["phid"] = q["phip"] = v
        else: q[k] = v
    return set_angle(q, "rot", chord)


def match_fs(q, match):
    """FS of the three fixed surfaces at the matching ice level: the crest, or the current ice"""
    r = dict(q)
    if match == "crest": r["zi"] = r["Hw"]
    out = []
    for m in MODES:
        f = fs_mode(r, m)
        out.append(FSMAX if f is None else min(f, FSMAX))
    return out


def solve_lin(A, b):
    """Gaussian elimination with partial pivoting (small dense systems)"""
    n = len(b); M = [list(A[i]) + [b[i]] for i in range(n)]
    for c in range(n):
        piv = max(range(c, n), key=lambda i: abs(M[i][c]))
        M[c], M[piv] = M[piv], M[c]
        if abs(M[c][c]) < 1e-300: return [0.0] * n
        for i in range(c + 1, n):
            f = M[i][c] / M[c][c]
            for j in range(c, n + 1): M[i][j] -= f * M[c][j]
    x = [0.0] * n
    for i in range(n - 1, -1, -1):
        x[i] = (M[i][n] - sum(M[i][j] * x[j] for j in range(i + 1, n))) / M[i][i]
    return x


def equalize(p, vars, target=None, match="crest", tol=1e-4, itmax=80):
    """vary the unlocked variables vars = [(key, lo, hi)] so the three modes have equal FS at
    the matching ice level: FS = target if a target is given (locked), otherwise equal to
    each other. Levenberg-Marquardt on the variables scaled to [0, 1] by their bounds and
    clamped there, with a weak pull back to the starting values (weight decaying to zero) so
    that, when more variables are free than conditions, the smallest change is taken.
    Returns dict(params, x, fs, err, iters)."""
    keys = [v[0] for v in vars]; lo = [v[1] for v in vars]; hi = [v[2] for v in vars]
    n = len(keys)
    chord0 = chord_angle(p)
    x0 = [chord0 if k == "chord" else (p["phij"] if k == "phi" else p[k]) for k in keys]
    u0 = [min(1.0, max(0.0, (x0[i] - lo[i]) / (hi[i] - lo[i]))) for i in range(n)]

    def fsu(u):
        return match_fs(apply_vars(p, keys, [lo[i] + u[i] * (hi[i] - lo[i]) for i in range(n)], chord0), match)

    def err_of(f):
        if target is not None: return max(abs(x - target) for x in f)
        return max(f) - min(f)

    def resid(u, lam):
        f = fsu(u)
        if target is not None: r = [x - target for x in f]
        else:
            mu_ = sum(f) / 3.0; r = [x - mu_ for x in f]
        return r + [math.sqrt(lam) * (u[i] - u0[i]) for i in range(n)], f

    u = list(u0); mu = 1e-2; it = 0
    f = fsu(u)
    for it in range(itmax):
        if n == 0 or err_of(f) < tol: break
        lam = max(1e-12, 1e-3 * 0.5 ** it)
        r, f = resid(u, lam)
        cost = sum(x * x for x in r)
        J = []
        for j in range(n):
            h = 1e-5 if u[j] + 1e-5 <= 1 else -1e-5
            v = list(u); v[j] += h
            rj, _ = resid(v, lam)
            J.append([(rj[i] - r[i]) / h for i in range(len(r))])
        A = [[sum(J[a][i] * J[c][i] for i in range(len(r))) + (mu if a == c else 0.0) for c in range(n)] for a in range(n)]
        g = [-sum(J[a][i] * r[i] for i in range(len(r))) for a in range(n)]
        du = solve_lin(A, g)
        un = [min(1.0, max(0.0, u[i] + du[i])) for i in range(n)]
        rn, fn = resid(un, lam)
        if sum(x * x for x in rn) < cost:
            u, f = un, fn; mu = max(mu / 3.0, 1e-12)
        else:
            mu *= 4.0
            if mu > 1e10: break
    x = [lo[i] + u[i] * (hi[i] - lo[i]) for i in range(n)]
    q = apply_vars(p, keys, x, chord0)
    f = match_fs(q, match)
    return dict(params=q, x=x, fs=f, err=err_of(f), iters=it)


def fingerprint(p=None):
    """one line, printed identically by GS.buttress.fingerprint() in the browser: the
    critical (searched) surfaces, then the fixed default landslide"""
    out = []
    for surf in ["critical", "fixed"]:
        for zi, fw in [(0.0, 0.0), (300.0, 0.0), (300.0, 0.8), (650.0, 0.5)]:
            q = params(**(p or {})); q["zi"] = zi; q["fw"] = fw; q["surf"] = surf
            r = evaluate(q)
            fr = r["rot"][0]
            out.append("%.6f %s %.6f" % (r["planar"][0], "none" if fr is None else "%.6f" % fr, r["topple"][0]))
    t = tune(params(**(p or {})), 2.5)
    out.append(" ".join("%.6f" % t[k][0] for k in ["planar", "rot", "topple"]))
    q = params(**(p or {}))
    e = equalize(q, [("cj", 0.0, 2e6), ("cm", 0.0, 3e6), ("sigt", 0.0, 2e7)], target=3.0)
    out.append(" ".join("%.4f" % x for x in e["x"]) + " %.6f" % e["err"])
    return " | ".join(out)


if __name__ == "__main__":
    import time
    t0 = time.time()
    print(fingerprint())
    print("%.1f s" % (time.time() - t0))
