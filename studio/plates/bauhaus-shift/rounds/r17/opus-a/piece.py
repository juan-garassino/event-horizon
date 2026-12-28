"""BAUHAUS SHIFT, r17, five options for the red petal on the sheet of r16 (see OPTION). The body is seen from 80 degrees, as in the original Event Horizon plots: the disk's edge arches over the hole, the ghost hangs under it as a round bulb with a narrow neck. Under the disk hangs its whole second image, the ghost: the same disk seen by light that went round the hole. World units are millimetres on the 267 x 180 drawing area, origin bottom-left.
Every coloured line is a true shift contour that closes on the disk's inner edge; the two black blades stand on
that edge and on the great circle, so no form ends at a cut."""
import sys
from pathlib import Path
import numpy as np
from matplotlib.path import Path as MPath
from scipy.optimize import brentq
from scipy.spatial import cKDTree
from lens import *
from forms import *
sys.path.insert(0, str(Path(__file__).resolve().parents[4] / "isoredshift" / "data"))
from physics import ExactLens, iso_lines, shift_field, edge_range, one_plus_z

SHEET = (0.0, 0.0, 267.0, 180.0)
INCL = 80                        # degrees from the disk axis
S = 4.6                          # mm per M
C = np.array([115.0, 90.0])      # the hole
STEP_R, STEP_B = 0.0075, 0.005   # equal steps of ln(1+z) in each pen, widened only where lines would come closer than TIGHT
TIGHT_R, TIGHT_B = 0.81, 0.67     # mm; chosen so that the great circle passes between two loops and grazes none
PETAL, BLUE0, RED0 = 60, -0.139, 0.2125   # the petals keep the rounder view of r09, 60 degrees; first contour on each side
OPTION = "a"
SETTLE = 14.0                    # mm; over this distance the feet of the petals move from the 60 degree rim to the body
EPS, FAN0 = 0.013, 2              # the blades are |ln(1+z)| < EPS, with this many intervals at the inner edge
GHOST, LAY, NEAR, BLEND = 8, 3.3, 1.0, 5.0   # orbits in the ghost; mm between them at the foot; gap at which one flows into its neighbour, mm; length of that join, mm
UNDER = 2                        # of the rings, one in UNDER goes on beneath the disk
CORE = 0.56                      # mm, pitch of the rings in hole and body
ORBIT = 90.0                     # mm, orbit of the body: touches the top and the foot of the sheet
HUB = ORBIT - 0.55               # inner line of the circle's double stroke: the blades stand on it
DOT_R, DOT_A = 7.0, np.radians(42)
WAVES = 26                       # wave fan: wavefronts in each quarter


def circle(c, r, a0=0.0, a1=2 * np.pi):
    t = np.linspace(a0, a1, max(int(abs(a1 - a0) * r / 0.3), 24))
    return np.column_stack([c[0] + r * np.cos(t), c[1] + r * np.sin(t)])


def runs(k):
    d = np.flatnonzero(np.diff(np.r_[0, k.astype(int), 0])); return list(zip(d[::2], d[1::2]))


def piece():
    L = ExactLens(INCL, wide=True); mm = lambda p: C + S * p
    ang = np.linspace(0, 2 * np.pi, 2881)
    orbit = lambda r, n=0: mm(L.image(n, ang, np.full_like(ang, r)))
    rim = orbit(6.0); inrim = MPath(rim).contains_points; edge = cKDTree(densify(rim, 0.03))
    P = ExactLens(PETAL, wide=True); zmin, zmax = edge_range(P); field = shift_field(P)
    def polar(p):                                                 # outline as distance from the centre of the hole, by angle
        d = p - C; a = np.arctan2(d[:, 1], d[:, 0]); o = np.argsort(a); return lambda x: np.interp(x, a[o], np.hypot(*d[o].T), period=2 * np.pi)
    foot1 = lambda r: -L.image(1, ang, np.full_like(ang, r))[:, 1].min() * S
    outer = orbit(brentq(lambda r: foot1(r) - foot1(6.0) - (GHOST - 1) * LAY, 6.0, 159), 1)      # outermost ghost orbit
    old, hat, bulb = polar(mm(P.image(0, ang, np.full_like(ang, 6.0)))), polar(rim), polar(outer); x = np.linspace(-np.pi, np.pi, 1441)[:-1]
    body = lambda x: np.maximum(hat(x), bulb(x))
    move = np.minimum(body(x), old(x) + 4) - old(x); k = np.exp(-0.5 * (np.arange(-120, 121) / 40) ** 2); k /= k.sum()
    move = np.convolve(np.r_[move[-120:], move, move[:120]], k, "valid") - 2.5      # smooth, and a little inside the body
    def settle(q):
        d = q - C; h = np.hypot(*d.T); a = np.arctan2(d[:, 1], d[:, 0]); u = np.clip((h - old(a)) / SETTLE, 0, 1)
        return C + d * ((h + np.interp(a, x, move, period=2 * np.pi) * (1 - u) ** 3 * (1 + 3 * u)) / h)[:, None]
    blue, red, black = [], [], []

    # 1. the shift field: contours at one constant step, each a closed petal standing on the inner edge
    def petal(s):
        return mm(max(iso_lines(P, [float(np.exp(s))], field=field)[float(np.exp(s))], key=len))
    petals, blues = [], []
    for pen, s, top, ds, tight in ((blue, BLUE0, np.log(zmin), -STEP_B, TIGHT_B), (red, RED0, np.log(zmax), STEP_R, TIGHT_R)):
        used = []; q = petal(s)
        while True:
            f = densify(settle(densify(q, 0.3)), 0.05)
            (petals if pen is red else blues).append(f)
            d = f - C; out = np.hypot(*d.T) >= body(np.arctan2(d[:, 1], d[:, 0]))
            pen += [g if len(used) % 2 else g[::-1] for g in split(f, out) if length([g]) > 14.0]; used.append(round(float(s), 4))
            tree = cKDTree(densify(q, 0.05)); room = lambda s: np.percentile(tree.query(densify(petal(s), 0.3))[0], 15) - tight
            end = top - np.sign(ds) * 0.004
            if (end - s) / ds < 1: break
            n = s + ds
            if room(n) < 0:
                if room(end) < 0: break
                n = brentq(room, n, end, xtol=1e-5)
            s, q = n, petal(n)
        print("levels", used, "box", pen[0].min(0), pen[0].max(0))

    # the red petal, five ways to meet the body; F(u) is the line at u in the family of contours, 0 the innermost and 1 the outermost
    red.clear(); a = np.radians(np.linspace(0, -89, 4401)); o = C + bulb(a)[:, None] * np.column_stack([np.cos(a), np.sin(a)])
    o = o[np.argmax(bulb(a) > hat(a)):]; along = np.r_[0, np.cumsum(np.hypot(*np.diff(o, axis=0).T))]     # from the neck down
    def even(f, n=900):
        s = np.r_[0, np.cumsum(np.hypot(*np.diff(f, axis=0).T))]; v = np.linspace(0, s[-1], n); return np.column_stack([np.interp(v, s, f[:, 0]), np.interp(v, s, f[:, 1])])
    def family(lines):
        G = np.array([even(f if f[0, 1] > f[-1, 1] else f[::-1]) for f in lines[::-1]])
        return lambda u: (lambda x, i: G[i] + (x - i) * (G[i + 1] - G[i]))(u * (len(G) - 1), min(int(u * (len(G) - 1)), len(G) - 2))
    def outside(q): d = q - C; return np.hypot(*d.T) >= body(np.arctan2(d[:, 1], d[:, 0])) - 0.02
    def land(f, s, back, meet, down=False, pull=0.95):             # leave f `back` mm before the point s of the bulb and join it there
        p1 = o[np.searchsorted(along, s)]; i = max(np.searchsorted(along, s), 20); g = (o[i + 20] - o[i - 20]) * (1 if down else -1); m = np.radians(-meet if down else meet)
        g = np.array([np.cos(m) * g[0] - np.sin(m) * g[1], np.sin(m) * g[0] + np.cos(m) * g[1]]) / np.hypot(*g)
        f = densify(f, 0.05); tip = int(np.argmax(f[:, 0])); far = np.hypot(*(f[tip:] - p1).T); n = int(np.argmin(far)) + 1
        k = tip + int(np.argmin(np.where(far >= max(back, far.min() + 0.01), far, 1e9)[:n]))
        p0 = f[k]; h = f[k] - f[k - 10]; h = h / np.hypot(*h); L0 = pull * np.hypot(*(p1 - p0)); v = np.linspace(0, 1, 400)[:, None]
        return np.vstack([f[:k], (2 * v**3 - 3 * v**2 + 1) * p0 + (v**3 - 2 * v**2 + v) * L0 * h + (3 * v**2 - 2 * v**3) * p1 + (v**3 - v**2) * L0 * g])
    F = family(petals); lines = []
    if OPTION == "a":                                              # cradle: as r16, fewer lines, the space between them growing outwards
        for u in np.linspace(0, 1, 17) ** 1.25: lines.append(land(F(u), 2 + 24 * u, 11 + 31 * u, 38))
    if OPTION == "b":                                              # stream: the lines run down along the bulb and become part of it
        for u in np.linspace(0, 1, 22): lines.append(land(F(u), 5 + 47 * u, 9 + 30 * u, 16, down=True, pull=1.0))
    if OPTION == "c":                                              # twin: the blue petal mirrored and enlarged, standing on the hat alone
        B = family([np.column_stack([2 * C[0] - f[:, 0], f[:, 1]]) for f in blues]); mid = B(1.0)[np.argmax(B(1.0)[:, 0]), 1]; x0 = C[0] + 24
        for u in np.linspace(0, 1, 18): lines.append(np.array([x0, mid + 4]) + (B(u) - [x0, mid]) * [1.62, 1.75])
    if OPTION == "d":                                              # knot: everything gathers in the neck
        for u in np.linspace(0, 1, 15): lines.append(land(F(u), 1.5 + 11.5 * u, 14 + 46 * u, 42, pull=0.9))
    if OPTION == "e":                                              # free: closed loops scaled from one focus, touching nothing
        f = land(F(1.0), 24, 42, 38); f = f[outside(f)]; e = np.linspace(np.arctan2(*(f[-1] - C)[::-1]), np.arctan2(*(f[0] - C)[::-1]), 600)
        edge_ = C + (body(e))[:, None] * np.column_stack([np.cos(e), np.sin(e)]); ring = even(np.vstack([f, edge_, f[:1]]), 1801)[:-1]
        d = ring - C; h = np.hypot(*d.T); keep = body(np.arctan2(d[:, 1], d[:, 0])) + 4.0; ring = C + d * (np.maximum(h, keep) / h)[:, None]
        w = np.exp(-0.5 * (np.arange(-90, 91) / 28) ** 2); w /= w.sum(); ring = np.column_stack([np.convolve(np.r_[c[-90:], c, c[:90]], w, "valid") for c in ring.T])
        focus = C + np.array([43.0, 1.0])
        for u in np.linspace(0.05, 1, 19) ** 1.15: lines.append(np.vstack([q := focus + u * (ring - focus), q[:1]]))
    for j, q in enumerate(lines):
        q = densify(q, 0.05); red += [z if j % 2 else z[::-1] for z in split(q, outside(q)) if length([z]) > 5.0]

    # 2. the blades: unshifted light, a fan of constant-shift lines from the inner edge out to the great circle.
    #    On every orbit where the orbital period has doubled (r x 2^(2/3)) the number of lines doubles too.
    absc = lambda s, r: (np.exp(s) * np.sqrt(1 - 3 / r) - 1) * r ** 1.5 / np.sin(L.incl)
    def alpha(s, r, up):                                          # image angle of shift s on orbit r, far (up) or near half
        a0, a1 = (np.pi / 2, 3 * np.pi / 2) if up else (-np.pi / 2, np.pi / 2)
        return brentq(lambda a: L.image(0, np.array([a]), np.array([r]))[0, 0] - absc(s, r), a0, a1)
    at = lambda s, r, up: mm(L.image(0, np.array([alpha(s, r, up)]), np.array([r])))[0]
    reach = lambda s, up: brentq(lambda r: np.hypot(*(at(s, r, up) - C)) - HUB, 15, 155)     # orbit on which shift s meets the circle
    for up in (True, False):
        n = 0
        for gen in range(6):
            r0 = 6.0 * 2 ** (2 * gen / 3); m = FAN0 * 2 ** gen; drawn = 0
            for k in range(m + 1):
                if gen and k % 2 == 0: continue                   # this line already runs from an inner orbit
                e = EPS * (2 * k / m - 1); r1 = reach(e, up)
                if r1 - r0 < 0.5: continue
                q = np.array([at(e, r, up) for r in np.linspace(r0, r1, 160)]); black.append(q[::-1] if n % 2 else q); n += 1; drawn += 1
            if gen and drawn:                                     # the orbit itself, from side to side of the blade
                q = mm(L.image(0, np.linspace(alpha(-EPS, r0, up), alpha(EPS, r0, up), 200), np.full(200, r0)))
                black += split(densify(q, 0.05), np.hypot(*(densify(q, 0.05) - C).T) <= HUB)
            print("blade", up, "orbit", round(r0, 2), "new lines", drawn)
        print("  reaches r =", reach(-EPS, up), reach(EPS, up), at(-EPS, reach(-EPS, up), up), at(EPS, reach(EPS, up), up))

    # 3. the hole: the shadow 3 sqrt 3 M, its foot behind the near side of the disk; closed rings
    black.append(rim); R = BC * S
    b = lambda g: edge.query(g)[0] * np.where(inrim(g), 1, -1)
    hole = []
    for i, r in enumerate(np.arange(R - 0.15, 0.45, -CORE)):       # even rings; under the disk every second one
        q = densify(circle(C, r, *(np.radians(25 + 130 * (i * 0.618 % 1)) + np.array([0, 2 * np.pi]))), 0.05); e = b(q)
        hole += [s for s in split(q, e > 0.6) if length([s]) > 1]
        if i % UNDER == 0: hole += [s for s in split(q, e < -0.7) if length([s]) > 1]
    # the ghost: orbits of the disk in the second image, evenly spaced at the foot, each one a closed loop round the hole.
    # Every line is the exact lens function. Over the top all of them lie within half a millimetre: the innermost and the outermost run the
    # whole way round, and each of the others flows tangentially into its neighbour where the gap has closed to NEAR.
    foot = lambda r: -L.image(1, ang, np.full_like(ang, r))[:, 1].min() * S
    radii = [6.0]
    while len(radii) < GHOST: radii.append(brentq(lambda r: foot(r) - foot(radii[-1]) - LAY, radii[-1], 159))
    th = np.linspace(0, 2 * np.pi, 3601) + np.pi / 2               # seams at the top
    def rho(r):                                                   # distance of the true ghost orbit from the centre of the hole
        p = L.image(1, ang, np.full_like(ang, r)) * S; t = np.arctan2(p[:, 1], p[:, 0]); o = np.argsort(t)
        return np.interp(th, t[o], np.hypot(*p[o].T), period=2 * np.pi)
    true = [rho(r) for r in radii]; kept = {0: true[0], GHOST - 1: true[-1]}; ends = {}
    up = np.abs((th - 1.5 * np.pi + np.pi) % (2 * np.pi) - np.pi)     # angle from the foot, either way
    for i in (4, 2, 6, 1, 3, 5):
        lo, hi = max(k for k in kept if k < i), min(k for k in kept if k > i); l = true[i].copy()
        gap = np.minimum(l - kept[lo], kept[hi] - l); u0 = up[gap < NEAR].min(); on = lo if np.interp(u0, up[1800:], (l - kept[lo])[1800:]) < np.interp(u0, up[1800:], (kept[hi] - l)[1800:]) else hi
        x = np.clip((up - u0) * R / BLEND, 0, 1); w = x ** 3 * (10 - 15 * x + 6 * x * x)
        kept[i] = l + w * (kept[on] - l); ends[i] = u0 + BLEND / R
    ghost = []; loops = {i: C + l[:, None] * np.column_stack([np.cos(th), np.sin(th)]) for i, l in kept.items()}
    print("joins, degrees from the foot", {i: round(float(np.degrees(e))) for i, e in sorted(ends.items())})
    for i, g in loops.items():
        s = np.log(one_plus_z(radii[i], (g[:, 0] - C[0]) / S, L.incl)); ok = up <= ends.get(i, 9)
        for pen, side in ((red, s > 0), (blue, s <= 0)): ghost += [(pen, q) for q in split(g, ok & side) if length([q]) > 1.5]
    print("ghost radii", np.round(radii, 1))
    bowl = MPath(loops[GHOST - 1]).contains_points              # inside the outermost orbit: loops and blade stand on it as on the rim
    for pen in (red, blue, black):
        old = pen[:]; pen.clear()
        for i, q in enumerate(old):
            p = densify(q, 0.05); hide = bowl(p) & ~inrim(p) & (edge.query(p)[0] > 0.05)
            if not hide.any(): pen.append(q)
            else: pen += [s for s in split(p, ~hide) if length([s]) > 1.0]
    for pen, q in ghost: pen.append(q)
    black += hole

    # 4. the body and its orbit, a circle round the hole in the plane facing us
    dot = C + ORBIT * np.array([np.cos(DOT_A), np.sin(DOT_A)]); w = 2 * np.arcsin(DOT_R / 2 / ORBIT)
    black += [circle(C, ORBIT, DOT_A + w, DOT_A + 2 * np.pi - w), circle(C, HUB, DOT_A + 2 * np.pi - w, DOT_A + w)]
    black += [circle(dot, q) for q in np.arange(DOT_R, 0.2, -CORE)]
    r = brentq(lambda r: float(L.b(0, np.array([np.pi / 2]), np.array([r]))[0]) * S - ORBIT, 7, 60); print("orbit r =", r, dot)

    # 5. ground line and wave fan: the same wavefronts at the shortest and the longest received wavelength
    FAN = (267.0 - C[0] - ORBIT) / (1 + zmin / zmax)               # its left end stands under the right end of the orbit
    lam = FAN / WAVES / zmax; Q = np.array([267.0 - FAN, 0.0])
    black.append(np.array([[C[0] + 5.0, 0.0], [267.0, 0.0]])); black.append(np.array([Q, Q + [0, FAN]]))
    for k in range(1, WAVES + 1):
        for pen, z, a0 in ((red, zmax, 0.0), (blue, zmin, np.pi / 2)):
            q = circle(Q, k * lam * z, a0, a0 + np.pi / 2); pen.append(q[::-1] if k % 2 else q)
    print("fan", Q, FAN * zmin / zmax, lam, zmin, zmax)
    return {"layers": [("receding", RED, red), ("approaching", BLUE, blue), ("unshifted", BLACK, black)], "bounds": SHEET}
