"""BAUHAUS SHIFT, r03 opus. World units are millimetres on the 267 x 180 drawing area, origin bottom-left.
Every tone is made of true curves: solids are filled with images of circular orbits, open areas with shift contours."""
import sys
from pathlib import Path
import numpy as np
from matplotlib.path import Path as MPath
from scipy.spatial import cKDTree
from lens import *
from forms import *
sys.path.insert(0, str(Path(__file__).resolve().parents[4] / "isoredshift" / "data"))
from physics import ExactLens, iso_lines, shift_field, edge_range, one_plus_z

SHEET = (0.0, 0.0, 267.0, 180.0)
INCL = 60                        # degrees from the disk axis
S = 4.6                          # mm per M
C = np.array([115.0, 88.85])     # the hole
O = C + [2 * S, -6.05]           # centre of the big circle; it touches the base rule at hole + 2M
STEP = 0.015                    # the one level law: equal steps of ln(1+z), both pens
BLUES = -np.arange(0.05, 0.1551, STEP)
REDS = np.arange(0.20, 0.4251, STEP)
EPS = 0.02                       # the black blade is |ln(1+z)| < EPS
# solids are filled with orbits; their pitch in mm runs from the first number at the rim to the second 100 mm out
TONE_RED, TONE_BLUE, TONE_BLADE = 0.50, (0.56, 1.25), (0.54, 0.86)
R_TOP = 29.6                     # M, the orbit that ends the upper blade
GHOSTS = (6.0,)                  # M, orbits drawn in the second (ghost) image
ORBIT = 18.0                     # M, radius of the big circle
DOT_ANG, DOT_R = np.radians(46), 6.4
Q, WAVES, LAM = np.array([251.0, 0.0]), 24, 0.68   # wave fan: corner, number of wavefronts, emitted pitch
TOUCH = 0.34                     # a fill line stops here: its round pen tip meets the edge of the outline's ink
BAR = 2 * S                      # width of the left bar: the horizon radius
PITCH = 0.55
CORE = 0.51                      # pitch inside the hole: the darkest form


def clip(p, inside, n=40, least=0.8):
    """Runs of polyline p where inside(points) holds; every cut is bisected onto the edge itself."""
    p = densify(np.asarray(p, float), 0.15); ok = inside(p); out = []
    def edge(a, b):              # a inside, b outside
        for _ in range(n):
            m = (a + b) / 2
            if inside(m[None])[0]: a = m
            else: b = m
        return a
    for a, b in runs(ok):
        seg = [p[a:b]]
        if a > 0: seg.insert(0, edge(p[a], p[a - 1])[None])
        if b < len(p): seg.append(edge(p[b - 1], p[b])[None])
        q = np.vstack(seg)
        if length([q]) > least: out.append(q)
    return out


def away(curve, d):
    t = cKDTree(densify(curve, 0.05)); return lambda p: t.query(p)[0] > d


def circle(c, r, a0=0.0, a1=2 * np.pi):
    t = np.linspace(a0, a1, max(int(abs(a1 - a0) * r / 0.3), 24)); return np.column_stack([c[0] + r * np.cos(t), c[1] + r * np.sin(t)])


def piece():
    L = ExactLens(INCL, wide=True); mm = lambda p: C + S * p
    ang = np.linspace(0, 2 * np.pi, 2881)
    orbit = lambda r, n=0: mm(L.image(n, ang, np.full_like(ang, r)))
    rim = orbit(6.0); inrim = MPath(rim).contains_points          # image of the inner edge r = 6M
    dot = O + ORBIT * S * np.array([np.cos(DOT_ANG), np.sin(DOT_ANG)])
    offdot = lambda p: np.hypot(*(p - dot).T) > DOT_R             # lines run right up to the body
    field = shift_field(L)
    get = lambda s: [mm(q) for q in iso_lines(L, [float(np.exp(s))], field=field)[float(np.exp(s))]]
    blue, red, black = [], [], []

    def cap(s):                                                   # contour closed along the rim
        q = max(get(s), key=len); i, j = [int(np.hypot(*(rim - e).T).argmin()) for e in (q[-1], q[0])]
        n = len(rim) - 1; fwd = (j - i) % n; far = rim[:-1, 0].argmax() if s > 0 else rim[:-1, 0].argmin()
        k = np.arange(fwd + 1) if (far - i) % n < fwd else -np.arange(n - fwd + 1)
        return np.vstack([q, rim[(i + k) % n]])

    def orbits(toward, tone):
        """Images of circular orbits whose spacing along the ray from the hole to `toward` follows tone."""
        v = np.asarray(toward, float) - C; a = np.arctan2(v[1], v[0]) + np.pi / 2
        r = np.geomspace(6.0, 60.0, 4000); d = S * L.b(0, np.full_like(r, a), r); x = d[0]; out = []
        while True:
            x += tone[0] + (tone[1] - tone[0]) * (x - d[0]) / 100
            if x > d[-1] or x - d[0] > 110: return out
            out.append(orbit(np.interp(x, d, r)))

    def weave(poly, edge, toward, tone):
        """Fill a region of the disk with the orbits that cross it; they end on its own contours."""
        inside = MPath(np.vstack([poly, poly[:1]])).contains_points; far = away(edge, TOUCH); free = away(edge, 0.5); out = []
        u = (np.asarray(toward) - C) / np.hypot(*(np.asarray(toward) - C))
        for q in orbits(toward, tone):
            q = np.roll(q[:-1], -int(((q[:-1] - C) @ u).argmin()), 0)      # keep the seam out of the region
            for c in clip(q, lambda p: inside(p) & far(p), least=1.5):
                if free(c[len(c) // 2][None])[0]: out.append(c[::-1] if len(out) % 2 else c)   # no arc grazes the outline
        return out

    def fan(poly, pitch):
        """Fill the crescent with rays from the centre of the hole, an even pitch apart where they leave the rim."""
        inside = MPath(np.vstack([poly, poly[:1]])).contains_points; far = away(poly, TOUCH); out = []
        d = rim[:-1] - C; th = np.arctan2(d[:, 1], d[:, 0]); o = np.argsort(th); th, rho = th[o], np.hypot(*d[o].T); t = -np.pi / 2
        while t < 3 * np.pi / 4:
            u = np.array([np.cos(t), np.sin(t)])
            for c in clip([C, C + 90 * u], lambda p: inside(p) & far(p), least=1.5): out.append(c[::-1] if len(out) % 2 else c)
            t += pitch / np.interp(t, th, rho)
        return out

    # 1. two wing families of shift contours, and the most shifted gas as a solid woven from orbits
    panel = lambda p: (p[:, 0] >= BAR) & (p[:, 1] >= 0) & (p[:, 1] <= 180)
    for s in BLUES:
        for q in get(s): blue += clip(q, panel)
    for s in REDS:
        for q in get(s): red += clip(q, offdot)
    capb, capr = cap(BLUES[-1]), cap(REDS[-1])
    cb, cr = [max(get(f[-1]), key=len) for f in (BLUES, REDS)]
    blue += weave(capb, cb, C - [50, 0], TONE_BLUE); red += fan(capr, TONE_RED)

    # 2. the blade |ln(1+z)| < EPS: two exact contours, tone from orbits that open outwards
    lo, hi = get(-EPS), get(EPS); blades = []
    top = orbit(R_TOP); intop = MPath(top).contains_points
    for sgn in (1, -1):
        a, b = [max((q for q in fam if sgn * (q[:, 1].mean() - C[1]) > 0), key=len) for fam in (lo, hi)]
        a, b = [q if np.hypot(*(q[0] - C)) < np.hypot(*(q[-1] - C)) else q[::-1] for q in (a, b)]
        a, b = [clip(q, intop if sgn > 0 else (lambda p: p[:, 1] >= 0))[0] for q in (a, b)]
        if sgn > 0:                                               # the upper blade ends on the orbit R_TOP
            i, j = [int(np.hypot(*(top - e[-1]).T).argmin()) for e in (a, b)]
            arc = top[min(i, j):max(i, j) + 1]; arc = arc if i < j else arc[::-1]
            poly = np.vstack([a, arc, b[::-1]]); black.append(poly)
        else: poly = np.vstack([a, b[::-1]]); black += [a, b[::-1]]
        black += weave(poly, np.vstack([a, poly[len(a):]]), (a[-1] + b[-1]) / 2, TONE_BLADE)
        blades.append(MPath(np.vstack([poly, poly[:1]])).contains_points)

    # 3. the hole: shadow disc 3 sqrt 3 M behind the near side of the disk, and the ghost disk round it
    black.append(rim)
    shadow = circle(C, BC * S - 0.15);                          # half a pen in, so the ink ends on the true radius
    dome = np.vstack(clip(np.roll(shadow[:-1], len(shadow) // 4, 0), inrim))
    black.append(dome); offrim = away(rim, 0.47)
    for q in np.arange(BC * S - 0.15 - CORE, 0.2, -CORE):               # rings of equal impact parameter, hidden below by the rim
        ring = circle(C, q); ring = np.roll(ring[:-1], len(ring) // 4, 0); keep = lambda p: inrim(p) & offrim(p)
        black += [circle(C, q)] if keep(ring).all() else clip(ring, keep, least=1.5)
    for r in GHOSTS:
        g = orbit(r, 1); s = np.log(one_plus_z(r, (g[:, 0] - C[0]) / S, L.incl))
        for pen, keep in ((red, s > EPS), (blue, s < -EPS), (black, np.abs(s) <= EPS)):
            h = np.roll(np.arange(len(g) - 1), -int(np.argmin(g[:-1, 1])))
            for q in split(g[h], keep[h]): pen += clip(q, inrim, least=0.6)

    # 4. the big circle (radius 18M) and the body on it
    lens_b = MPath(np.vstack([capb, capb[:1]])).contains_points
    black += clip(circle(O, ORBIT * S), lambda p: offdot(p) & ~blades[0](p) & ~blades[1](p) & ~lens_b(p))
    black += [circle(dot, q) for q in np.arange(DOT_R, 0.2, -CORE)]

    # 5. the bar and the rule: the L that holds the sheet.
    for k, x in enumerate(np.linspace(0, BAR, 18)):
        black.append(np.array([[x, 0], [x, 180.0]])[::-1 if k % 2 else 1])
    black.append(np.array([[0, 0], [267.0, 0]]))

    # 6. the measure, hung from the top right corner: edges at 0, 2M, 3M, 3 sqrt 3 M, 6M; solid, open, solid, open
    e = 267.0 - 6 * S + S * np.array([0, 2, 3, BC, 6]); 
    for a, b in (([e[0], 180 - S], [e[4], 180 - S]), ([e[4], 180 - S], [e[4], 180]), ([e[4], 180], [e[0], 180]), ([e[0], 180], [e[0], 180 - S])): black.append(np.array([a, b]))
    for x0, x1 in ((e[0], e[1]), (e[2], e[3])):
        n = int(round((x1 - x0) / PITCH))
        for k, x in enumerate(np.linspace(x0, x1, n + 1)):
            if x > e[0]: black.append(np.array([[x, 180 - S], [x, 180.0]])[::-1 if k % 2 else 1])

    # 7. wave fan: the same WAVES wavefronts at the shortest and the longest received wavelength
    zmin, zmax = edge_range(L)
    for k in range(1, WAVES + 1):
        for lst, z, a0 in ((red, zmax, np.pi / 2), (blue, zmin, 0.0)):
            a = circle(Q, k * LAM * z, a0, a0 + np.pi / 2); lst.append(a[::-1] if k % 2 else a)
    return {"layers": [("receding", RED, red), ("approaching", BLUE, blue), ("unshifted", BLACK, black)], "bounds": SHEET}
