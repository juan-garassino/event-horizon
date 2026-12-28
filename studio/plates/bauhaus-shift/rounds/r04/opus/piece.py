"""BAUHAUS SHIFT, r04 opus. World units are millimetres on the 267 x 180 drawing area, origin bottom-left.
One rule for every solid: it is filled with closed echoes of its own outline. No hatch, no ray, no clipped fill."""
import sys
from pathlib import Path
import numpy as np
from matplotlib.path import Path as MPath
from scipy.optimize import brentq
from scipy.spatial import cKDTree
from contourpy import contour_generator
from lens import *
from forms import *
sys.path.insert(0, str(Path(__file__).resolve().parents[4] / "isoredshift" / "data"))
from physics import ExactLens, iso_lines, shift_field, edge_range, one_plus_z

SHEET = (0.0, 0.0, 267.0, 180.0)
INCL = 60                        # degrees from the disk axis
S = 4.6                          # mm per M
C = np.array([115.0, 88.85])     # the hole
STEP = 0.015                     # one level law: equal steps of ln(1+z), both pens
BLUES = -np.arange(0.05, 0.1551, STEP)
REDS = np.arange(0.20, 0.3351, STEP)
EPS = 0.02                       # the black blade is |ln(1+z)| < EPS
CORE, INK_BLADE, INK_RED, INK_BLUE = 0.52, 0.60, 0.66, 0.66   # echo pitch in mm: the hole is the darkest form
ECC, APO = 0.13, np.radians(222)  # the body's orbit: eccentricity and direction of its farthest point
DOT_R, GAP = 6.4, 1.1            # body radius; clear paper beside the orbit where it passes over the upper blade
TOUCH = 0.30                     # a hidden ring stops here: its round pen tip meets the ink of the rim
BAR = 2 * S                      # width of the left bar: the horizon radius
WAVES, LAM = 22, 0.72            # wave fan: number of wavefronts, emitted pitch in mm


def clip(p, inside, n=40, least=0.8):
    """Runs of polyline p where inside(points) holds; every cut is bisected onto the edge itself."""
    p = densify(np.asarray(p, float), 0.15); ok = inside(p); out = []
    def edge(a, b):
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


def circle(c, r, a0=0.0, a1=2 * np.pi):
    t = np.linspace(a0, a1, max(int(abs(a1 - a0) * r / 0.3), 24)); return np.column_stack([c[0] + r * np.cos(t), c[1] + r * np.sin(t)])


def echoes(poly, pitch, first=0, channel=None, gap=0.0, h=0.08):
    """Closed curves at exact distances first*pitch, (first+1)*pitch, ... inside the outline. `channel` is a curve
    that crosses the shape: the shape is then two shapes, each with its own edge `gap` away from that curve."""
    poly = np.vstack([poly, poly[:1]]); lo, hi = poly.min(0) - 0.4, poly.max(0) + 0.4
    xs, ys = np.arange(lo[0], hi[0], h), np.arange(lo[1], hi[1], h); X, Y = np.meshgrid(xs, ys)
    g = np.column_stack([X.ravel(), Y.ravel()])
    d = cKDTree(densify(poly, 0.03)).query(g)[0] * np.where(MPath(poly).contains_points(g), 1, -1)
    if channel is not None: d = np.minimum(d, cKDTree(densify(channel, 0.03)).query(g)[0] - gap)
    gen = contour_generator(xs, ys, d.reshape(X.shape)); out = []; k = first
    if channel is None: pitch = d.max() / (max(round(d.max() / pitch - 0.4), 1) + 0.4)      # the innermost echo closes the core
    while k * pitch < d.max():
        for c in gen.lines(max(k * pitch, 0.02)):
            x, y = c.T; area = abs(np.sum(x[:-1] * y[1:] - x[1:] * y[:-1])) / 2
            if length([c]) > 2 and 2 * area / length([c]) > 0.2: out.append(c)      # no doubled line on a ridge
        k += 1
    return out


def piece():
    L = ExactLens(INCL, wide=True); mm = lambda p: C + S * p
    ang = np.linspace(0, 2 * np.pi, 2881)
    orbit = lambda r, n=0: mm(L.image(n, ang, np.full_like(ang, r)))
    rim = orbit(6.0); inrim = MPath(rim).contains_points          # image of the inner edge r = 6M
    field = shift_field(L)
    get = lambda s: [mm(q) for q in iso_lines(L, [float(np.exp(s))], field=field)[float(np.exp(s))]]
    blue, red, black = [], [], []

    # the body's orbit: a bound geodesic in the plane facing us, one revolution, apsis opposite the body.
    # It does not close (the apsis advances); the two ends meet behind the body. Drawn as the lens shows it.
    def track(p):
        chi = np.linspace(np.pi, 2.2 * np.pi, 6000); f = 1 / np.sqrt(1 - (6 + 2 * ECC * np.cos(chi)) / p)
        phi = np.r_[0, np.cumsum((f[1:] + f[:-1]) / 2 * np.diff(chi))]; r = p / (1 + ECC * np.cos(chi))
        a = np.linspace(-np.pi, np.pi, 2401); b = L.b(0, np.full_like(a, np.pi / 2), np.interp(np.abs(a), phi, r))
        return C + S * np.column_stack([b * np.cos(APO + a), b * np.sin(APO + a)])
    p = brentq(lambda p: track(p)[:, 1].min(), 12, 22); path = track(p); dot = path[0]
    offdot = lambda q: np.hypot(*(q - dot).T) > DOT_R
    print("p", p, "body", dot, "path box", path.min(0), path.max(0))

    def cap(s):                                                   # contour closed along the rim
        q = max(get(s), key=len); i, j = [int(np.hypot(*(rim - e).T).argmin()) for e in (q[-1], q[0])]
        n = len(rim) - 1; fwd = (j - i) % n; far = rim[:-1, 0].argmax() if s > 0 else rim[:-1, 0].argmin()
        k = np.arange(fwd + 1) if (far - i) % n < fwd else -np.arange(n - fwd + 1)
        return np.vstack([q, rim[(i + k) % n]])

    # 1. two families of shift contours; the most shifted gas is a solid
    panel = lambda q: (q[:, 0] >= BAR) & (q[:, 1] >= 0) & (q[:, 1] <= 180)
    for s in BLUES:
        for q in get(s): blue += clip(q, panel)
    for s in REDS:
        for q in get(s): red += clip(q, offdot)
    capb, capr = cap(BLUES[-1]), cap(REDS[-1])
    print("lens", capb.min(0), "core", capr.max(0))
    blue += echoes(capb, INK_BLUE, 1); red += echoes(capr, INK_RED, 1)

    # 2. the blade |ln(1+z)| < EPS; the orbit passes over its upper half and behind its lower half
    lo, hi = get(-EPS), get(EPS); lower = None
    for sgn in (1, -1):
        a, b = [max((q for q in fam if sgn * (q[:, 1].mean() - C[1]) > 0), key=len) for fam in (lo, hi)]
        a, b = [q if np.hypot(*(q[0] - C)) < np.hypot(*(q[-1] - C)) else q[::-1] for q in (a, b)]
        a, b = [clip(q, lambda t: (t[:, 1] >= 0) & (t[:, 1] <= 180))[0] for q in (a, b)]
        poly = np.vstack([a, b[::-1]])
        if sgn < 0: lower = MPath(np.vstack([poly, poly[:1]])).contains_points
        black += echoes(poly, INK_BLADE, 0, path if sgn > 0 else None, GAP)

    # 3. the hole: shadow 3 sqrt 3 M behind the near side of the disk, and the second image of the inner edge
    black.append(rim)
    sh = circle(C, BC * S - 0.15); d = np.vstack(clip(np.roll(sh[:-1], len(sh) // 4, 0), inrim))
    black.append(d); edge = cKDTree(densify(rim, 0.05)); keep = lambda q: inrim(q) & (edge.query(q)[0] > TOUCH)
    for q in np.arange(BC * S - 0.15 - CORE, 0.2, -CORE):         # rings of equal impact parameter, whole or hidden below by the disk
        ring = circle(C, q); ring = np.roll(ring[:-1], len(ring) // 4, 0)
        black += [circle(C, q)] if keep(ring).all() else clip(ring, keep, least=1.5)
    g = orbit(6.0, 1); s = np.log(one_plus_z(6.0, (g[:, 0] - C[0]) / S, L.incl))
    for pen, keep in ((red, s > EPS), (blue, s < -EPS), (black, np.abs(s) <= EPS)):
        h = np.roll(np.arange(len(g) - 1), -int(np.argmin(g[:-1, 1])))
        for q in split(g[h], keep[h]): pen += clip(q, inrim, least=0.6)

    # 4. the orbit and its body
    black += clip(path, lambda q: offdot(q) & ~lower(q))
    black += [circle(dot, q) for q in np.arange(DOT_R, 0.2, -CORE)]

    # 5. the bar (nested bars) and the rule
    t = BAR / 17
    for k in range(9):
        e = k * t; black.append(np.array([[e, e], [BAR - e, e], [BAR - e, 180 - e], [e, 180 - e], [e, e]]))
    black.append(np.array([[BAR, 0], [267.0, 0]]))

    # 6. wave fan in the corner, blue left and red right like the disk: the same WAVES wavefronts at both extremes
    zmin, zmax = edge_range(L); R = WAVES * LAM * zmax; Q = np.array([267.0 - R, 0.0])
    for k in range(1, WAVES + 1):
        for lst, z, a0 in ((red, zmax, 0.0), (blue, zmin, np.pi / 2)):
            a = circle(Q, k * LAM * z, a0, a0 + np.pi / 2); lst.append(a[::-1] if k % 2 else a)
    black.append(np.array([Q, Q + [0, R]]))
    print("fan", Q, R, WAVES * LAM * zmin)
    return {"layers": [("receding", RED, red), ("approaching", BLUE, blue), ("unshifted", BLACK, black)], "bounds": SHEET}
