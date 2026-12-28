"""BAUHAUS SHIFT, r01 opus. World units are millimetres on the 267 x 180 drawing area, origin bottom-left."""
import os, sys
from pathlib import Path
import numpy as np
from matplotlib.path import Path as MPath
from lens import *
from forms import *
sys.path.insert(0, str(Path(__file__).resolve().parents[4] / "isoredshift" / "data"))
from scipy.spatial import cKDTree
from physics import ExactLens, iso_lines, shift_field, edge_range, one_plus_z

SHEET = (0.0, 0.0, 267.0, 180.0)
INCL = 60                       # degrees from the disk axis
C = np.array([117.0, 92.0])     # the hole
S = 4.6                         # mm per M
PITCH = 0.55                    # solid areas
STEP = 0.015                    # the one level law: equal steps of ln(1+z), both pens
EPS = 0.02                      # the black blade is |ln(1+z)| < EPS
S_BLUE, S_RED = -0.08, 0.2    # outermost loops: the last ones that close on the sheet
CAP_B, CAP_R = -0.17, 0.5     # solid caps: the most shifted gas
ORBIT = 18.0                    # M, the thin circle: that orbit seen face-on
DOT_ANG, DOT_R = np.radians(42), 6.4
Q, WAVES, LAM = np.array([251.0, 92.0 - 18 * 4.6]), 24, 0.68   # wave fan: corner, number of wavefronts, emitted pitch
GAP = 1.3                       # clear paper round a solid that hides a line


def clip(p, inside, n=40):
    """Runs of polyline p where inside(points) holds; every cut is bisected onto the edge itself."""
    p = densify(np.asarray(p, float), 0.15); ok = inside(p); out = []
    def edge(a, b):             # a inside, b outside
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
        if length([q]) > 0.8: out.append(q)
    return out


def scan(poly, pitch, angle=0.0, inset=0.0):
    """Solid area: parallel lines whose ends are the exact intersections with the closed outline."""
    a = np.radians(angle); R = np.array([[np.cos(a), np.sin(a)], [-np.sin(a), np.cos(a)]])
    q = np.asarray(poly) @ R.T; q2 = np.roll(q, -1, 0); out = []
    for k, y in enumerate(np.arange(q[:, 1].min() + pitch / 2, q[:, 1].max(), pitch)):
        hit = (q[:, 1] > y) != (q2[:, 1] > y)
        x = np.sort(q[hit, 0] + (y - q[hit, 1]) * (q2[hit, 0] - q[hit, 0]) / (q2[hit, 1] - q[hit, 1]))
        for x0, x1 in zip(x[::2], x[1::2]):
            if x1 - x0 > 2 * inset + 0.4:
                s = np.array([[x0 + inset, y], [x1 - inset, y]]) @ R
                out.append(s[::-1] if k % 2 else s)
    return out


def away(curve, d):
    """Predicate: farther than d from a curve."""
    t = cKDTree(densify(curve, 0.05)); return lambda p: t.query(p)[0] > d


def solid(poly, angle):
    """Hatched area that never runs along its own outline."""
    far = away(np.vstack([poly, poly[:1]]), 0.12); near = away(np.vstack([poly, poly[:1]]), 0.45); out = []
    for q in scan(poly, PITCH, angle):
        # keep crossings of the outline, drop the part that grazes it for long
        core = clip(q, near)
        full = clip(q, far)
        if core and length(full) - length(core) < 3.0: out += full
        else: out += [c for c in core if length([c]) > 6]
    return out


def circle(c, r, a0=0.0, a1=2 * np.pi):
    t = np.linspace(a0, a1, max(int(abs(a1 - a0) * r / 0.3), 24)); return np.column_stack([c[0] + r * np.cos(t), c[1] + r * np.sin(t)])


def turn(q):
    """Start a closed circle at its lowest point, so that a cut there leaves one arc and no seam."""
    k = q[:-1, 1].argmin(); return np.vstack([np.roll(q[:-1], -k, 0), q[k]])


def rings(r, c):
    """Solid disc: even concentric rings counted inwards from the exact radius r."""
    return [circle(c, q) for q in np.arange(r, 0.2, -PITCH)][::-1]


def piece():
    L = ExactLens(INCL, wide=True); mm = lambda p: C + S * p
    ang = np.linspace(0, 2 * np.pi, 1801)
    rim = mm(L.image(0, ang, np.full_like(ang, 6.0)))            # image of the inner edge r = 6M
    rimP = MPath(rim); inrim = rimP.contains_points
    dot = C + ORBIT * S * np.array([np.cos(DOT_ANG), np.sin(DOT_ANG)])
    offdot = lambda p: np.hypot(*(p - dot).T) > DOT_R + GAP
    field = shift_field(L)
    sb = -np.arange(-S_BLUE, -CAP_B + 1e-9, STEP); sr = np.arange(S_RED, CAP_R + 1e-9, STEP)
    get = lambda s: [mm(q) for q in iso_lines(L, [float(np.exp(s))], field=field)[float(np.exp(s))]]
    def cap(s):                                                  # contour closed along the rim
        q = max(get(s), key=len); i, j = [int(np.hypot(*(rim - e).T).argmin()) for e in (q[-1], q[0])]
        n = len(rim) - 1; fwd = (j - i) % n; k = np.arange(fwd + 1) if fwd < n / 2 else -np.arange(n - fwd + 1)
        return np.vstack([q, rim[(i + k) % n]])
    blue, red, black = [], [], []

    # 1. two wing families
    for s in sb: blue += get(s)
    for s in sr:
        for q in get(s): red += clip(q, offdot)
    blue += solid(cap(sb[-1]), 90); red += solid(cap(sr[-1]), 0)

    # 2. the blade: |ln(1+z)| < EPS, bounded by its own two contours, solid
    lo, hi = get(-EPS), get(EPS)
    blades = []
    for sgn in (1, -1):
        a = max((q for q in lo if sgn * (q[:, 1].mean() - C[1]) > 0), key=len)
        b = max((q for q in hi if sgn * (q[:, 1].mean() - C[1]) > 0), key=len)
        a, b = [q if np.hypot(*(q[0] - C)) < np.hypot(*(q[-1] - C)) else q[::-1] for q in (a, b)]
        a, b = [q[(q[:, 1] > -30) & (q[:, 1] < 210)] for q in (a, b)]
        poly = np.vstack([a, b[::-1]])
        frame = lambda p: (p[:, 1] >= 0) & (p[:, 1] <= 180) & (p[:, 0] >= 0) & (p[:, 0] <= 267)
        black.append(np.vstack([q for q in scan(poly, PITCH) if frame(q).all()]))   # one serpentine stroke
        blades.append(MPath(poly))

    # 3. the hole: solid shadow disc, seen only inside the rim (the near side of the disk hides the rest)
    off = away(rim, GAP); keep = lambda p: inrim(p) & off(p)
    t = np.gradient(rim[:-1], axis=0); t /= np.hypot(*t.T)[:, None]
    lip = rim[:-1] + GAP * np.column_stack([-t[:, 1], t[:, 0]])   # the rim moved inwards by GAP (rim runs anticlockwise)
    if not inrim(lip[:1])[0]: lip = 2 * rim[:-1] - lip
    lip = np.vstack([lip, lip[:1]])
    black.append(rim)
    inner = lambda p: inrim(p) & away(lip, 0.3)(p) & off(p)
    for q in rings(BC * S, C)[:-1]: black += clip(q if inner(q).all() else turn(q), inner)
    black += clip(turn(circle(C, BC * S)), keep)                       # the critical curve, b = 3 sqrt 3 M
    black += clip(np.roll(lip[:-1], -len(lip) // 2, 0), lambda p: np.hypot(*(p - C).T) < BC * S)   # its lower edge, cut by the disk in front
    # ghost of the disk (order 1): inner edge and far edge, broken by the disk in front
    ring = lambda p: keep(p) & (np.hypot(*(p - C).T) > BC * S)
    for r in (6.0,):
        g = mm(L.image(1, ang, np.full_like(ang, r))); black += clip(np.roll(g[:-1], -len(g) // 2, 0), ring)

    # 4. orbit circle and the body on it
    out = lambda p: offdot(p) & ~blades[0].contains_points(p) & ~blades[1].contains_points(p)
    black += clip(circle(C, ORBIT * S), out)
    black += rings(DOT_R, dot)

    # 5. wave fan: the same WAVES wavefronts at the shortest and the longest received wavelength
    zmin, zmax = edge_range(L)
    print("1+z on the rim", zmin, zmax, "fan pitches", LAM * zmin, LAM * zmax)
    black.append(np.array([[C[0], Q[1]], [267.0, Q[1]]]))         # base rule: tangent to the orbit, carries the fan
    for k in range(1, WAVES + 1):
        for lst, z, a0 in ((red, zmax, np.pi / 2), (blue, zmin, 0.0)):
            a = circle(Q, k * LAM * z, a0, a0 + np.pi / 2); lst.append(a[::-1] if k % 2 else a)
    return {"layers": [("receding", RED, red), ("approaching", BLUE, blue), ("unshifted", BLACK, black)], "bounds": SHEET}
