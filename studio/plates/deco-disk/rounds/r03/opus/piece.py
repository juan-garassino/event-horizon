"""DECO DISK r03 / opus: THE CROWNED HOLE, set off-centre. One disk drawn twice: as a camera sees it (gold direct image,
crimson ghost, black sun) and as it really is (the black fan in the corner). World units M = 1, origin at the centre
of the hole; 1 M = 4.4 mm on paper. mm(v) converts paper mm to M; at(x, y) converts sheet mm (from the centre)."""
from lens import *
from forms import *
from scipy.interpolate import CubicSpline
from scipy.integrate import quad
from scipy.optimize import brentq
from functools import lru_cache

GOLD, CRIMSON = "#a87b1e", "#b0122b"
GR = (1 + 5 ** 0.5) / 2
S = 4.4
mm = lambda v: v / S
CX, CY = 133.5 - 267 / GR ** 2, -14.0               # the hole's centre: golden section of the width
sheet = lambda x, y: np.array([mm(x - CX), mm(y - CY)])
(X0, Y0), (X1, Y1) = sheet(-133.5, -90), sheet(133.5, 90)
PITCH, JOINT = mm(0.55), mm(1.0)
EDGE = 6.0 * (20 / 6) ** (np.arange(8) / 7)         # 6M ... 20M in seven equal ratios: gold, paper, gold, paper, ...
R_BODY = float(EDGE[6])                             # the body rides this ring in all three pictures
T_BODY = np.radians(48)                             # its image angle, clockwise from the top
PHI_BODY = np.arctan(np.tan(T_BODY) * np.cos(np.radians(80)))   # its true azimuth, from the line of sight behind the hole

knots = np.r_[np.load(TABLES / "wide80_n0.npz")["alpha"], 2 * np.pi]
_L = Lens(80, True)


def turned(b, r):
    """Angle swept by a ray of impact parameter b from infinity down to r (no periastron on the way)."""
    return quad(lambda u: 1 / np.sqrt(1 / b**2 - u * u * (1 - 2 * u)), 0, 1 / r)[0]


def ring_b(n, r):
    """b(alpha) of one isoradial as a periodic cubic through the table nodes. Where the direct b is below 3 sqrt 3 M
    the kit table falls back to a flat-space ellipse (up to 4 % low on the 6M ring); those nodes are solved exactly."""
    r = min(max(r, 6 + 1e-6), 159.0)
    b = _L.b(n, knots, np.full_like(knots, r)); b[-1] = b[0]
    if n == 0:
        for i in np.flatnonzero(b < BC + 0.05):
            c = np.cos(knots[i]); g = np.arccos(c / np.hypot(c, 1 / np.tan(np.radians(80))))
            b[i] = brentq(lambda v: turned(v, r) - g, 1e-3, r / np.sqrt(1 - 2 / r) * (1 - 1e-9))
        b[-1] = b[0]
    return CubicSpline(knots, b, bc_type="periodic")


def ang(p): return np.mod(np.arctan2(p[:, 1], p[:, 0]) + np.pi / 2, 2 * np.pi)
def rho(p): return np.hypot(p[:, 0], p[:, 1])
def gap(g, a): return g(a) if callable(g) else g
def beyond(bf, g=0.0): return lambda p: rho(p) - bf(ang(p)) - gap(g, ang(p))
def within(bf, g=0.0): return lambda p: bf(ang(p)) - rho(p) - gap(g, ang(p))


def perp(bf, d):
    """d mm measured square to the ring, expressed along the radius."""
    def g(a):
        h = 1e-4; b, db = bf(a), (bf(a + h) - bf(a - h)) / (2 * h)
        return mm(d) * np.hypot(b, db) / b
    return g


def off(c, r): return lambda p: np.hypot(p[:, 0] - c[0], p[:, 1] - c[1]) - r


def cut(strokes, *fs, tiny=0.2):
    """Keep where every signed function is positive; ends are interpolated onto the zero, so every cut is exact."""
    for f in fs:
        out = []
        for q in strokes:
            q = densify(np.asarray(q, float), 0.04); v = f(q); cur = []
            for i in range(len(q)):
                if i and (v[i] > 0) != (v[i - 1] > 0):
                    x = q[i - 1] + (q[i] - q[i - 1]) * v[i - 1] / (v[i - 1] - v[i])
                    if v[i] > 0: cur = [x]
                    else: out.append(np.array(cur + [x])); cur = []
                if v[i] > 0: cur.append(q[i])
            if len(cur) > 1: out.append(np.array(cur))
        strokes = out
    return [q for q in strokes if length([q]) > tiny]


def curve(bf, n=2881):
    a = np.linspace(0, 2 * np.pi, n); b = bf(a)
    return np.column_stack([b * np.sin(a), -b * np.cos(a)])


def circle(c, r, n=361):
    t = np.linspace(0, 2 * np.pi, n) + np.pi / 2
    return np.column_stack([c[0] + r * np.cos(t), c[1] + r * np.sin(t)])


def disc(c, r):
    m = int(round(r / PITCH)); return [circle(c, r * k / m) for k in range(m, 0, -1)]


@lru_cache(None)
def ring(n, r): return ring_b(n, r)


def clear_of(bf, d, inside=False):
    """Distance to a ring minus d mm: an even gap measured square to the ring, on its outer (or inner) side."""
    q = curve(bf, 7201); tree = cKDTree(q)
    return lambda p: np.where((rho(p) > bf(ang(p))) != inside, tree.query(p)[0], -1) - mm(d)



# ---- tone. One law on the whole sheet: distance between tone lines = 0.60 mm (0.55 in the fan) * (peak flux / flux here) ** (1/3).
_a = np.linspace(0, 2 * np.pi, 721)
F_PEAK = max(np.nanmax(_L.flux(0, _a, np.full_like(_a, r))[0]) for r in np.linspace(6.5, 14, 40))


def tone(n, i, body, *masks, tiny=0.9):
    """Flutes: spokes of the disk between a band's two true rings. A disk spoke stays straight in the image, so each
    flute runs from ring to ring and needs no mask; the distance between flutes follows the light."""
    b0, b1 = ring(n, float(EDGE[i])), ring(n, float(EDGE[i + 1]))
    a = np.linspace(0, 2 * np.pi, 7201) + np.pi                        # start at the crown
    r = float(np.sqrt(EDGE[i] * EDGE[i + 1])); F = _L.flux(n, a, np.full_like(a, r))[0]
    p = mm(0.60) * (F_PEAK / np.maximum(F, 1e-12)) ** (1 / 3)
    w = np.mod(a, 2 * np.pi); N = np.r_[0, np.cumsum(b0(w)[1:] / p[1:]) * (a[1] - a[0])]
    m = int(N[-1]); t = np.interp((np.arange(m) + 0.5) * N[-1] / m, N, a); t = np.mod(t, 2 * np.pi)
    e = np.column_stack([np.sin(t), -np.cos(t)]); A, B = e * b0(t)[:, None], e * b1(t)[:, None]
    F = [np.array([u, v]) for u, v in zip(A, B)]
    F = [q for q in F if (body(densify(q, 0.02)) > 0).all()]            # a flute at the body is left out whole, never stubbed
    return cut([q[::1 if k % 2 else -1] for k, q in enumerate(F)], *masks, tiny=mm(tiny))


# ---- stepped frame: walls (left, right) and tops in sheet mm. Each wall stands over the widest point of a gold ring.
_w = [S * float(ring(0, float(EDGE[k]))(np.pi / 2)) for k in (7, 5, 3, 1)]
WALLS = [(-133.5, 133.5), (CX - _w[0], 133.5), (CX - _w[1], CX + _w[1]), (CX - _w[2], CX + _w[2]), (CX - _w[3], CX + _w[3])]
TOPS = [14.0, 36.0, 56.0, 74.0, 90.0]
FLOOR = -84.5


def pediment(d):
    def f(p):
        x, y = S * p[:, 0] + CX, S * p[:, 1] + CY
        return np.max([np.min([x - l - d, r - d - x, t - d - y], axis=0) for (l, r), t in zip(WALLS, TOPS)], axis=0)
    return f


def pediment_line(d):
    L, R = [[WALLS[0][0] + d, FLOOR]], [[WALLS[0][1] - d, FLOOR]]
    for i, ((l, r), t) in enumerate(zip(WALLS, TOPS)):
        L.append([l + d, t - d])
        if i < 4: L.append([WALLS[i + 1][0] + d, t - d])
        if i == 0: continue
        R.append([r - d, t - d])
        if i < 4: R.append([WALLS[i + 1][1] - d, t - d])
    P = np.array(L + R[::-1]); return np.column_stack([mm(P[:, 0] - CX), mm(P[:, 1] - CY)])


def fan(corner):
    """The same disk in plan, unbent, at 1/golden-ratio of the scale: one quarter, seen from above, observer below."""
    k = 1 / GR; out = []
    arc = lambda r, a0=0.0, a1=np.pi / 2: corner + k * r * np.column_stack([np.sin(t := np.linspace(a0, a1, 181)), np.cos(t)])
    body = corner + k * R_BODY * np.array([np.sin(PHI_BODY), np.cos(PHI_BODY)])
    f = lambda r: flux_observed_vec(np.array([r]), 1.0, np.array([1.0]))[0]
    peak = max(f(r) for r in np.linspace(7, 14, 200))
    m = int(k * 2 / PITCH); radii = [2 * j / m for j in range(1, m + 1)] + [3.0] + [float(r) for r in EDGE]
    for i in (0, 2, 4, 6):
        r = float(EDGE[i])
        lo, hi = float(EDGE[i]), float(EDGE[i + 1]); p = PITCH * (peak / f(np.sqrt(lo * hi))) ** (1 / 3); n = int(round(k * (hi - lo) / p))
        radii += [lo + (hi - lo) * j / n for j in range(1, n)]
    for j, r in enumerate(sorted(radii)): out += cut([arc(r)[::1 if j % 2 else -1]], off(body, mm(2.0) + mm(0.8)))
    return out + disc(body, mm(2.0))


def piece():
    B0 = [ring(0, float(r)) for r in EDGE]; B1 = [ring(1, float(r)) for r in EDGE]
    inner, rim = B0[0], B0[-1]
    gold, red, black = [], [], []

    e = np.array([np.sin(T_BODY), np.cos(T_BODY)])                 # one line through the hole carries both images
    P0 = e * float(B0[6](np.pi - T_BODY)); P1 = -e * float(B1[6](2 * np.pi - T_BODY))
    D0, D1 = mm(3.3), mm(1.65)
    free0, free1 = off(P0, D0 + JOINT), off(P1, D1 + mm(0.7))
    outside = clear_of(rim, 1.0); below = lambda p: -p[:, 1]

    for bf in B0: gold += cut([curve(bf)], free0)
    gold += cut([curve(lambda a: rim(a) + perp(rim, 0.55)(a))], lambda p: np.ones(len(p)))
    for i in (0, 2, 4, 6): gold += tone(0, i, free0)
    for bf in B1: red += cut([curve(bf)], below, outside, free1)
    for i in (0, 2, 4, 6): red += tone(1, i, free1, below, outside)
    red += cut([curve(B1[-1])], within(inner), lambda p: p[:, 1] + 1)
    gold += disc(P0, D0); red += disc(P1, D1)

    up = np.array([0, JOINT])
    black += cut(disc((0, 0), BC), lambda p: within(inner)(p - up))
    black += cut([curve(inner) + up], within(lambda a: np.full_like(a, BC)), below)

    # sunburst: spokes of equal disk azimuth; lensing keeps every spoke in its own plane, so it stays straight
    SUB = 6; ray0 = clear_of(rim, 1.55)
    for w in range(-10, 11, 2):
        for j in range(SUB + 1 if w else 17):
            phi = np.radians(2.5 * (w - 0.5 + j / SUB))
            t = np.arctan2(np.sin(phi), np.cos(phi) * np.cos(np.radians(80))); u = np.array([np.sin(t), np.cos(t)])
            if w == 0: q = np.array([[(j - 8) * PITCH, 6], [(j - 8) * PITCH, 45]])      # the disk's axis, solid
            else: q = np.array([u * 6, u * 60])
            black += cut([q[::1 if j % 2 else -1]], ray0, pediment(4.4))

    for d in (0.0, .55, 1.1, 1.65, 4.4): P = pediment_line(d); black += [np.array(q) for q in zip(P[:-1], P[1:])]
    for j in range(11):
        y = mm(FLOOR - 0.55 * j + 0.0 - CY); black.append(np.array([[X0, y], [X1, y]])[::1 if j % 2 else -1])
    black += fan(sheet(-133.5 + 4.4, FLOOR))
    return {"layers": [("direct image", GOLD, gold), ("ghost image", CRIMSON, red), ("hole, true disk, frame", BLACK, black)],
            "bounds": (X0, Y0, X1, Y1)}
