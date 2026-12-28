"""DECO DISK r02 / opus: THE CROWNED HOLE. Black sun, engraved gold crown, black axis, hanging crimson pendant, closed frame.
World units M = 1, origin at the centre of the hole; 1 M = 4.1 mm on paper. mm(v) converts paper mm to M."""
from lens import *
from forms import *
from scipy.interpolate import CubicSpline
from scipy.integrate import quad
from scipy.optimize import brentq
from functools import lru_cache

GOLD, CRIMSON = "#a87b1e", "#b0122b"
S = 4.1
mm = lambda v: v / S
CY = -20.0                                          # paper height of the hole's centre, mm from the sheet centre
X0, X1, Y0, Y1 = -mm(133.5), mm(133.5), mm(-90 - CY), mm(90 - CY)
CLEAR = 0.30                                        # mm between hatch ends and a steep outline
PITCH, JOINT = mm(0.55), mm(1.0)
EDGE = 6.0 * 5.0 ** (np.arange(8) / 7)              # 6M ... 30M in seven equal ratios: gold, paper, gold, paper, ...
R_BODY = float(EDGE[6])                    # the body rides the 23.8M ring like a bead
A_BODY = np.pi - np.radians(38)                     # image angle, clockwise side of the crown (receding side)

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


# Tone of the approaching half: pitch in mm between tone lines, one value per filled band, 6M band first.
# Order of the gold pitches = order of the observed flux at the left tip (1.4 : 3.3 : 1.45 : 0.46, peak near 10M).
GOLD_PITCH = {0: 0.66, 2: 0.55, 4: 0.66, 6: 1.04}
RED_PITCH = {2: 0.55, 4: 0.60, 6: 0.80}
AXIS = 1.10 + 0.90                                      # mm, half width of the slot that holds the axis


def contour_tone(n, i, pitch, b1, *masks, tiny=3.0):
    """Lines parallel to the band's inner ring at 1, 2, 3 ... pitches, each running until it meets the outer ring b1.
    A steep end lands on the ring; a grazing end stops 0.47 mm short plus at most 2 mm, so ink never stacks."""
    b0 = ring(n, float(EDGE[i]))
    q = curve(b0, 5761); t = np.gradient(q, axis=0); t[[0, -1]] = t[1]; t /= np.hypot(*t.T)[:, None]
    normal = np.column_stack([t[:, 1], -t[:, 0]])
    if (normal * q).sum() < 0: normal = -normal
    touch = clear_of(b1, 0.02, inside=True); out = []
    for k in range(1, 80):
        got = []
        for g in cut([q + normal * mm(k * pitch)], touch):
            g = densify(g, 0.02); d = S * touch(g) + 0.02
            s = S * np.r_[0, np.cumsum(np.hypot(*np.diff(g, axis=0).T))];
            for a, z in runs(d > max(0.47, 0.6 * pitch)): got.append(g[(s >= s[a] - 2.0) & (s <= s[z - 1] + 2.0)])
        got = cut(got, left_of_axis, *masks, tiny=mm(tiny))
        if not got: break
        out += [g[::1 if k % 2 else -1] for g in got]
    return out


@lru_cache(None)
def ring(n, r): return ring_b(n, r)


def clear_of(bf, d, inside=False):
    """Distance to a ring minus d mm: an even gap measured square to the ring, on its outer (or inner) side."""
    q = curve(bf, 7201); tree = cKDTree(q)
    return lambda p: np.where((rho(p) > bf(ang(p))) != inside, tree.query(p)[0], -1) - mm(d)


def left_of_axis(p): return -p[:, 0] - mm(AXIS)
def axis_gap(p): return np.abs(p[:, 0]) - mm(AXIS)


# stepped pediment: (half width, top), in M. Each wall drops onto the widest point of a gold ring.
WALLS = [float(ring_b(0, r)(np.pi / 2)) for r in (EDGE[7], EDGE[5], EDGE[3], EDGE[1])]
TOPS = [mm(v - CY) for v in (24.0, 50.0, 72.0, 90.0)]


def pediment(d):
    """Signed distance-like function, positive inside the pediment inset by d."""
    def f(p):
        return np.max([np.minimum(w - d - np.abs(p[:, 0]), h - d - p[:, 1]) for w, h in zip(WALLS, TOPS)], axis=0)
    return f


def pediment_line(d):
    pts = [[WALLS[0] - d, 0.0]]
    for i, (w, h) in enumerate(zip(WALLS, TOPS)):
        pts.append([w - d, h - d])
        pts.append([(WALLS[i + 1] if i < 3 else d) - d, h - d])
    pts = np.array(pts)
    return np.vstack([pts * [1, 1], (pts * [-1, 1])[::-1]])


def piece():
    B0 = [ring(0, float(r)) for r in EDGE]; B1 = [ring(1, float(r)) for r in EDGE]
    inner, rim = B0[0], B0[-1]
    gold, red, black = [], [], []

    # one body at R_BODY, seen twice: both images on one line through the centre
    at = lambda b, a: np.array([b * np.sin(a), -b * np.cos(a)])
    P0 = at(float(ring(0, R_BODY)(A_BODY)), A_BODY)
    P1 = at(float(ring(1, R_BODY)(A_BODY + np.pi)), A_BODY + np.pi)
    D0, D1 = mm(3.3), mm(1.65)
    free0, free1 = off(P0, D0 + JOINT), off(P1, D1 + mm(0.7))
    outside = clear_of(rim, 1.0)

    # crown: direct image. Rings all round; tone lines are isoradials too, on the approaching (left) half
    for bf in B0: gold += cut([curve(bf)], free0, axis_gap)
    rim2 = lambda a: rim(a) - perp(rim, 0.55)(a)         # thick line: the rim is drawn as a close pair
    gold += cut([curve(rim2)], axis_gap)
    for i, pitch in GOLD_PITCH.items(): gold += contour_tone(0, i, pitch, rim2 if i == 6 else B0[i + 1])
    # pendant: ghost image below the front rim, same radii, same rule
    for bf in B1[1:]: red += cut([curve(bf)], lambda p: -p[:, 1], outside, free1, axis_gap)
    for i, pitch in RED_PITCH.items(): red += contour_tone(1, i, pitch, B1[i + 1], lambda p: -p[:, 1], outside, free1, tiny=6.0)
    red += cut([curve(B1[-1])], within(inner), lambda p: p[:, 1] + 1)
    gold += disc(P0, D0); red += disc(P1, D1)

    # black sun, cut one joint above the disk's front edge
    up = np.array([0, JOINT])
    black += cut(disc((0, 0), BC), lambda p: within(inner)(p - up))
    black += cut([curve(inner) + up], within(lambda a: np.full_like(a, BC)), lambda p: -p[:, 1])

    # sunburst: spokes of equal disk azimuth. Lensing keeps every ray in its own plane, so they stay straight
    SUB = 6
    for w in range(-10, 11, 2):
        for j in range(SUB + 1):
            if w == 0 and j == SUB // 2: continue        # the axis stands here
            phi = np.radians(2.5 * (w - 0.5 + j / SUB))
            t = np.arctan2(np.sin(phi), np.cos(phi) * np.cos(np.radians(80))); e = np.array([np.sin(t), np.cos(t)])
            black += cut([np.array([e * 6, e * 45])[::1 if j % 2 else -1]], outside, pediment(mm(4.4)))

    # frame: three passes and two thin lines, legs down to the base, an even gap where the disk tips cross
    base = Y0 + mm(0.05) + 10 * PITCH
    for d in (0.0, .55, 1.1, 3.0, 4.4):
        P = pediment_line(mm(d)); P[[0, -1], 1] = base
        for a, b in zip(P[:-1], P[1:]):
            if np.hypot(*(b - a)) > 1e-6: black += cut([np.array([a, b])], outside)
    for j in range(11): black.append(np.array([[-WALLS[0], base - j * PITCH], [WALLS[0], base - j * PITCH]])[::1 if j % 2 else -1])

    # axis: the disk's rotation axis projects to this vertical. Five lines, stepped finial under the pendant
    top = TOPS[3] - mm(4.4); foot = -float(B1[-1](0.0))
    for k in range(-2, 3):
        x = k * PITCH; drop = mm(6.0 - 2.0 * abs(k))
        black.append(np.array([[x, top], [x, float(inner(np.pi))]]))
        black.append(np.array([[x, -float(inner(0.0))], [x, foot - drop]]))
    return {"layers": [("direct image", GOLD, gold), ("ghost image", CRIMSON, red), ("hole, axis, sunburst, frame", BLACK, black)],
            "bounds": (X0, Y0, X1, Y1)}
