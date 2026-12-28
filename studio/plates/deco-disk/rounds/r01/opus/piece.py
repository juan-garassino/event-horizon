"""DECO DISK / opus: THE CROWNED HOLE. Art Deco proscenium: black sun, gold crown, crimson pendant, stepped pediment.
World units M = 1, origin at the centre of the hole; 1 M = 4.1 mm on paper. mm(v) converts paper mm to M."""
from lens import *
from forms import *
from scipy.interpolate import CubicSpline
from scipy.integrate import quad
from scipy.optimize import brentq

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


def tread(bf):
    """Hatch clearance: 0.3 mm from an outline that is steep, 0.47 mm where it runs nearly level."""
    def g(a):
        h = 1e-4; b, db = bf(a), (bf(a + h) - bf(a - h)) / (2 * h)
        dx, dy = db * np.sin(a) + b * np.cos(a), -db * np.cos(a) + b * np.sin(a)
        level = np.clip(1.6 - 4 * np.abs(dy) / np.hypot(dx, dy), 0, 1)
        return mm(CLEAR + (0.47 - CLEAR) * level) * np.hypot(b, db) / b      # perpendicular mm, measured along the radius
    return g


def off(c, r): return lambda p: np.hypot(p[:, 0] - c[0], p[:, 1] - c[1]) - r
def left(p): return -p[:, 0]
def right(p): return p[:, 0]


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


def level_lines(y0, y1, pitch, x=32.0):
    """Horizontal hatch, alternating direction for short pen travel; levels are multiples of the pitch."""
    k = np.arange(np.ceil(y0 / pitch), np.floor(y1 / pitch) + 1)
    return [np.array([[-x, j * pitch], [x, j * pitch]])[::1 if int(j) % 2 else -1] for j in k]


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
    B0 = [ring_b(0, r) for r in EDGE]; B1 = [ring_b(1, r) for r in EDGE]
    inner, rim = B0[0], B0[-1]
    gold, red, black = [], [], []

    # one body at R_BODY, seen twice: both images on one line through the centre
    at = lambda b, a: np.array([b * np.sin(a), -b * np.cos(a)])
    P0 = at(float(ring_b(0, R_BODY)(A_BODY)), A_BODY)
    P1 = at(float(ring_b(1, R_BODY)(A_BODY + np.pi)), A_BODY + np.pi)
    D0, D1 = mm(3.3), mm(1.65)
    free0, free1 = off(P0, D0 + JOINT), off(P1, D1 + mm(0.7))

    # crown: direct image. Gold bands: solid where the gas approaches (left), open where it recedes (right)
    for bf in B0: gold += cut([curve(bf)], free0)
    for i in (0, 2, 4, 6):
        gold += cut(level_lines(-6, 16, PITCH), left, beyond(B0[i], tread(B0[i])), within(B0[i + 1], tread(B0[i + 1])))
    # pendant: ghost image below the front rim, same radii, same rule
    for bf in B1[1:]: red += cut([curve(bf)], beyond(rim, JOINT), free1, lambda p: -p[:, 1])
    for i in (2, 4, 6):
        red += cut(level_lines(-12, -5, PITCH), left, beyond(B1[i], tread(B1[i])), within(B1[i + 1], tread(B1[i + 1])), beyond(rim, JOINT), free1)
    red += cut([curve(B1[-1])], within(inner))
    gold += disc(P0, D0); red += disc(P1, D1)

    # black sun
    up = np.array([0, JOINT])                       # the disk's front edge, lifted by one white joint, cuts the sun
    black += cut(disc((0, 0), BC), lambda p: within(inner)(p - up))

    black += cut([curve(inner) + up], within(lambda a: np.full_like(a, BC)), lambda p: -p[:, 1])

    # sunburst: spokes of equal disk azimuth. Lensing keeps every ray in its own plane, so they stay straight
    SUB = 6                                         # every beam is 2.5 degrees of disk azimuth in six equal parts
    for w in range(-10, 11, 2):
        for j in range(SUB + 1):
            phi = np.radians(2.5 * (w - 0.5 + j / SUB))
            t = np.arctan2(np.sin(phi), np.cos(phi) * np.cos(np.radians(80))); e = np.array([np.sin(t), np.cos(t)])
            black += cut([np.array([e * 6, e * 45])[::1 if j % 2 else -1]], beyond(rim, JOINT), pediment(mm(4.4)))

    # pediment: three passes and two thin lines; each straight edge is its own stroke so corners stay square
    for d in (0.0, .55, 1.1, 3.0, 4.4):
        P = pediment_line(mm(d))
        for a, b in zip(P[:-1], P[1:]):
            if np.hypot(*(b - a)) > 1e-6: black += cut([np.array([a, b])], beyond(rim, JOINT))

    # plinth under the pendant: half widths 2M, 3M, 3 sqrt 3 M, 6M; the ground line carries it to the pediment's walls
    y = Y0 + mm(0.05) + 4 * 10 * PITCH + 3 * mm(1.0)
    for w in (2.0, 3.0, BC, 6.0):
        for j in range(11): black.append(np.array([[-w, y - j * PITCH], [w, y - j * PITCH]])[::1 if j % 2 else -1])
        y -= 10 * PITCH + mm(1.0)
    for sgn in (-1, 1):
        for j, d in enumerate((0.0, .55, 1.1, 3.85, 5.5)):
            yy = Y0 + mm(0.05 + d); black.append(np.array([[sgn * (6 + JOINT), yy], [sgn * WALLS[0], yy]])[::1 if j % 2 else -1])
    return {"layers": [("direct image", GOLD, gold), ("ghost image", CRIMSON, red), ("hole, sunburst, architecture", BLACK, black)],
            "bounds": (X0, Y0, X1, Y1)}
