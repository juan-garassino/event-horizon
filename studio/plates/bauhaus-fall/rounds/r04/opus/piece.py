"""BAUHAUS FALL r04. The instant the falling body reaches r = 0, seen in space: every line is one flash of its light, as far as it has got.
World unit = 1 mm on the drawing area (267 x 180, origin bottom left).
Painleve-Gullstrand, M = 1: space is flat and flows inward at v = sqrt(2/r); light moves at 1 through it.
Rays are integrated from H = |p| - v(r) p.rhat (exact null geodesics). Body from rest at infinity: T(r) = -(sqrt2/3) r^1.5."""
import numpy as np
from lens import *
from forms import *

FW, FH = 267.0, 180.0
S = 21.5                                   # mm per M
C = np.array([84.0, 65.5])                 # the hole
TILT = np.radians(27.0)                    # direction the body falls from
U = np.array([np.cos(TILT), np.sin(TILT)])
BODY = 7.8                                 # drawn radius of the body, mm (not to scale)
BEAT = 4 / 3                               # M: the body's own time from the horizon to r = 0. r = 8M is exactly eight beats before the end
LAMP = 6                                   # at each full beat the lamp burns until the next flash: that gap is filled solid, this many steps, on the escaping side
PER, BEATS = 6, 4                          # flashes per beat; the first flash is sent four beats before the end (r = 5.04M)
INSIDE = 15                                # flashes in the last beat, sent from inside the horizon: closer together, so a darker red
BEAD = 1.7
PITCH = 0.6


def place(q): return C + S * (q @ np.array([U, [-U[1], U[0]]]))
def age(r): return np.sqrt(2) / 3 * r ** 1.5
def radius(t): return (3 * t / np.sqrt(2)) ** (2 / 3)


def critical(r0):
    """Launch angle (from outward) of the ray that winds onto the photon sphere: smaller angles escape."""
    if r0 <= 2 + 1e-9: return 0.0
    q = BC * np.sqrt(2 / r0)                # b = 3 sqrt3: r0 sin a + q cos a = 3 sqrt3
    return np.arctan2(r0, q) + np.sign(r0 - 3) * np.arccos(min(BC / np.hypot(r0, q), 1.0))


def front(r0, t_end, n=3000, dt=0.002):
    """The flash sent at r0, t_end later. Returns points (body axis = x) and launch angles; NaN once a ray has ended at r = 0."""
    ac = critical(r0); a = np.unique(np.r_[np.linspace(-np.pi, np.pi, n), ac, -ac])
    x = np.column_stack([np.full(len(a), float(r0)), 0 * a]); p = np.column_stack([np.cos(a), np.sin(a)]); live = np.ones(len(a), bool)
    def f(x, p):
        r = np.hypot(*x.T)[:, None]; h = x / r; v = np.sqrt(2 / r); pr = (p * h).sum(1, keepdims=True)
        return p / np.hypot(*p.T)[:, None] - v * h, v / r * (p - 1.5 * pr * h)
    m = max(int(np.ceil(t_end / dt)), 1); h = t_end / m
    for _ in range(m):
        X, P = x[live], p[live]
        k1 = f(X, P); k2 = f(X + h / 2 * k1[0], P + h / 2 * k1[1]); k3 = f(X + h / 2 * k2[0], P + h / 2 * k2[1]); k4 = f(X + h * k3[0], P + h * k3[1])
        x[live] = X + h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]); p[live] = P + h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        live &= np.hypot(*x.T) > 0.08; x[~live] = np.nan
    return x, a, ac


def circle(c, r, n=None):
    a = np.linspace(0, 2 * np.pi, n or max(int(2 * np.pi * r / 0.2), 40)) + TILT
    return np.asarray(c) + r * np.column_stack([np.cos(a), np.sin(a)])


def escape_edge(n=90):
    """Where the critical light (neither kept nor free, winding onto 3M) has got to, for every moment of sending from 2M to the first flash. Both sides."""
    ts = BEAT + (BEATS - 1) * BEAT * np.linspace(0, 1, n)[1:] ** 2; up = []
    for t in ts:
        r0 = radius(t); x, a, ac = front(r0, t, n=3); up.append(x[np.argmin(abs(a - ac))])
    up = np.vstack([[2.0, 0.0], up]); d = np.r_[0, np.cumsum(np.hypot(*np.diff(up, axis=0).T))]
    from scipy.interpolate import CubicSpline
    up = CubicSpline(d, up)(np.linspace(0, d[-1], 800))
    return [place(up), place(up * [1, -1])]


def check():
    """Outward ray on the axis against the closed form T = r + 2 sqrt(2r) + 4 ln|sqrt(r/2) - 1|, and the horizon flash staying at 2M."""
    F = lambda r: r + 2 * np.sqrt(2 * r) + 4 * np.log(abs(np.sqrt(r / 2) - 1)); worst = 0
    for r0 in (5.0, 3.2, 2.5, 1.5):
        t = 0.8 * age(r0); x, a, _ = front(r0, t, n=41); end = x[np.argmin(abs(a)), 0]; worst = max(worst, abs(F(end) - F(r0) - t))
    x, a, _ = front(2.0, BEAT, n=41); return worst, x[np.argmin(abs(a)), 0]


def disc(c, r): return [circle(c, x) for x in np.arange(r, 0.3, -PITCH)]


def clip(q, keep, step=0.1):
    """Parts of q where keep is True, ends bisected onto the exact edge."""
    p = densify(np.asarray(q, float), step); k = keep(p); out = []
    def edge(a, b):
        for _ in range(24):
            m = (a + b) / 2
            if keep(m[None])[0]: a = m
            else: b = m
        return a
    for i, j in runs(k):
        s = p[i:j]
        if i > 0: s = np.vstack([edge(p[i], p[i - 1]), s])
        if j < len(p): s = np.vstack([s, edge(p[j - 1], p[j])])
        if len(s) > 1: out.append(s)
    return out


def word(x, y, h):
    """F A L L, single pen line, right edge at x."""
    w, gap = 0.62 * h, 1.05 * h; F = [[(0, 0), (0, 1)], [(0, 1), (1, 1)], [(0, .52), (.8, .52)]]; A = [[(0, 0), (.5, 1)], [(.5, 1), (1, 0)], [(.17, .34), (.83, .34)]]; L = [[(0, 1), (0, 0)], [(0, 0), (1, 0)]]
    x0 = x - 4 * w - 3 * gap
    return [np.array(p, float) * [w, h] + [x0 + k * (w + gap), y] for k, g in enumerate((F, A, L, L)) for p in g]


def piece():
    red, blue, black = [], [], []
    beads = [C + S * radius(k * BEAT) * U for k in range(1, 8)]
    off_body = lambda p: np.hypot(*(p - C).T) >= BODY
    clear = lambda p: off_body(p) & np.all([np.hypot(*(p - b).T) >= BEAD for b in beads], axis=0)
    shell = None
    ages = [k * BEAT / PER for k in range(BEATS * PER, PER, -1)] + [k * BEAT / INSIDE for k in range(INSIDE, 0, -1)]
    for t in ages:
        r0 = radius(t); x, a, ac = front(r0, t)
        if shell is None: shell = place(x[np.isfinite(x).all(1)])
        for m, pen in ((a <= -ac, red), (np.abs(a) <= ac, blue if ac else []), (a >= ac, red)):
            for q in split(x, m): pen += clip(place(q), clear)
    for k in (4, 3, 2):
        for j in range(1, LAMP):
            t = k * BEAT - j / LAMP * BEAT / PER; r0 = radius(t); x, a, ac = front(r0, t)
            for q in split(x, np.abs(a) <= ac): blue += clip(place(q), clear)
    shell = MPath(np.vstack([C, shell, C])); inside = lambda p: shell.contains_points(p)
    free = lambda p: ~inside(p) & off_body(p)
    for r in np.arange(2 * S - PITCH, BODY + 0.4, -PITCH): black += clip(circle(C, r), free)
    black += clip(circle(C, 2 * S), clear)                       # the horizon, unbroken through the light
    black += clip(circle(C, 3 * S), free)                        # the photon sphere, behind the light
    for q in escape_edge(): black += clip(q, clear)              # the edge of escape: blue ends and red begins on this line
    b = C + 8 * S * U
    black += disc(C, BODY) + disc(b, BODY)
    for c in beads: black += [circle(c, x) for x in (BEAD, BEAD - 0.55, BEAD - 1.1)]
    black += clip(np.array([b - BODY * U, C + BODY * U]), lambda p: np.all([np.hypot(*(p - c).T) >= BEAD for c in beads], axis=0))
    black += word(FW, 0.0, 4.3)
    return {"layers": [("light the hole keeps", RED, red), ("light that gets away", BLUE, blue), ("hole and body", BLACK, black)], "bounds": (0, 0, FW, FH)}

