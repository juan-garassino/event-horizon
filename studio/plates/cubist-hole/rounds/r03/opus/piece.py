"""ALL SIDES AT ONCE, round 3. One line family over the whole sheet; the planes are where the lines turn.

The hole's equatorial plane (the disk's plane) is ruled twice: with orbits r = const and with straight, evenly spaced chords.
TREE lists some ways of looking at those rulings from far away, each from its own side (inclination, roll, above or below).
For every point of the sheet the exact light path gives where that line of sight lands on the plane, so each view is a smooth
number over the whole sheet. They are combined with max and min only. The result is continuous, and it is always exactly ONE
of the views; the joints between planes are the places where two views give the same number. A line of the drawing is one level
of that function: it follows one view up to a joint and goes on in the next view without lifting the pen.

Inside the image of the horizon a line of sight never reaches the plane; there the orbit ruling goes on as circles of latitude
on the horizon, counted by the distance along it (r = 2 at its equator, 2 - pi at its pole). World unit = 1 mm (267 x 180, y up)."""
from functools import lru_cache
import numpy as np
import contourpy
from scipy.interpolate import PchipInterpolator, RectBivariateSpline
from lens import *
from field import *

OCHRE, INDIGO = "#c07a1e", "#1f4a86"
W0, H0 = 267.0, 180.0
EYE, S = (165.0, 106.0), 6.4                                   # the hole on the sheet (mm), mm per M
CELL = 0.15                                                     # mm, grid on which the level lines are traced

# view: ("orbit", inclination, roll, below, shift) or ("chord", inclination, roll, below, bearing, shift); degrees and M
# two views never show, (.. 300, 15.0) and (.. 32, 12.0): they are guards that keep their partner in the max out of the eye
TREE = ("max",
        ("min",
         ("max", ("orbit", 28, -17, False, 0),                  # the eye: the disk nearly face-on
                 ("orbit", 67, -34, False, -6.8)),              # the same disk nearly edge-on, from above
         ("max", ("chord", 68, -60, True, 112, 5.6), ("chord", 12, 0, True, 62, 8.41), ("chord", 12, 0, True, 300, 15.0)),
         ("max", ("chord", 8, 63, True, 214, 21.0), ("chord", 33, 33, False, 317, 4.9)),
         ("max", ("chord", 37, 10, True, 119, 23.86), ("chord", 34, 39, False, 32, 12.0))),
        ("orbit", 67, 46, True, -10.8),                         # the same disk nearly edge-on, from below
        ("chord", 60, 65, False, 270, -10.9))                   # the counterweight at lower right
# gap between neighbouring lines (M) against line value (M): narrow at the horizon's pole, opening steadily outwards
GAPS = ((-1.14, .082), (.5, .098), (1.9, .113), (3, .097), (4, .111), (5, .157), (6, .207), (8, .226), (16, .27), (26, .34), (40, .42))
PENS, BANDS, FIRST = "okbk", (14, 16, 14, 16), 6.0              # whole bundles of lines change pen, counted outwards from FIRST


@lru_cache(None)
def light(nb=1400, na=1601, bmax=90.0):
    """u = 1/r on the light path that reaches a far camera with impact parameter b, after turning through the angle psi:
    u'' = 3u^2 - u, u(0) = 0, u'(0) = 1/b (Runge-Kutta). Also the angle at which it crosses the horizon, u = 1/2."""
    s, psi = np.linspace(np.log(.02), np.log(bmax), nb), np.linspace(0, np.pi, na); h = psi[1] / 2
    u, v = np.zeros(nb), np.exp(-s); rows = [u]; f = lambda u, v: (v, 3 * u * u - u)
    for _ in range(2 * (na - 1)):
        a = f(u, v); b = f(u + h / 2 * a[0], v + h / 2 * a[1]); c = f(u + h / 2 * b[0], v + h / 2 * b[1]); d = f(u + h * c[0], v + h * c[1])
        u, v = u + h / 6 * (a[0] + 2 * b[0] + 2 * c[0] + d[0]), v + h / 6 * (a[1] + 2 * b[1] + 2 * c[1] + d[1])
        inside = u > .9; u, v = np.where(inside, .9, u), np.where(inside, 0, v); rows.append(u)          # not needed deeper than that
    U = np.array(rows[::2]).T; top = U.argmax(1)
    cross = np.array([np.interp(.5, r[:k + 1], psi[:k + 1]) if r[k] > .5 else np.pi for r, k in zip(U, top)])
    return RectBivariateSpline(s, psi, U, kx=1, ky=3, s=0), s, cross


def land(X, Y, incl, roll, below):
    """Where the line of sight through (X, Y) on the sheet (M, hole at 0) first lands: x, y on the disk plane, r, and the
    latitude on the horizon (0 when it lands on the plane)."""
    u_of, s, cross = light(); t, i = np.radians(roll), np.radians(incl)
    x, y = X * np.cos(t) + Y * np.sin(t), (-X * np.sin(t) + Y * np.cos(t)) * (-1 if below else 1)
    b = np.maximum(np.hypot(x, y), .021); ex, ey = x / b, y / b; lb = np.log(b)
    psi = np.mod(np.arctan2(-np.cos(i), ey * np.sin(i)), np.pi)          # the turn after which the path meets the plane
    u = u_of.ev(lb, psi); hor = u >= .5; a = np.where(hor, np.minimum(np.interp(lb, s, cross), psi), psi)
    r = np.where(hor, 2., 1 / np.clip(u, 1e-4, .5)); lat = np.arcsin(np.clip(np.cos(a) * np.cos(i) + np.sin(a) * ey * np.sin(i), 0, 1))
    return r * np.sin(a) * ex, r * (np.sin(a) * ey * np.cos(i) - np.cos(a) * np.sin(i)), r, np.where(hor, lat, 0)


def value(node, X, Y):
    """The one function of the sheet: a view, or the largest / smallest of several."""
    if node[0] in ("max", "min"):
        return (np.maximum if node[0] == "max" else np.minimum).reduce([value(n, X, Y) for n in node[1:]])
    x, y, r, lat = land(X, Y, *node[1:4])
    if node[0] == "orbit": return r - 2 * lat + node[4]
    p = np.radians(node[4]); return x * np.cos(p) + y * np.sin(p) + node[5]


def number(F):
    """Line number at value F, for the gaps in GAPS."""
    x, y = np.array(GAPS).T; G = np.linspace(-60, 160, 44001); g = PchipInterpolator(x, y)(np.clip(G, x[0], x[-1]))
    n = np.r_[0, np.cumsum((G[1] - G[0]) * 2 / (g[1:] + g[:-1]))]; return np.interp(F, G, n - np.interp(2 - np.pi, G, n))


def corners(q, tol=.012, longest=.5):
    """The same line with few points: every corner is kept, no chord is longer than 0.5 mm."""
    keep = np.zeros(len(q), bool); keep[[0, -1]] = True; todo = [(0, len(q) - 1)]
    if np.hypot(*(q[0] - q[-1])) < 1e-9: k = int(np.hypot(*(q - q[0]).T).argmax()); keep[k] = True; todo = [(0, k), (k, len(q) - 1)]
    while todo:
        a, b = todo.pop()
        if b - a < 2: continue
        d = q[b] - q[a]; m = q[a + 1:b] - q[a]; L = np.hypot(*d); e = np.abs(m[:, 0] * d[1] - m[:, 1] * d[0]) / L if L > 1e-9 else np.hypot(*m.T)
        k = int(e.argmax())
        if e[k] > tol: k += a + 1; keep[k] = True; todo += [(a, k), (k, b)]
    v = q[keep]; out = [v[:1]]
    for a, b in zip(v[:-1], v[1:]):
        n = max(int(np.ceil(np.hypot(*(b - a)) / longest)), 1); out.append(a + (b - a) * (np.arange(1, n + 1) / n)[:, None])
    return np.vstack(out)


def through(v):
    """The renderer walks a line in 0.25 mm steps and keeps every second point, which would blunt the corners. Between two of
    our points the path makes a detour to a point 0.25 mm from both; that is the point it drops (after lensed-sky r12)."""
    p, q = v[:-1], v[1:]; d = q - p; c = np.maximum(np.hypot(*d.T), 1e-9); n = np.column_stack([-d[:, 1], d[:, 0]]) / c[:, None]
    n *= np.sqrt(np.maximum(.0625 - c * c / 4, 0))[:, None]; m = (p + q) / 2; room = lambda z: np.minimum(z, [W0, H0] - z).min(1)
    out = np.empty((2 * len(v) - 1, 2)); out[::2] = v; out[1::2] = np.where((room(m + n) >= room(m - n))[:, None], m + n, m - n); return out


def chain(lines):
    """Short pen lifts: always the nearest next line, turned round if its far end is nearer."""
    lines = list(lines); out = [lines.pop(0)] if lines else []
    while lines:
        e = out[-1][-1]; d = [min(np.hypot(*(c[0] - e)), np.hypot(*(c[-1] - e))) for c in lines]; c = lines.pop(int(np.argmin(d)))
        out.append(c if np.hypot(*(c[0] - e)) <= np.hypot(*(c[-1] - e)) else c[::-1])
    return out


def sheet(cell=CELL):
    X, Y = grid((1e-4, 1e-4, W0 - 1e-4, H0 - 1e-4), int(W0 / cell)); return X, Y, value(TREE, (X - EYE[0]) / S, (Y - EYE[1]) / S)


def piece():
    X, Y, F = sheet(); N = number(F); gen = contourpy.contour_generator(X, Y, N); first = int(np.ceil(number(np.array(FIRST)))); edge = np.cumsum(BANDS)
    ink = {"k": [], "o": [], "b": []}
    for k in range(int(np.ceil(N.min())), int(N.max()) + 1):
        pen = "k" if k < first else PENS[int(np.searchsorted(edge, (k - first) % edge[-1], side="right"))]
        ink[pen] += [corners(q) for q in gen.lines(k + .5) if np.hypot(*np.diff(q, axis=0).T).sum() > 3]
    return {"layers": [(name, colour, [through(q) for q in chain(ink[p])]) for name, colour, p in
                       (("ochre bundles", OCHRE, "o"), ("indigo bundles", INDIGO, "b"), ("hole and black bundles", BLACK, "k"))], "bounds": (0.0, 0.0, W0, H0)}
