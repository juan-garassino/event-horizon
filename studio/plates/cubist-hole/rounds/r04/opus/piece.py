"""ALL SIDES AT ONCE, round 4. One dark eye, its disk seen from above and from below at once, in one continuous field.

The disk lies in a plane. Rule that plane with orbits r = const, or with straight chords, and look at it from far away, each
time from another side (inclination, roll, above or below). For every point of the sheet the exact light path gives where that
line of sight lands on the plane, so each view is one smooth number over the whole sheet: how many lines lie between the
horizon and that point. The views are joined with max and min, eased over a few lines, so there is one continuous function and
its level lines are the drawing: a line comes in along one view, turns where two views agree, and goes on in the next.

  above  76 deg, from above  orbits  the dark dome, the far side arching over it, the near side crossing in front
  below  50 deg, from below  orbits  the horizon again under that band, and the underside of the disk hanging below
  far    76 deg, from above  chords  the dark plane at left: straight rulings of the plane beyond the hole, bowed round it
  blade  72 deg, from below  orbits  the lighter plane at upper right, crossing the arch
  quiet  30 deg, from above  chords  the open plane at lower left, nearly face-on

Inside the image of the horizon a line of sight never reaches the plane; there the count goes on as circles of latitude on the
horizon (r = 2 at its equator, 2 - pi at its pole). World unit = 1 mm (267 x 180, y up)."""
from functools import lru_cache
import numpy as np
import contourpy
from scipy.interpolate import PchipInterpolator, RectBivariateSpline
from scipy.ndimage import gaussian_filter
from lens import *
from field import *

OCHRE, INDIGO = "#c07a1e", "#1f4a86"
W0, H0, CELL = 267.0, 180.0, 0.15                                   # sheet and tracing grid, mm
EYE, S = (163.0, 105.8), 7.2                                       # the hole on the sheet (mm), mm per M

# gap between neighbouring orbits (M) against 2 - 2 x latitude on the horizon (below 2) and r outside it (above 2)
ABOVE = ((-1.14, .165), (-.4, .18), (1.9, .188), (2, .9), (2.8, .42), (5, .32), (6.5, .28), (12, .28), (20, .32), (40, .40))
BELOW = ((-1.14, .22), (0, .185), (1, .16), (1.9, .148), (2, .95), (4.5, .62), (6, .38), (9, .28), (16, .27), (24, .26), (40, .18))
BLADE = ((2, .12), (8, .2), (15, .42), (23, .48), (32, .6), (60, .8))
QUIET, FAR = ((-99, .6), (99, .6)), ((0, .05), (6, .1), (9, .28), (40, .28), (90, .46))
# view: (ruling, inclination, roll, seen from below, bearing of the chords, gaps, one value and its line number); degrees, M.
# BLADE and FAR start with narrow gaps: their count falls away fast towards the hole, so these planes never reach into the eye
VIEWS = dict(above=("orbit", 76, 14, False, 0, ABOVE, 2, 0), below=("orbit", 50, -23, True, 0, BELOW, 2, 33.35),
             quiet=("chord", 30, 0, False, 75, QUIET, 0, 113), far=("chord", 76, 54.4, False, 90, FAR, 12, 23),
             blade=("orbit", 72, -58, True, 0, BLADE, 16.2, 4))
JOIN = (("min", "below", .5), ("min", "quiet", 2.0), ("max", "far", 1.8), ("max", "blade", .8))   # starting from "above"; ease in lines
HALF = (15, .82, 1.12)                                             # half-way latitudes: how many; spacing (mm) at which one has joined its neighbour, and is free
PENS = ((0, "k"), (17, "o"), (50, "k"), (82, "b"), (102, "o"), (999, "k"))   # line number up to which each pen draws


@lru_cache(None)
def light(nb=1400, na=1601, bmax=90.0):
    """u = 1/r on the light path that reaches a far camera with impact parameter b, after turning through the angle psi:
    u'' = 3u^2 - u, u(0) = 0, u'(0) = 1/b (Runge-Kutta). Also the angle at which it crosses the horizon, u = 1/2. (r03)"""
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
    latitude on the horizon (0 when it lands on the plane). (r03)"""
    u_of, s, cross = light(); t, i = np.radians(roll), np.radians(incl)
    x, y = X * np.cos(t) + Y * np.sin(t), (-X * np.sin(t) + Y * np.cos(t)) * (-1 if below else 1)
    b = np.maximum(np.hypot(x, y), .021); ex, ey = x / b, y / b; lb = np.log(b)
    psi = np.mod(np.arctan2(-np.cos(i), ey * np.sin(i)), np.pi)          # the turn after which the path meets the plane
    u = u_of.ev(lb, psi); hor = u >= .5; a = np.where(hor, np.minimum(np.interp(lb, s, cross), psi), psi)
    r = np.where(hor, 2., 1 / np.clip(u, 1e-4, .5)); lat = np.arcsin(np.clip(np.cos(a) * np.cos(i) + np.sin(a) * ey * np.sin(i), 0, 1))
    return r * np.sin(a) * ex, r * (np.sin(a) * ey * np.cos(i) - np.cos(a) * np.sin(i)), r, np.where(hor, lat, 0)


def count(gaps, start):
    """Number of rulings between ``start`` and the value G (r or 2 - 2 x latitude for orbits, distance for chords), for the given gaps."""
    x, y = np.array(gaps, float).T; G = np.linspace(-400, 400, 200001); g = PchipInterpolator(x, y)(np.clip(G, x[0], x[-1]))
    n = np.r_[0, np.cumsum((G[1] - G[0]) * 2 / (g[1:] + g[:-1]))]; n -= np.interp(start, G, n); return lambda F: np.interp(F, G, n)


def view(v, X, Y):
    """Line number of one view at every point of the sheet."""
    x, y, r, lat = land(X, Y, *v[1:4]); p = np.radians(v[4])
    return v[7] + count(*v[5:7])(r - 2 * lat if v[0] == "orbit" else x * np.cos(p) + y * np.sin(p))


def meet(a, b, ease, sign):
    """The smaller (sign 1) or larger (sign -1) of two views, with the edge between them rounded over about ``ease`` lines."""
    m = np.minimum(sign * a, sign * b); return sign * (m - ease * np.log(np.exp((m - sign * a) / ease) + np.exp((m - sign * b) / ease)))


def sheet(cell=CELL):
    X, Y = grid((1e-4, 1e-4, W0 - 1e-4, H0 - 1e-4), int(W0 / cell)); x, y = (X - EYE[0]) / S, (Y - EYE[1]) / S
    N = view(VIEWS["above"], x, y)
    for how, name, ease in JOIN: N = meet(N, view(VIEWS[name], x, y), ease, 1 if how == "min" else -1)
    return X, Y, N


def halves(X, Y, N):
    """On the dome the latitudes near the rim open towards us. Where two of them stand well apart a third runs half-way between;
    as the gap narrows it leans over until it lies on its outer neighbour, and ends there, tangent to it."""
    gap = gaussian_filter(1 / np.maximum(np.hypot(*np.gradient(N, X[0, 1] - X[0, 0])), 1e-3), 2)
    s = np.clip((HALF[2] - gap) / (HALF[2] - HALF[1]), 0, 1); lean = .5 * s * s * (3 - 2 * s)
    gen = contourpy.contour_generator(X, Y, np.ma.masked_where((N > -.05) | (lean > .497), N - lean))
    return [q for k in range(-HALF[0], 0) for q in gen.lines(k) if np.hypot(*np.diff(q, axis=0).T).sum() > 8]


def corners(q, tol=.008, longest=.5):
    """The same line with few points: every bend is kept, no chord is longer than 0.5 mm. (r03)"""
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
    """The renderer walks a line in 0.25 mm steps and keeps every second point, which would blunt the bends. Between two of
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


def piece():
    X, Y, N = sheet(); gen = contourpy.contour_generator(X, Y, N); ink = {"k": [], "o": [], "b": []}
    level = lambda k: [q for q in gen.lines(k + .5) if np.hypot(*np.diff(q, axis=0).T).sum() > 3]
    for k in range(0, int(np.ceil(N.max()))): ink[next(p for top, p in PENS if k < top)] += [corners(q) for q in level(k)]
    for k in range(int(np.floor(N.min())), 0): ink["k"] += [corners(q) for q in level(k)]
    ink["k"] += [corners(q) for q in halves(X, Y, N)]
    return {"layers": [(name, colour, [through(q) for q in chain(ink[p])]) for name, colour, p in
                       (("ochre", OCHRE, "o"), ("indigo", INDIGO, "b"), ("horizon and black", BLACK, "k"))], "bounds": (0.0, 0.0, W0, H0)}
