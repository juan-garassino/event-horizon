"""SWISS TIME, round 4: one red figure (horizon, start line, bent clock hand) among black hour blocks.

World units are millimetres on the 267 x 180 sheet, origin bottom left. 1M = 12 mm, so 6M + 9M fills the height.
A clock at rest at radius r turns 360 sqrt(1 - 2M/r) degrees while a far clock makes one full turn, so all the clocks
together stand on the curve r = 2M / (1 - (phi/360)^2): it leaves the horizon and flattens, far out, 2 pi M under the start line.
No shape is trimmed. Each one is a closed region, and its lines are the level curves of the distance to its own edge.
"""
import numpy as np
from contourpy import contour_generator
from scipy.spatial import cKDTree
from lens import *
from forms import *

WW, HH = 267.0, 180.0
M = 12.0
C = np.array([WW - 9 * M, 9 * M])       # 9M touches the right and bottom edges, 6M touches the top edge
GAP = 1.3                               # every white joint on the sheet
ARM = 7 * 2 * M / 47.5                              # width of the start line and of the hand
RED_PITCH = 2 * M / 47.5
FAR = 0.5                               # pitch of a clock far away; it opens as 1/sqrt(1 - 2M/r) towards the hole, like its light
BANDS = [(2.25, 2.88), (3.12, 4.0), (4.5, 6.0), (7.0, 9.0), (11.0, C[0] / M)]   # inner, outer radius in M
TAU = 2 * np.pi

rate = lambda r: np.sqrt(np.clip(1 - 2 * M / np.maximum(r, 1e-9), 0, None))
polar = lambda r, phi: np.column_stack([C[0] - r * np.cos(phi), C[1] + r * np.sin(phi)])   # phi clockwise from 9 o'clock



class Edge:
    """Exact distance to a dense polyline: nearest vertex, then its two neighbouring segments."""
    def __init__(self, *lines):
        L = [densify(l, 0.15) for l in lines]
        self.p = np.vstack(L); self.t = cKDTree(self.p)
        self.a = np.vstack([np.r_[l[:1], l[:-1]] for l in L]); self.b = np.vstack([np.r_[l[1:], l[-1:]] for l in L])

    def __call__(self, X, Y):
        q = np.column_stack([X.ravel(), Y.ravel()]); i = self.t.query(q, eps=0)[1]; best = np.full(len(q), 1e9)
        for a in (self.a[i], self.b[i]):
            e = a - self.p[i]; w = q - self.p[i]; n = np.maximum((e * e).sum(1), 1e-12)
            t = np.clip((e * w).sum(1) / n, 0, 1)[:, None]; best = np.minimum(best, np.hypot(*(w - t * e).T))
        return best.reshape(X.shape)


_phi = np.r_[np.linspace(0, 0.9, 6000), 0.9 + 0.06 * np.linspace(0, 1, 6000)[1:]] * TAU
CURVE = polar(2 * M / (1 - (_phi / TAU) ** 2), _phi)      # exact: where every clock has got to
CURVE = Edge(CURVE[CURVE[:, 0] > -60])


def field(x0, y0, x1, y1, h):
    xs, ys = np.arange(x0, x1 + h, h), np.arange(y0, y1 + h, h)
    X, Y = np.meshgrid(xs, ys); dx, dy = X - C[0], Y - C[1]
    return xs, ys, X, Y, np.hypot(dx, dy), np.mod(np.arctan2(dy, -dx), TAU)


def to_curve(X, Y, R, P):
    """Signed distance to the curve of clocks, positive on the side of the time that has passed."""
    d = CURVE(X, Y)
    return np.where(P < TAU * rate(R), d, -d)


def sharp(c):
    """Give a closed level curve its true corners back (the grid bevels them) and make each side a whole number of
    0.5 mm steps, the step finish() samples at, by a pen move of under 0.25 mm back along the same line."""
    st = 0.05; q = densify(c, st)[:-1]; n = len(q); w = 8
    a, b = q - np.roll(q, w, 0), np.roll(q, -w, 0) - q
    t = np.abs(np.arctan2(a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0], (a * b).sum(1)))
    ids = []
    for i in np.argsort(-t):
        if t[i] < 0.35: break
        if all(min(abs(i - j), n - abs(i - j)) > 16 for j in ids): ids.append(i)
    if not ids or length([c]) < 8:                # smooth loop: scatter the pen-down points
        k = int(length([c]) * 7.3) % n; q = np.roll(q, k, 0); return np.vstack([q, q[:1]])
    ids.sort(); g = lambda i: q[i % n]; tips = []
    for i in ids:
        p, u, r, v = g(i - 4), g(i - 4) - g(i - 9), g(i + 4), g(i + 4) - g(i + 9)
        den = u[0] * v[1] - u[1] * v[0]
        x = p + u * ((r - p)[0] * v[1] - (r - p)[1] * v[0]) / den if abs(den) > 1e-9 else g(i)
        tips.append(x if np.hypot(*(x - g(i))) < 0.6 else g(i))
    out = [tips[0][None]]
    for k, i in enumerate(ids):
        j = ids[(k + 1) % len(ids)] + (n if k == len(ids) - 1 else 0)
        side = np.vstack([tips[k], [g(m) for m in range(i + 4, j - 3)], tips[(k + 1) % len(ids)]])
        extra = (-length([side]) % 0.5) / 2; m = len(side) // 2; u = side[m] - side[m - 1]
        spur = side[m] - u / max(np.hypot(*u), 1e-9) * extra
        out.append(np.vstack([side[1:m + 1], spur, side[m:]]))
    return np.vstack(out)


def loops(xs, ys, D, pitch, thin=1.6):
    """Closed curves at depth 0, pitch, 2 pitch ... inside the edge D = 0. The pitch is eased so the core closes evenly."""
    top = D.max()
    if top < thin: return []
    n = max(int(round(top / pitch - 0.5)), 1); p = top / (n + 0.5)
    gen = contour_generator(xs, ys, D); out = []
    for k in range(n + 1):
        out += [sharp(c) for c in gen.lines(max(k * p, 1e-4)) if len(c) > 12 and length([c]) > 3]
    return out


def edge(X, Y):
    return np.minimum(np.minimum(X, WW - X), np.minimum(Y, HH - Y)) - 0.02


def block(r0, r1, i, pitch, h=0.09):
    """One hour of one clock: bounded by its two radii, its two hour lines, the curve of clocks and the sheet."""
    a, b = i * np.pi / 6, (i + 1) * np.pi / 6
    q = np.vstack([polar(r, np.linspace(a, b, 60)) for r in (r0, r1)])
    lo, hi = np.maximum(q.min(0) - 1, -1), np.minimum(q.max(0) + 1, [WW + 1, HH + 1])
    if (hi <= lo).any(): return []
    xs, ys, X, Y, R, P = field(*lo, *hi, h)
    ga = GAP if i == 0 else GAP / 2
    da = R * np.sin(np.clip(np.angle(np.exp(1j * (P - a))), -1.5, 1.5)) - ga
    db = R * np.sin(np.clip(np.angle(np.exp(1j * (b - P))), -1.5, 1.5)) - GAP / 2
    D = np.minimum.reduce([R - r0, r1 - R, da, db, edge(X, Y)])
    if D.max() < 1.6 or (D.max() < 3 and (edge(X, Y)[D > 0] < 0.2).any()): return []      # no crumbs, above all none made by the sheet edge
    if (np.where(D > 0, P - TAU * rate(R), -9) > -0.5).any(): D = np.minimum(D, to_curve(X, Y, R, P) - GAP)
    return loops(xs, ys, D, pitch)


def red_figure(h=0.1):
    """Horizon disc, start line and hand as ONE shape, filled by insets of its common outline."""
    xs, ys, X, Y, R, P = field(-1, C[1] - 80, C[0] + 2.9 * M, C[1] + 2.2 * M, h)
    disc = 2 * M - R                       # insets of the three parts share one depth, so ring k of the disc runs on as line k of an arm
    line = np.minimum.reduce([C[1] - Y, Y - (C[1] - ARM), C[0] - X])
    s = to_curve(X, Y, R, P)
    hand = np.where((P < 0.2) | ((R < 3 * M) & (P > 4.2)), -1, np.minimum(-s, s + ARM))       # the outer edge is the exact curve
    F = np.minimum(np.maximum.reduce([disc, line, hand]), X - 0.02)
    gen = contour_generator(xs, ys, F); out = []
    for k in range(int(2 * M / RED_PITCH) + 1):
        out += [sharp(c) for c in gen.lines(max(k * RED_PITCH, 1e-4)) if length([c]) > 1]
    return out


def piece():
    black = []
    for r0, r1 in BANDS:
        mid = (r0 + r1) / 2; pitch = FAR / np.sqrt(1 - 2 / mid)
        for i in range(12): black += block(r0 * M, r1 * M, i, pitch)
        print(f"band {r0:.2f}-{r1:.2f}M pitch {pitch:.2f} turn {360*np.sqrt(1-2/r0):.0f}-{360*np.sqrt(1-2/r1):.0f} deg")
    return {"layers": [("clocks", BLACK, black), ("horizon, start, hand", RED, red_figure())], "bounds": (0, 0, WW, HH)}
