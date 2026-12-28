"""BAUHAUS FALL r06. r05 plus the tide. The falling body is a ball of free dust drawn to scale at 8, 4.5 and 2M: round, then an egg,
then a needle whose near end reaches r = 0 at the moment its middle crosses the horizon. At each of the three it sends one flash.
World unit = 1 mm on the drawing area (267 x 180, origin bottom left). Painleve-Gullstrand, M = 1: space is flat and flows inward at
v = sqrt(2/r); light moves at 1 through it. Rays are integrated from H = |p| - v(r) p.rhat (exact null geodesics).
At r = n^2/2 (n = 4, 3, 2) the body falls at 2/n = 1/2, 2/3 and 1 times the speed of light."""
import numpy as np
from lens import *
from forms import *

FW, FH = 267.0, 180.0
S = 21.9                                   # mm per M
C = np.array([FW - 2 * S, 2 * S])          # the hole: its rim touches the right and the bottom margin
TILT = np.radians(153.0)                   # direction the body falls from
U = np.array([np.cos(TILT), np.sin(TILT)])
FAR, MID = 8.0, 4.5                        # where the first two flashes are sent; the third is sent at 2M
A = FAR - (FAR ** 1.5 - 2 ** 1.5) ** (2 / 3) # radius of the ball at 8M: when its middle crosses 2M its near end reaches r = 0
SHELLS = 28                                # shells of matter in the ball; the squeeze is 1/2 at 4M and 1/4 at 2M, so 10 and 5 are drawn there
OPEN = 26                                  # fronts of the first flash; each waits a fixed share longer than the one before, the last is on the horizon
STEP = {FAR: 1 / 12.5, MID: 1 / 12, 2.0: 1 / 10.5}   # M of light travel between neighbouring wavefronts (for FAR the first wait)
PITCH = 0.55
GAP = 0.15                                 # paper between the hole's rings and the last wavefront, mm


def place(q): return C + S * (q @ np.array([U, [-U[1], U[0]]]))


def critical(r0):
    """Launch angle (from outward, falling frame) of the ray that winds onto the photon sphere: smaller angles escape."""
    if r0 <= 2 + 1e-9: return 0.0
    q = BC * np.sqrt(2 / r0)                # b = 3 sqrt3: r0 sin a + q cos a = 3 sqrt3
    return np.arctan2(r0, q) + np.sign(r0 - 3) * np.arccos(min(BC / np.hypot(r0, q), 1.0))


def fronts(r0, times, n=1440, dt=0.004):
    """Wavefronts of one flash sent at r0, at the given (increasing) times. Yields (points, launch angles, critical angle)."""
    ac = critical(r0); a = np.unique(np.r_[np.linspace(-np.pi, np.pi, n + 1), ac, -ac])
    x = np.column_stack([np.full(len(a), float(r0)), 0 * a]); p = np.column_stack([np.cos(a), np.sin(a)]); now = 0.0; out = []
    def f(x, p):
        r = np.maximum(np.hypot(*x.T), 1e-6)[:, None]; h = x / r; v = np.sqrt(2 / r); pr = (p * h).sum(1, keepdims=True)
        return p / np.hypot(*p.T)[:, None] - v * h, v / r * (p - 1.5 * pr * h)
    for t in times:
        m = max(int(np.ceil((t - now) / dt)), 1); h = (t - now) / m; now = t
        for _ in range(m):
            k1 = f(x, p); k2 = f(x + h / 2 * k1[0], p + h / 2 * k1[1]); k3 = f(x + h / 2 * k2[0], p + h / 2 * k2[1]); k4 = f(x + h * k3[0], p + h * k3[1])
            x = x + h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]); p = p + h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        out.append((x, a, ac))
    return out


def travel(r1, r2, sign, n=20001):
    """Time for light on the axis from r1 to r2; sign = -1 inward, +1 outward (dr/dT = sign - v). u = sqrt(r) keeps it regular at 0."""
    u = np.linspace(np.sqrt(r1), np.sqrt(r2), n); f = 2 * u ** 2 / (sign * u - np.sqrt(2))
    return float(np.sum((f[1:] + f[:-1]) / 2 * np.diff(u)))


def circle(c, r, n=None):
    a = np.linspace(0, 2 * np.pi, n or max(int(2 * np.pi * r / 0.2), 40)) + TILT
    return np.asarray(c) + r * np.column_stack([np.cos(a), np.sin(a)])


def body(r, s=1.0, n=1441):
    """Shell s (0..1) of a ball of free dust, round at 8M, when its middle is at r. Every grain falls from rest at infinity,
    straight at r = 0, so r^(3/2) drops by the same amount for all of them and their bearings never change. Exact."""
    a = np.linspace(0, 2 * np.pi, n); q = np.column_stack([FAR + s * A * np.cos(a), s * A * np.sin(a)]); r0 = np.hypot(*q.T)
    return q / r0[:, None] * np.maximum(r0 ** 1.5 - FAR ** 1.5 + r ** 1.5, 0)[:, None] ** (2 / 3)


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
    return [np.array(p, float) * [w, h] + [x + k * (w + gap), y] for k, g in enumerate((F, A, L, L)) for p in g]


def piece():
    red, blue, black = [], [], []
    stations = ((FAR, SHELLS), (MID, round(SHELLS * MID / FAR)), (2.0, SHELLS // 4))
    outlines = [MPath(place(body(r))) for r, _ in stations]
    clear = lambda p: ~np.any([o.contains_points(p) for o in outlines], axis=0)
    def draw(front, keep):
        x, a, ac = front
        for m, pen in ((a <= -ac, red), (np.abs(a) <= ac, blue if ac else []), (a >= ac, red)):
            for q in split(x, m): pen += clip(place(q), keep)
    # the moments at which each flash touches the next form
    t_far, t_mid, t_in = travel(FAR, 2, -1), travel(MID, 2, -1), travel(2, 0, -1) - 0.02
    even = lambda t, d: t * np.arange(1, round(t / d) + 1) / round(t / d)
    mid = fronts(MID, even(t_mid, STEP[MID]))
    lo, hi = 1.0001, 2.0                                       # growth of the wait, so that OPEN waits starting at STEP[FAR] add up to t_far
    for _ in range(60):
        g = (lo + hi) / 2; lo, hi = (g, hi) if STEP[FAR] * (g ** OPEN - 1) / (g - 1) < t_far else (lo, g)
    far = fronts(FAR, STEP[FAR] * (g ** np.arange(1, OPEN + 1) - 1) / (g - 1))
    last = fronts(2.0, even(t_in, STEP[2.0]))
    disc2 = MPath(place(mid[-1][0])); print("wait grows by", g, "first, last", STEP[FAR], STEP[FAR] * g ** (OPEN - 1), "t_far", t_far)
    for fr in far: draw(fr, lambda p: clear(p) & ~disc2.contains_points(p))      # the second flash lies in front of the first
    for fr in mid + last: draw(fr, clear)
    print("body spans (M)", [(r, body(r)[:, 0].min().round(3), body(r)[:, 0].max().round(3), body(r)[:, 1].max().round(3)) for r, _ in stations])
    # the hole: rings round r = 0, closing up inward; the trapped light lies in front and its last wavefront is the edge
    edge = densify(place(last[-1][0]), 0.05); lobe, near = MPath(edge), cKDTree(edge)
    free = lambda p: clear(p) & ~lobe.contains_points(p) & (near.query(p)[0] >= GAP)
    r = 2 * S
    while r > 0.8: black += clip(circle(C, r), free); r -= 0.49 + 0.12 * r / (2 * S)
    for r, n in stations: black += [place(body(r, k / n)) for k in range(n, 0, -1)]
    black.pop(-round(SHELLS * 2 / FAR)); tip = place(body(2.0, 1.0, 40001)); m = len(tip) // 2                # the needle's two flanks run into one line near r = 0
    wide = np.hypot(*(tip - tip[::-1]).T)[m:] > 0.12; black += [tip[:m + 1], tip[m:][np.argmax(wide):]]
    black += word(0.0, 0.0, 4.3)
    return {"layers": [("light the hole keeps", RED, red), ("light that gets away", BLUE, blue), ("hole and body", BLACK, black)], "bounds": (0, 0, FW, FH)}
