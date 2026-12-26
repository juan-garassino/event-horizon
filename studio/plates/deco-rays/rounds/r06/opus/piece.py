"""DECO RAYS r06: THE UNBROKEN BORDER. One flash of light, at the instant its two halves meet behind the hole.
Units M = 1, hole at the origin, lamp at (0, -10). Every gold and crimson line is an exact light ray, every arch an
exact light front (equal coordinate time). Each black border line runs up a ray at the side of the fan, turns the
corner onto a light front, goes over the wing and down the notch, and ends on the horizon or on its neighbour."""
import numpy as np
from lens import *
from forms import *
from scipy.spatial import cKDTree

GOLD, CRIMSON = "#b8862b", "#b0122e"
D, G = 10.0, (1 + 5**0.5) / 2
PSI_C = np.arcsin(BC * np.sqrt(1 - 2 / D) / D)          # 27.69 deg: the critical ray
CREST = 1.55                                            # depth of the black crest, in time
STEP = np.radians(4.6)
NR, NL = 8, 5                                           # beams on the right and on the left
FINE = 0.058                                            # tightest gold ray spacing (M)
DT = 0.01
NB, GAP = 13, 0.042                                     # border lines; the closest two of them may run (M)
BODY, BR = 94.0, 0.6                                    # the orbiting body: angle on the 6M orbit, radius
FLIP = np.array([-1, 1])


def trace(psi, tmax):
    """Exact null geodesics x'' = -3 b^2 x / r^5, stepped in coordinate time. P[time index, ray] = (x, y)."""
    psi = np.atleast_1d(np.asarray(psi, float)); b = D * np.sin(psi) / np.sqrt(1 - 2 / D)
    s = np.array([np.zeros_like(b), np.full_like(b, -D), b / D, np.cos(psi)])
    def f(s):
        r = np.maximum(np.hypot(s[0], s[1]), 1.9); g = np.maximum(1 - 2 / r, 0); a = -3 * b**2 / r**5
        return np.array([s[2], s[3], a * s[0], a * s[1]]) * g
    out = [s]
    for _ in range(int(round(tmax / DT)) + 1):
        k1 = f(s); k2 = f(s + DT / 2 * k1); k3 = f(s + DT / 2 * k2); k4 = f(s + DT * k3)
        s = s + DT / 6 * (k1 + 2 * k2 + 2 * k3 + k4); out.append(s)
    return np.moveaxis(np.array(out)[:, :2], 1, 2)


ix = lambda t: int(round(t / DT))


def disc(c, R, gap):
    """Solid disc: concentric circles following its own edge."""
    a = np.linspace(0, 2 * np.pi, 241); u = np.column_stack([np.cos(a), np.sin(a)])
    return [np.asarray(c) + r * u for r in np.arange(R, gap * 0.4, -gap)]


def arc(r, a, b):
    t = np.linspace(a, b, max(int(abs(b - a) * 200), 8)); return r * np.column_stack([np.cos(t), np.sin(t)])


def land(w, k, old, run=0.45):
    """Let curve w, which has come within GAP of an older one at index k, lean onto that one and end there."""
    old = min(old, key=lambda o: np.hypot(*(o - w[k]).T).min())
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(w[k:], axis=0).T))]; m = np.searchsorted(s, run); q = w[k:k + m].copy()
    v = (s[:m] / s[m - 1])[:, None]; v = v * v * (3 - 2 * v)
    return np.vstack([w[:k], q + v * (old[cKDTree(old).query(q)[1]] - q)])


def piece():
    gold, red, black, rim = [], [], [], {}
    # the instant is the first contact of the two halves behind the hole: the earliest time a ray reaches the axis
    g = PSI_C + np.linspace(-0.01, 0.03, 401); q = trace(g, 25); x = q[..., 0]; x[0] = 1; j = (x <= 0).argmax(0); n = np.arange(len(g))
    tc = np.where(j > 0, (j - 1 + x[j - 1, n] / (x[j - 1, n] - x[j, n])) * DT, 99); k = tc.argmin(); END = tc[k]
    print("first contact: ray", np.degrees(g[k]).round(2), "deg, r =", np.hypot(*q[j[k], k]).round(3)); c = trace(PSI_C, 25)[:, 0]
    T = END - CREST; AGES = T / G ** np.arange(5, -1, -1)               # each arch is the golden ratio times the last
    lamp = AGES[0]; print("flash closes at age", round(END, 3), "ages", AGES.round(2))
    crit = c[ix(lamp):ix(T) + 1]; black += [crit, crit[::-1] * FLIP]    # it ends on the crest's first front
    # the lamp: its youngest fronts, whole circles of light
    around = trace(np.linspace(-np.pi, np.pi, 241), lamp + 0.1)
    gold += [around[ix(t)] for t in np.arange(lamp, 0.05, -0.08)]
    a0 = PSI_C + np.radians(0.55); edge = lambda k: a0 if k == 0 else PSI_C + STEP * k
    u = np.linspace(0, 1, NB); ts = END - CREST * (0.62 * u + 0.38 * u**2.6)         # tight outside, opening inward
    # the fan: a chequer of beams (rays) and arches (fronts)
    for side, n in ((1, NR), (-1, NL)):
        S = np.array([side, 1]); e = edge(n)
        two = trace([e, e + 0.01], END)[ix(T)]; W1 = np.hypot(*(two[1] - two[0])) / 0.01      # width per radian at the corner
        turn = e + CREST * (1 - u) / W1                                         # so the border is as wide down the side as over the top
        for k in range(n):
            for m, (t0, t1) in enumerate(zip(AGES[:-1], AGES[1:])):
                P = trace([edge(k), edge(k + 1)], END)[ix(t0):ix(t1) + 1]
                if (k + m) % 2 == 0:
                    q = max(int(np.hypot(*(P[:, 0] - P[:, 1]).T).min() / FINE), 2)
                    Q = trace(np.linspace(edge(k), edge(k + 1), q + 1), END)[ix(t0):ix(t1) + 1]
                    gold += [Q[::(-1) ** i, i] * S for i in range(k == 0 and m < 3, q + (k < n - 1))]
                elif m > 1: gold.append(trace([(edge(k) + edge(k + 1)) / 2], END)[ix(t0):ix(t1) + 1, 0] * S)
        # whole fronts: from the outermost ray, across the critical ray, down to the horizon
        far = PSI_C + np.geomspace(1e-5, turn[0] - PSI_C, 900); near = PSI_C - np.geomspace(1e-5, np.radians(24), 900)
        ps = np.r_[near[::-1], PSI_C, far]; F = trace(ps, END)
        for t in AGES[1:-1]: gold.append(F[ix(t)][900:] * S)
        # near the horizon all fronts close up on it; a line ends where it has merged with the horizon or a neighbour
        R = trace(turn, END); taken = [densify(arc(2.0, 0, 2 * np.pi), 0.005)]
        for i in sorted(range(NB), key=lambda i: (i % (NB - 1) > 0, i % 4 > 0, i % 2 > 0, i)):
            t = ts[i]; w = F[min(ix(t), len(F) - 1)][ps < turn[i]][::-1]                    # from the corner down to the hole
            w = densify(w, 0.005); w = w[(w[:, 0] >= 0)]
            hit = cKDTree(np.vstack(taken)).query(w)[0] < GAP; hit &= np.hypot(*w.T) < 2.95
            w = land(w, np.flatnonzero(hit)[0], taken); taken.append(w)
            if i == 0: outer = w
            if i == NB - 1: rim[side] = cKDTree(np.vstack([taken[0], densify(w, 0.005) * S]))
            s0 = lamp if i % (NB - 1) == 0 else AGES[2] if i % 4 == 0 else AGES[3] if i % 2 == 0 else AGES[4]
            side_ray = R[ix(s0):ix(t) + 1, i]; black += [side_ray * S, np.vstack([side_ray[-1:], w]) * S]    # two strokes, one sharp corner
    # captured light: every ray runs until the crest's first front, which by then lies on the horizon nearly all round
    a1 = np.radians(25.6); N = 72; P = trace(np.linspace(-a1, a1, N + 1), T)
    for i in range(N + 1):
        s = AGES[0] if i % 4 == 0 else AGES[2] if i % 2 == 0 else AGES[3]
        p = densify(P[ix(s):ix(T) + 1, i], 0.005); met = rim[1 if i >= N / 2 else -1].query(p)[0] < 0.012
        if met.any(): p = p[:met.argmax() + 1]                          # it has arrived on the black line
        tree = rim[1 if i >= N / 2 else -1]; p = np.vstack([p, tree.data[tree.query(p[-1])[1]]])
        red.append(p)
    q = trace(np.linspace(-a1, a1, 200), END); red += [q[ix(t)] for t in AGES[1:4]]
    black += disc((0, 0), 2.0, 0.0555)
    # innermost stable orbit, 6M: the fan stands in front of it, so it shows only between the wings
    body = np.radians(BODY)
    for r in (5.955, 6.0, 6.045):
        k = np.flatnonzero(np.diff(np.sign(np.hypot(*outer.T) - r)))[-1]; a = np.arctan2(outer[k, 1], outer[k, 0])      # the wing's edge
        h = 2 * np.arcsin(BR / 12); black += [arc(r, a, body - h), arc(r, body + h, np.pi - a)]
    black += disc(6 * np.array([np.cos(body), np.sin(body)]), BR, 0.058)
    b = np.vstack([g for L in (gold, red, black) for g in L]); lo, hi = b.min(0), b.max(0)
    print("extent", lo.round(2), hi.round(2))
    h = max(hi[1] - lo[1], (hi[0] - lo[0]) * 180 / 267); m = (lo + hi) / 2
    return {"layers": [("light that escapes", GOLD, gold), ("light that falls in", CRIMSON, red), ("matter and the edge", BLACK, black)],
            "bounds": (m[0] - h * 267 / 360, m[1] - h / 2, m[0] + h * 267 / 360, m[1] + h / 2)}
