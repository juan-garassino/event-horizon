"""DECO RAYS r07: THE LAST LIGHT IN. One flash of light, just before its two halves meet behind the hole.
Units M = 1, hole at the origin, lamp at (0, -10). Every gold and crimson line is an exact light ray, every arch an
exact light front (equal coordinate time). The black border is bounded by two rays at the side and by light fronts over
the wing; its lines turn one corner, go down the notch, and pass behind the last light that falls in."""
import numpy as np
from lens import *
from forms import *
from scipy.spatial import cKDTree
from matplotlib.path import Path as MPath

GOLD, CRIMSON = "#b8862b", "#b0122e"
D, G = 10.0, (1 + 5**0.5) / 2
PSI_C = np.arcsin(BC * np.sqrt(1 - 2 / D) / D)          # 27.69 deg: the critical ray
CREST = 1.55                                            # depth of the black crest, in time
STEP = np.radians(4.6)
NR, NL = 8, 5                                           # beams on the right and on the left
FINE = 0.063                                            # tightest gold ray spacing (M)
SLIT = 0.27                                             # what still separates the two halves (M)
DT = 0.01
NB, GAP = 11, 0.060                                     # border lines; the closest two of them may run (M)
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


def disc(c, R, rim, core):
    """Solid disc: concentric circles following its own edge, their pitch tightening from core to rim."""
    a = np.linspace(0, 2 * np.pi, 361); r, out = R, []
    while r > core * 0.4:                                               # each ring starts elsewhere, so no seam shows
        b = a + 2 * np.pi * G * len(out); out.append(np.asarray(c) + r * np.column_stack([np.cos(b), np.sin(b)])); r -= rim + (core - rim) * (1 - r / R)
    return out


def arc(r, a, b):
    t = np.linspace(a, b, max(int(abs(b - a) * 200), 8)); return r * np.column_stack([np.cos(t), np.sin(t)])


def merge(w, taken, run=0.9, where=99.0, gap=GAP):
    """Follow w until it comes within gap of an older curve, then lean onto that one and end there."""
    if not taken: return w
    near = np.min([cKDTree(o).query(w)[0] for o in taken], axis=0); hit = np.flatnonzero((near < gap) & (np.hypot(*w.T) < where))
    if not len(hit) or len(w) - hit[0] < 24: return w
    k = hit[0]; old = min(taken, key=lambda o: np.hypot(*(o - w[k]).T).min())
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(w[k:], axis=0).T))]; m = np.searchsorted(s, run); q = w[k:k + m].copy()
    v = (s[:len(q)] / s[len(q) - 1])[:, None]; v = v * v * (3 - 2 * v)
    return np.vstack([w[:k], q + v * (old[cKDTree(old).query(q)[1]] - q)])


def until(w, stop, where=99.0):
    """Follow w until it arrives on the curve stop."""
    d, j = cKDTree(stop).query(w); hit = np.flatnonzero((d < 0.006) & (np.hypot(*w.T) < where))
    return np.vstack([w[:hit[0]], stop[j[hit[0]]]]) if len(hit) else w


def normal(w, k=8):
    """Unit normal of a dense curve, on its left."""
    j = np.arange(len(w)); t = w[np.minimum(j + k, len(w) - 1)] - w[np.maximum(j - k, 0)]
    return np.column_stack([-t[:, 1], t[:, 0]]) / np.hypot(*t.T)[:, None]


def spread(w, inner, gap):
    """Near the hole keep w at least gap away from its inner neighbour: untouched where there is room, eased out where not."""
    j = cKDTree(inner).query(w)[1]; q, n = inner[j], normal(inner)[j]; d = ((w - q) * n).sum(1); near = np.hypot(*w.T) < 3.9
    d *= (sg := np.sign(d[near][0])); e = 0.5 * (d + gap + np.sqrt((d - gap)**2 + 0.012**2))
    return densify(np.where(near[:, None], q + n * (sg * e)[:, None], w), 0.005)


def piece():
    gold, red, black = [], [], []
    # the instant: the two halves are SLIT apart behind the hole, a moment before they meet
    g = PSI_C + np.linspace(-0.01, 0.03, 401); q = trace(g, 25); x = q[..., 0]; x = x - SLIT / 2; x[:ix(10)] = 1; j = (x <= 0).argmax(0); n = np.arange(len(g))
    tc = np.where(j > 0, (j - 1 + x[j - 1, n] / (x[j - 1, n] - x[j, n])) * DT, 99); k = tc.argmin(); END = tc[k]
    print("closest: ray", np.degrees(g[k]).round(2), "deg, r =", np.hypot(*q[j[k], k]).round(3)); c = trace(PSI_C, 25)[:, 0]
    T = END - CREST; AGES = T / G ** np.arange(5, -1, -1)               # each arch is the golden ratio times the last
    lamp = AGES[0]; print("flash closes at age", round(END, 3), "ages", AGES.round(2))
    crit = c[ix(lamp):ix(T) + 1]; black += [crit, crit[::-1] * FLIP]    # it ends on the crest's first front
    # the last light in: the captured ray that lands on the very top of the hole, and its mirror image
    g = np.radians(np.linspace(24, 27, 601)); q = trace(g, 40); r = np.hypot(q[..., 0], q[..., 1]); j = (r < 2.012).argmax(0)
    x = q[j, np.arange(601), 0]; k = np.flatnonzero((j > 0) & (x < 0))[0]; a1 = g[k]; cowl = q[ix(lamp):j[k] + 1, k]
    print("last light in: psi", np.degrees(a1).round(2)); hood = MPath(np.vstack([cowl, cowl[::-1] * FLIP]))
    # the lamp: its youngest fronts, whole circles of light
    around = trace(np.linspace(-np.pi, np.pi, 241), lamp + 0.1)
    gold += [around[ix(t)] for t in np.arange(lamp, 0.05, -0.08)]
    a0 = PSI_C + np.radians(0.55); edge = lambda k: a0 if k == 0 else PSI_C + STEP * k
    u = np.linspace(0, 1, NB); ts = END - CREST * (0.82 * u + 0.18 * u**2.6)         # tight outside, opening inward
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
        far = PSI_C + np.geomspace(1e-5, turn[0] - PSI_C, 900); inn = far <= turn[-1] + 1e-9; near = PSI_C - np.geomspace(1e-5, np.radians(24), 900)
        ps = np.r_[near[::-1], PSI_C, far]; F = trace(ps, END)
        for t in AGES[1:-1]: gold.append(np.vstack([c[ix(t)], F[ix(t)][901:][inn], trace(turn[-1], t)[ix(t)]]) * S)
        # a line that runs out of room ends on the border's own edge: one by one down the notch, one by one down the side
        R = trace(turn, END); w = None
        front = lambda i: densify(np.vstack([R[ix(ts[i]), i], F[ix(ts[i])][ps < turn[i] - 1e-6][::-1]]), 0.005)        # from the corner down to the hole
        behind = lambda w: w[:hood.contains_points(w).argmax() + 1]                                # out of sight behind the crimson
        outer, rays = front(0), [densify(R[ix(lamp):ix(ts[i]) + 1, i][::-1], 0.005) for i in (0, NB - 1)]
        nor = normal(rays[0])
        for i in range(NB - 1, -1, -1):
            f = front(i); corner = f[0]
            w = outer if i == 0 else f if w is None else spread(f, w, GAP); top = behind(w)
            if 0 < i < NB - 1: top = until(top, outer, 3.6)
            dist, k = cKDTree(rays[0]).query(corner); sg = np.sign((corner - rays[0][k]) @ nor[k])
            side_line = rays[i // (NB - 1)] if i % (NB - 1) == 0 else until(rays[0][k:] + sg * dist * nor[k:], rays[1])
            top[0] = side_line[0] = corner
            if i == NB - 1: inner = top
            black += [side_line[::-1] * S, top * S]                                                # two strokes, one sharp corner
    # captured light: every ray runs from the lamp, or from a front, into the horizon
    N = 72; far_in = trace(np.linspace(-a1, a1, N + 1), 45)
    for i in range(N + 1):
        s = AGES[0] if i % 4 == 0 else AGES[2] if i % 2 == 0 else AGES[3]; p = far_in[ix(s):, i]
        red.append(p[:(np.hypot(*p.T) < 2.012).argmax() + 1])
    # the hood's rim: one more of the last rays, leaving its neighbour where there is room for it
    lines = [densify(red[-1], 0.005), densify(red[-2], 0.005)]
    for f in (0.5,):
        p = trace(a1 * (1 - 2 / N * f), 45)[ix(AGES[2]):, 0]; p = densify(p[:(np.hypot(*p.T) < 2.012).argmax() + 1], 0.005)
        p = merge(p[::-1], lines, run=0.9)[::-1]; lines.append(p); red += [p, p * FLIP]
    q = trace(np.linspace(-a1, a1, 200), END); red += [q[ix(t)] for t in AGES[1:4]]
    black += disc((0, 0), 2.0, 0.0515, 0.068)
    # innermost stable orbit, 6M: it passes behind the black wings and behind the crimson drop, and shows,
    # one line instead of two, through the gold
    body = np.radians(BODY); h = 2 * np.arcsin(BR / 12)
    def at(w, r): k = np.flatnonzero(np.diff(np.sign(np.hypot(*w.T) - r)))[-1]; return np.arctan2(w[k, 1], w[k, 0])
    for r in (5.965, 6.035):
        a = at(outer, r); black += [arc(r, a, body - h), arc(r, body + h, np.pi - a)]
    far_orbit = arc(6.0, at(c[:ix(13)], 6.0), at(inner, 6.0)); black += [far_orbit, far_orbit * FLIP]
    black += disc(6 * np.array([np.cos(body), np.sin(body)]), BR, 0.054, 0.066)
    b = np.vstack([g for L in (gold, red, black) for g in L]); lo, hi = b.min(0), b.max(0)
    print("extent", lo.round(2), hi.round(2))
    h = max(hi[1] - lo[1], (hi[0] - lo[0]) * 180 / 267); m = (lo + hi) / 2
    return {"layers": [("light that escapes", GOLD, gold), ("light that falls in", CRIMSON, red), ("matter and the edge", BLACK, black)],
            "bounds": (m[0] - h * 267 / 360, m[1] - h / 2, m[0] + h * 267 / 360, m[1] + h / 2)}
