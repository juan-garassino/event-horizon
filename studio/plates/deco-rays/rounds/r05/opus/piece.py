"""DECO RAYS r05: THE CLOSED FAN. One flash of light, at the instant its two halves touch behind the hole.
Units M = 1, hole at the origin, lamp at (0, -10). Every gold and crimson line is an exact light ray, every
arch an exact light front (equal coordinate time), so each form ends on another form: no mask, no frame."""
import numpy as np
from lens import *
from forms import *

GOLD, CRIMSON = "#b8862b", "#b0122e"
D, G = 10.0, (1 + 5**0.5) / 2
PSI_C = np.arcsin(BC * np.sqrt(1 - 2 / D) / D)          # 27.69 deg: the critical ray
CREST = 1.55                                            # depth of the black crest, in time
STEP = np.radians(5.0)
NR, NL = 8, 5                                           # beams on the right and on the left
FINE = 0.058                                            # tightest gold ray spacing (M)
DT = 0.01
BODY, BR = 97.0, 0.6                                    # the orbiting body: angle on the 6M orbit, radius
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


def landing(psi):
    """Signed x of the ray where it meets the horizon (> 0 while it has not passed behind the hole)."""
    p = trace(psi, 70); r = np.hypot(p[..., 0], p[..., 1]); j = (r < 2.002).argmax(0)
    return p[j, np.arange(p.shape[1]), 0], j, p


def crossing(p, r0):
    """Polar angles where polyline p crosses the circle r0."""
    r = np.hypot(*p.T) - r0; j = np.flatnonzero(np.diff(np.sign(r))); f = r[j] / (r[j] - r[j + 1])
    q = p[j] + f[:, None] * (p[j + 1] - p[j]); return np.arctan2(q[:, 1], q[:, 0])


def piece():
    gold, red, black, solid = [], [], [], []
    # the critical ray: neither falls nor escapes; it winds onto r = 3M and meets its twin on the axis
    c = trace(PSI_C, 40)[:, 0]; j = np.flatnonzero((c[:-1, 0] > 0) & (c[1:, 0] <= 0))[0]
    f = c[j, 0] / (c[j, 0] - c[j + 1, 0]); top = c[j] + f * (c[j + 1] - c[j]); END = (j + f) * DT
    T = END - CREST; AGES = T / G ** np.arange(5, -1, -1)               # each arch is the golden ratio times the last
    print("flash closes at age", round(END, 3), "r =", top.round(3), "ages", AGES.round(2))
    lamp = AGES[0]
    crit = np.vstack([c[ix(lamp):j + 1], top]); black += [crit, crit[::-1] * FLIP]
    # the lamp: its youngest fronts, whole circles of light
    around = trace(np.linspace(-np.pi, np.pi, 241), lamp + 0.1)
    gold += [around[ix(t)] for t in np.arange(lamp, 0.05, -0.08)]
    a0 = PSI_C + np.radians(0.55); edge = lambda k: a0 if k == 0 else PSI_C + STEP * k
    # the fan: a chequer of beams (rays) and arches (fronts)
    for side, n in ((1, NR), (-1, NL)):
        S = np.array([side, 1])
        for k in range(n):
            for m, (t0, t1) in enumerate(zip(AGES[:-1], AGES[1:])):
                P = trace([edge(k), edge(k + 1)], END)[ix(t0):ix(t1) + 1]
                if (k + m) % 2 == 0:
                    q = max(int(np.hypot(*(P[:, 0] - P[:, 1]).T).min() / FINE), 2)
                    Q = trace(np.linspace(edge(k), edge(k + 1), q + 1), END)[ix(t0):ix(t1) + 1]
                    gold += [Q[::(-1) ** i, i] * S for i in range(k == 0 and m < 3, q + 1)]   # there the critical ray is the edge
                    solid.append(MPath(np.vstack([P[:, 0], Q[-1], P[::-1, 1], Q[0, ::-1]]) * S))
                else:
                    if m > 1: gold.append(trace([(edge(k) + edge(k + 1)) / 2], END)[ix(t0):ix(t1) + 1, 0] * S)
                    if k == n - 1: gold.append(P[:, 1] * S)
        # fronts reach right down to the critical ray
        ps = PSI_C + np.r_[0, np.geomspace(1e-5, edge(n) - PSI_C, 900)]; F = trace(ps, END)
        for t in AGES[1:-1]: gold.append(F[ix(t)] * S)
        u = np.linspace(0, 1, 14); ts = END - CREST * (0.62 * u + 0.38 * u**2.6)     # tight outside, opening inward
        for i, t in enumerate(ts):
            w = F[min(ix(t), len(F) - 1)]; black.append(w[w[:, 0] >= -1e-3][::(-1) ** i] * S)
        black.append(F[ix(T):ix(END) + 1, -1] * S)
        if side == 1: right = F[ix(END)], F[ix(T)]
        else: left = F[ix(END)], F[ix(T)]
    # captured light: every ray ends on the horizon; the outermost pair lands together on its far point
    lo, hi = np.radians(20), PSI_C - 1e-4
    for _ in range(3):
        g = np.linspace(lo, hi, 60); x = landing(g)[0]; i = np.flatnonzero(x > 0)[-1]; lo, hi = g[i], g[i + 1]
    a1 = lo; print("outermost captured ray", np.degrees(a1).round(3), "critical", np.degrees(PSI_C).round(3))
    N = 72; _, jj, P = landing(np.linspace(-a1, a1, N + 1))
    for i in range(N + 1):
        s = AGES[0] if i % 4 == 0 else AGES[2] if i % 2 == 0 else AGES[3]
        p = P[ix(s):jj[i] + 1, i]; red.append(np.vstack([p, p[-1] * 2 / np.hypot(*p[-1])]))
    q = trace(np.linspace(-a1, a1, 200), END); red += [q[ix(t)] for t in AGES[1:4]]
    black += disc((0, 0), 2.0, 0.0545)
    # innermost stable orbit: passes behind the crest and behind the bulb of captured light
    th = lambda p: crossing(p, 6.0)
    o_in, o_out = th(right[1]), th(right[0]); lc = th(crit)
    print("orbit crosses: outer", np.degrees(o_out), "inner", np.degrees(o_in), "critical", np.degrees(lc))
    a, b, k = o_out.max(), o_in.max(), lc.min(); body = np.radians(BODY); h = 2 * np.arcsin(BR / 12)
    black += [arc(6, a, body - h), arc(6, body + h, np.pi - a)]
    for q in (arc(6, k, b), arc(6, np.pi - b, np.pi - k)):             # solid gold panels are in front of the orbit
        q = densify(q, 0.002); show = ~np.any([s.contains_points(q) for s in solid], axis=0)
        black += [w for w in split(q, show) if length([w]) > 1.5]           # the two short pieces near the lamp are left out
    black += disc(6 * np.array([np.cos(body), np.sin(body)]), BR, 0.056)
    b = np.vstack([g for L in (gold, red, black) for g in L]); lo, hi = b.min(0), b.max(0)
    print("extent", lo.round(2), hi.round(2))
    h = max(hi[1] - lo[1], (hi[0] - lo[0]) * 180 / 267); m = (lo + hi) / 2
    return {"layers": [("light that escapes", GOLD, gold), ("light that falls in", CRIMSON, red), ("matter and the edge", BLACK, black)],
            "bounds": (m[0] - h * 267 / 360, m[1] - h / 2, m[0] + h * 267 / 360, m[1] + h / 2)}
