"""DECO RAYS r04: THE FAN. One flash of light, frozen just before it closes behind the hole.
Units M = 1, hole at the origin, lamp at (0, -10). Every gold and crimson line is an exact light ray,
every arch is an exact light front (equal coordinate time), so the drawing has no mask and no frame."""
import numpy as np
from lens import *
from forms import *

GOLD, CRIMSON = "#b8862b", "#b0122e"
D, G = 10.0, (1 + 5**0.5) / 2
PSI_C = np.arcsin(BC * np.sqrt(1 - 2 / D) / D)          # 27.69 deg: edge of the captured cone
T = 21.0                                                # age of the flash
AGES = T / G ** np.arange(4, -1, -1)                    # arches: each age is the golden ratio times the last
CREST = 1.30                                            # depth of the black crest, in time
STEP = np.radians(5.0)
NR, NL = 8, 5                                           # beams on the right and on the left
FINE = 0.052                                            # tightest ray spacing, 0.52 mm
DT = 0.01
BODY, BR = 99.0, 0.5                                    # the orbiting body: angle on the 6M orbit, radius
FLIP = np.array([-1, 1])


def trace(psi, tmax=T + CREST + 0.1):
    """Exact null geodesics x'' = -3 b^2 x / r^5, stepped in coordinate time. P[time index, ray] = (x, y)."""
    psi = np.atleast_1d(np.asarray(psi, float)); b = D * np.sin(psi) / np.sqrt(1 - 2 / D)
    s = np.array([np.zeros_like(b), np.full_like(b, -D), b / D, np.cos(psi)])
    def f(s):
        r = np.maximum(np.hypot(s[0], s[1]), 1.9); g = np.maximum(1 - 2 / r, 1e-5); a = -3 * b**2 / r**5
        return np.array([s[2], s[3], a * s[0], a * s[1]]) * g
    out = [s]
    for _ in range(int(tmax / DT)):
        k1 = f(s); k2 = f(s + DT / 2 * k1); k3 = f(s + DT / 2 * k2); k4 = f(s + DT * k3)
        s = s + DT / 6 * (k1 + 2 * k2 + 2 * k3 + k4); out.append(s)
    return np.moveaxis(np.array(out)[:, :2], 1, 2)


ix = lambda t: int(round(t / DT))


def disc(c, R, gap):
    """Solid disc: concentric circles following its own edge."""
    a = np.linspace(0, 2 * np.pi, 241); u = np.column_stack([np.cos(a), np.sin(a)])
    return [np.asarray(c) + r * u for r in np.arange(R, gap * 0.4, -gap)]


def piece():
    gold, red, black = [], [], []
    a0, a1 = PSI_C + np.radians(0.55), PSI_C - np.radians(0.55)           # the white channel is the critical ray
    edge = lambda k: a0 if k == 0 else PSI_C + STEP * k
    gold += disc((0, -D), 1.0, 0.06)                                    # lamp: half the horizon's radius
    # the fan: a chequer of beams (rays) and arches (fronts); solid panels nest inside their own outline
    for side, n in ((1, NR), (-1, NL)):
        for k in range(n):
            for m, (t0, t1) in enumerate(zip(AGES[:-1], AGES[1:])):
                P = trace([edge(k), edge(k + 1)])[ix(t0):ix(t1) + 1]
                if (k + m) % 2:                                         # solid panel: as many rays as fit at its narrowest
                    c = max(int(np.hypot(*(P[:, 0] - P[:, 1]).T).min() / FINE), 2)
                    Q = trace(np.linspace(edge(k), edge(k + 1), c + 1))[ix(t0):ix(t1) + 1]
                    gold += [Q[::(-1) ** j, j] * [side, 1] for j in range(c + 1)]
                else:                                                   # open panel: one ray, and the fan's own side rays
                    if m > 1: gold.append(trace([(edge(k) + edge(k + 1)) / 2])[ix(t0):ix(t1) + 1, 0] * [side, 1])
                    if k in (0, n - 1): gold.append(P[:, 0 if k == 0 else 1] * [side, 1])
        ps = np.linspace(a0, edge(n), 700); F = trace(ps)
        gold += [F[ix(t)] * [side, 1] for t in AGES[:-1]]
        for i, t in enumerate(np.linspace(T, T + CREST, 16)): black.append(F[ix(t)][::(-1) ** i] * [side, 1])
        black += [F[ix(T):ix(T + CREST) + 1, j] * [side, 1] for j in (0, -1)]
    # captured light: rays end on the horizon or, like all the light, on the front of age T
    for i, x in enumerate(np.linspace(-1, 1, 65) * a1):
        p = trace([x])[:, 0]; r = np.hypot(*p.T); s = AGES[0] if i % 4 == 0 else AGES[1] if i % 2 == 0 else AGES[2]
        e = ix(T) + 1 if r[:ix(T)].min() > 2.035 else (r < 2.035).argmax(); red.append(p[ix(s):e])
    q = trace(np.linspace(-1, 1, 200) * a1); red += [q[ix(t)] for t in AGES[:3]]
    q = trace(np.linspace(0, a1, 1500))[ix(T)]; q = q[np.hypot(*q.T) > 2.035]; red += [q, q * FLIP]
    black += disc((0, 0), 2.0, 0.056)
    # the innermost stable orbit, seen only where the light has not arrived yet, and one body on it
    a = np.linspace(0, np.pi, 1801); o = 6 * np.column_stack([np.cos(a), np.sin(a)])
    out = trace(np.linspace(a0, edge(NR), 1500))[ix(T + CREST)]
    ra = np.hypot(*out.T); ang = np.arctan2(out[:, 1], out[:, 0]); j = np.flatnonzero(np.diff(np.sign(ra - 6)))
    print("orbit meets the crest at", np.degrees(ang[j]).round(2))
    if len(j):
        th = ang[j[0]]; body = np.radians(BODY); h = 2 * np.arcsin(BR / 12)
        for u, v in ((th, body - h), (body + h, np.pi - th)):
            a = np.linspace(u, v, 300); black.append(6 * np.column_stack([np.cos(a), np.sin(a)]))
        black += disc(6 * np.array([np.cos(body), np.sin(body)]), BR, 0.056)
    b = np.vstack([g for L in (gold, red, black) for g in L]); print("extent", b.min(0).round(2), b.max(0).round(2))
    lo, hi = b.min(0), b.max(0); h = max(hi[1] - lo[1], (hi[0] - lo[0]) * 180 / 267); c = (lo + hi) / 2
    return {"layers": [("light that escapes", GOLD, gold), ("light that falls in", CRIMSON, red), ("matter", BLACK, black)],
            "bounds": (c[0] - h * 267 / 360, c[1] - h / 2, c[0] + h * 267 / 360, c[1] + h / 2)}
