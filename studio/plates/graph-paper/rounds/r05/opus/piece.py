"""The hole hovers over the paper: a flat, opaque, square-ruled floor lies H below a Schwarzschild hole (M = 1)."""
import numpy as np
from scipy.spatial import cKDTree
from contourpy import contour_generator
from lens import BLACK, RED, BC, densify

INCL, H, TURN = 60.0, 14.0, 32.0           # degrees from the sheet's normal; height of the hole over the sheet (M); grid turn
SCALE, HX, HY = 6.4, 112.0, 76.0           # mm per M; page position of the hole, mm from top left
CELL, FIRST = 4.5, (2.25, 2.25)            # M; uniform squares, the foot of the hole in the middle of one
RADIUS = 45.0                              # M; the sheet is a disc this large about the foot of the hole: wider than the page
BAND = 4.0                                 # mm; inside this band along the far rim the squares are finer than the pen: not ruled


def trace(b, alpha, n=1100):
    """Follow rays of impact parameter b and screen angle alpha to their first meeting with the floor: u = 1/r obeys
    u'' = 3u^2 - u in the swept angle psi (RK4). Returns floor X, Y; NaN for rays that escape or fall in."""
    i = np.radians(INCL); h = 2 * np.pi / n; f = lambda u: 3 * u * u - u
    b, alpha = np.broadcast_arrays(b, alpha); shape = b.shape; b, sa, ca = b.ravel(), np.sin(alpha).ravel(), np.cos(alpha).ravel()
    X, Y = np.full((2, b.size), np.nan); idx = np.arange(b.size); u, v = np.zeros(b.size), 1 / b
    over = lambda p, u, s: np.cos(p) * np.cos(i) + np.sin(p) * s * np.sin(i) + H * u     # height over the floor, over r
    F = np.full(b.size, np.cos(i))
    for k in range(n):
        a, c = v, f(u); d, e = v + h / 2 * c, f(u + h / 2 * a); p, q = v + h / 2 * e, f(u + h / 2 * d); r, s = v + h * q, f(u + h * p)
        u1, v = u + h / 6 * (a + 2 * d + 2 * p + r), v + h / 6 * (c + 2 * e + 2 * q + s); F1 = over((k + 1) * h, u1, sa)
        w = F / np.where(F == F1, 1, F - F1); uh = u + w * (u1 - u); ps = (k + w) * h
        hit = (F1 <= 0) & (uh > 0); m = idx[hit]; rr, ps = 1 / uh[hit], ps[hit]
        X[m] = rr * np.sin(ps) * ca[hit]; Y[m] = rr * (-np.cos(ps) * np.sin(i) + np.sin(ps) * sa[hit] * np.cos(i))
        go = ~(F1 <= 0) & (u1 > 0) & (u1 < .5)
        idx, u, v, F, sa, ca = idx[go], u1[go], v[go], F1[go], sa[go], ca[go]
        if not len(idx): break
    return X.reshape(shape), Y.reshape(shape)


def rim(alpha):
    """Impact parameter at which the sheet's own round rim is seen, bent right round behind and under the hole."""
    b = np.linspace(BC + .01, 14, 160); X, Y = trace(b, alpha[:, None]); R = np.hypot(X, Y)
    hi = b[np.nanargmin(np.where(np.isfinite(R), R, 1e9), axis=1)]; lo = np.full_like(alpha, BC)
    for _ in range(26):
        mid = (lo + hi) / 2; ok = np.hypot(*trace(mid, alpha)) < RADIUS; lo, hi = np.where(ok, lo, mid), np.where(ok, mid, hi)
    return hi


def join(parts):
    """Rejoin the pieces of one ruling that meet at the seam of the polar mesh."""
    parts = [q for q in parts if len(q) > 1]; i = 0
    while i < len(parts):
        for j in range(i + 1, len(parts)):
            a, b = parts[i], parts[j]
            for x, y in ((a, b), (a, b[::-1]), (a[::-1], b), (a[::-1], b[::-1])):
                if np.hypot(*(x[-1] - y[0])) < 2e-3:
                    parts[i] = np.vstack([x, y[1:]]); parts.pop(j); break
            else: continue
            break
        else: i += 1
    return parts


def touch_down(q, line, gap=0.2):
    """End a ruling where it first touches the ink of the closed line it is about to end on (its tail, never its middle)."""
    p = densify(q * SCALE, 0.2); near = cKDTree(densify(line * SCALE, 0.1)).query(p)[0] < gap
    if near[-1] and not near.all(): p = p[:np.flatnonzero(~near)[-1] + 2]; near = near[:len(p)]
    if near[0] and not near.all(): p = p[np.flatnonzero(~near)[0] - 1:]
    return p / SCALE


def bounds():
    return ((15 - HX) / SCALE, (HY - 195) / SCALE, (282 - HX) / SCALE, (HY - 15) / SCALE)


def piece():
    alpha = np.linspace(-np.pi / 2, 1.5 * np.pi, 541); e = rim(alpha) + BAND / SCALE; t = np.radians(TURN)
    b = e[:, None] + np.r_[0, np.geomspace(.004, 45, 260)]
    X, Y = trace(b, alpha[:, None]); sx, sy = b * np.cos(alpha)[:, None], b * np.sin(alpha)[:, None]
    x0, y0, x1, y1 = bounds(); on = (sx > x0) & (sx < x1) & (sy > y0) & (sy < y1)
    print("furthest sheet point on the page (M):", np.nanmax(np.where(on, np.hypot(X, Y), np.nan)), "misses:", (on & np.isnan(X)).sum())
    found = []
    for f, Q in enumerate((X * np.cos(t) + Y * np.sin(t), -X * np.sin(t) + Y * np.cos(t))):
        g = contour_generator(sx, sy, np.ma.masked_invalid(Q))
        for k in range(-15, 15):
            c = FIRST[f] + k * CELL; found += [(abs(c), q) for q in join(list(g.lines(c)))]
    found.sort(key=lambda z: z[0])                              # rulings nearest the foot of the hole have right of way
    line = np.column_stack([sx[:, 0], sy[:, 0]]); black = [line] + [touch_down(q, line) for _, q in found]
    a = np.linspace(0, 2 * np.pi, 721); hole = BC * np.column_stack([np.cos(a), np.sin(a)])
    return {"layers": [("sheet rulings", BLACK, black), ("edge of the hole", RED, [hole])], "bounds": bounds()}
