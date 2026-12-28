"""SWISS TIME, round 2: five clocks at rest round a black hole, all started on one red line.

World units are millimetres on the 267 x 180 sheet. Grid: 12 x 8 modules of 22.25 x 22.5 mm; 1M = half a module.
While the far clock makes one turn, a clock at rest at radius r turns 360 sqrt(1 - 2M/r) degrees.
Every tick is the same 30 degrees, so white gaps line up as spokes and slower clocks hold fewer ticks.
The same factor sets the line pitch: light from a clock arrives with wavelength stretched by 1/sqrt(1 - 2M/r).
"""
import numpy as np
from lens import *
from forms import *

WW, HH = 267.0, 180.0
MX, MY = WW / 12, HH / 8
M = MY / 2
C = np.array([8 * MX, 5 * MY])                       # the hole, on a grid node
WAVE = 0.5                                           # pitch of a clock at rest far away, mm
GAP = 1.3                                            # white spoke between ticks
BAR = 0.5 * np.arange(4)                             # a red bar is four pen lines; for a hand the first lies on the true angle
RED_RINGS = 45                                       # even rings that make the horizon disc, pitch 0.5 mm
BANDS = [(2.75 * M, 5), (4 * M, 15), (6 * M, 27), (10 * M, 59), (8 * MX, 58)]   # outer radius mm, line intervals


def rate(r_mm):
    return np.sqrt(1 - 2 * M / r_mm)


def solve(outer, n):
    """Middle radius and pitch such that n intervals of the stretched wavelength end exactly at `outer`."""
    mid = outer
    for _ in range(200): mid = outer - n * WAVE / rate(mid) / 2
    return mid, WAVE / rate(mid)


def polar(r, phi):
    """phi = clock angle, clockwise from the start line (which points left)."""
    return np.column_stack([C[0] - r * np.cos(phi), C[1] + r * np.sin(phi)])


def crop(p):
    """Exact cut of a polyline at the sheet frame (interpolated at every crossing)."""
    ins = lambda q: -1e-9 <= q[0] <= WW + 1e-9 and -1e-9 <= q[1] <= HH + 1e-9
    out, cur = [], []
    for a, b in zip(p[:-1], p[1:]):
        ts = [0.0, 1.0]
        for k, lim in ((0, 0), (0, WW), (1, 0), (1, HH)):
            d = b[k] - a[k]
            if d and 0 < (lim - a[k]) / d < 1: ts.append((lim - a[k]) / d)
        ts.sort()
        for t0, t1 in zip(ts[:-1], ts[1:]):
            if t1 - t0 > 1e-9 and ins(a + (b - a) * (t0 + t1) / 2):
                if not cur: cur = [a + (b - a) * t0]
                cur.append(a + (b - a) * t1)
            elif cur: out.append(np.array(cur)); cur = []
    if cur: out.append(np.array(cur))
    return out


def tick(radii, a, b, ga, gb):
    """One tick: concentric arcs that end exactly ga / gb mm (measured square to the edge) inside angles a and b."""
    out = []
    for k, r in enumerate(radii):
        u = np.linspace(a + np.arcsin(ga / r), b - np.arcsin(gb / r), max(int(r * (b - a) / 0.5), 8))
        out += crop(polar(r, u)[::-1] if k % 2 else polar(r, u))
    return out


def frame_rules(r0, r1, a, b, ga, gb):
    """The sheet edge, ruled only where it cuts through a tick."""
    out = []
    for p, q in (((WW, 0), (WW, HH)), ((WW, HH), (0, HH)), ((0, 0), (WW, 0))):
        s = np.linspace(p, q, 20001); d = s - C; r = np.hypot(*d.T); phi = np.mod(np.arctan2(d[:, 1], -d[:, 0]), 2 * np.pi)
        rr = np.maximum(r, r0)
        inside = (r > r0) & (r < r1) & (phi > a + np.arcsin(ga / rr)) & (phi < b - np.arcsin(gb / rr))
        out += [s[[i, j - 1]] for i, j in runs(inside) if np.hypot(*(s[j - 1] - s[i])) > 1]
    return out


def bar(p, q, t):
    """Solid bar from p to q, four lines wide towards unit vector t: closed outline, then the inner lines."""
    f = lambda o, back: (np.array([q, p]) if back else np.array([p, q])) + np.asarray(t) * o
    return [np.vstack([f(BAR[0], 0), f(BAR[-1], 1), f(0, 0)[:1]]), np.vstack([f(BAR[1], 0), f(BAR[2], 1)])]


def hand(r0, r1, phi):
    e = np.array([-np.cos(phi), np.sin(phi)]); back = -np.array([np.sin(phi), np.cos(phi)])
    return bar(C + e * r0, C + e * r1, back)


def piece():
    black, red = [], []
    for outer, n in BANDS:
        mid, pitch = solve(outer, n); radii = outer - pitch * np.arange(n + 1); end = 2 * np.pi * rate(mid)
        edges = np.r_[np.arange(0, end, np.pi / 6), end]
        for i, (a, b) in enumerate(zip(edges[:-1], edges[1:])):
            ga = 1.0 if i == 0 else GAP / 2
            gb = BAR[-1] + 0.6 if i == len(edges) - 2 else GAP / 2
            black += tick(radii, a, b, ga, gb) + frame_rules(radii[-1], radii[0], a, b, ga, gb)
        red += hand(radii[-1], radii[0], end)
        print(f"r={mid/M:.2f}M rate={rate(mid):.3f} turn={np.degrees(end):.1f} ticks={end/np.pi*6:.2f} pitch={pitch:.3f} band {radii[-1]/M:.2f}-{outer/M:.2f}M")
    u = np.linspace(0, 2 * np.pi, 361)
    red += [polar(2 * M * k / RED_RINGS, u + 2.39996 * k) for k in range(1, RED_RINGS + 1)]   # seams scattered, never in a row
    x = C[0] - np.sqrt((2 * M + 0.6) ** 2 - BAR ** 2)   # the start bar stops 0.6 mm off the rim, as hands do off their ticks
    yy = C[1] - BAR
    red.append(np.array([[x[0], yy[0]], [0, yy[0]], [0, yy[3]], [x[3], yy[3]]]))
    red.append(np.array([[x[2], yy[2]], [0, yy[2]]])); red.append(np.array([[0, yy[1]], [x[1], yy[1]]]))
    return {"layers": [("clocks", BLACK, black), ("horizon, start line, hands", RED, red)], "bounds": (0, 0, WW, HH)}
