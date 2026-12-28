"""SWISS TIME: static clocks round a black hole, all started on one line, read after one far-away turn.

World units are millimetres on the 267 x 180 sheet. Grid: 12 x 8 modules of 22.25 x 22.5 mm.
A clock at rest at radius r runs at sqrt(1 - 2M/r) of the far clock, so while the far clock makes one
full turn the clock at r turns through 360 sqrt(1 - 2M/r) degrees. White gaps are its twelve hours.
"""
import numpy as np
from lens import *
from forms import *

WW, HH = 267.0, 180.0
MX, MY = WW / 12, HH / 8               # the module
M = MY / 2                             # 1M on paper: half a module, so the horizon radius is one module
C = np.array([8 * MX, 5 * MY])         # the hole, on a grid node
PITCH, GAP = 0.55, 1.3                 # solid tone; width of an hour mark
BANDS = [(2.25, 2.75), (3.0, 4.0), (4.5, 6.0), (7.0, 10.0), (13.0, 8 * MX / M)]
# inner and outer radius in M; the last three are tangent to the top, bottom and left edge of the sheet


def rate(r):
    return np.sqrt(1 - 2 / r)


def polar(r, phi):
    """phi = clock angle in radians, clockwise from the start line (which points left)."""
    return np.column_stack([C[0] - r * np.cos(phi), C[1] + r * np.sin(phi)])


def crop(p, m=0.0):
    """Exact cut of a polyline at the sheet frame moved inwards by m (interpolated at every crossing)."""
    e = 1e-9; ins = lambda q: m - e <= q[0] <= WW - m + e and m - e <= q[1] <= HH - m + e
    out, cur = [], []
    for a, b in zip(p[:-1], p[1:]):
        ts = [0.0, 1.0]
        for k, lim in ((0, m), (0, WW - m), (1, m), (1, HH - m)):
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


def arc(r, a, b):
    return polar(r, np.linspace(a, b, max(int(r * abs(b - a) / 0.6), 6)))


def join(parts, tol):
    """Chain pieces whose ends meet, so the pen stays down round a corner."""
    out = []
    for q in parts:
        if out and np.hypot(*(q[0] - out[-1][-1])) < tol: out[-1] = np.vstack([out[-1], q])
        else: out.append(q)
    return out


def block(r0, r1, a, b):
    """One solid hour: a ruled outline (arcs, radial cuts, sheet edge) and arcs to and fro inside it."""
    half = lambda r, g: np.arcsin(g / r); g = GAP / 2
    radial = lambda s, e: polar(np.linspace(r0, r1, 40)[::s], (e(np.linspace(r0, r1, 40)))[::s])
    lo, hi = (lambda r: a + half(r, g)), (lambda r: b - half(r, g))
    edge = join(sum([crop(q) for q in (arc(r1, lo(r1), hi(r1)), radial(-1, hi), arc(r0, hi(r0), lo(r0)), radial(1, lo))], []), 0.01)
    for p, q in (((0, 0), (WW, 0)), ((WW, 0), (WW, HH)), ((WW, HH), (0, HH)), ((0, HH), (0, 0))):
        n = 8000; s = np.linspace(p, q, n); d = s - C; r = np.hypot(*d.T)
        phi = np.mod(np.arctan2(d[:, 1], -d[:, 0]), 2 * np.pi)
        inside = (r > r0) & (r < r1) & (phi > a + half(np.maximum(r, r0), g)) & (phi < b - half(np.maximum(r, r0), g))
        edge += [s[[i, j - 1]] for i, j in runs(inside) if np.hypot(*(s[j - 1] - s[i])) > 1]
    n = int(round((r1 - r0) / PITCH)); fill = []
    for k, r in enumerate(np.linspace(r0, r1, n + 1)[1:-1]):
        h = half(r, g + PITCH); s = arc(r, a + h, b - h); fill += crop(s[::-1] if k % 2 else s, 0.52)
    return edge + join(fill, 1.3 * PITCH)


def disc(c, R):
    n = int(round(R / PITCH)); u = np.linspace(np.pi, 3 * np.pi, 361)
    return [np.column_stack([c[0] + r * np.cos(u), c[1] + r * np.sin(u)]) for r in np.linspace(0, R, n + 1)[1:]]


def piece():
    black = []
    for a, b in BANDS:
        hour = 2 * np.pi * rate((a + b) / 2) / 12
        for h in range(12): black += block(a * M, b * M, h * hour, (h + 1) * hour)
    red = disc(C, 2 * M)
    red += [np.array([[C[0] - 2 * M, C[1]], [0.0, C[1]]])]
    return {"layers": [("clocks", BLACK, black), ("horizon and start line", RED, red)], "bounds": (0, 0, WW, HH)}
