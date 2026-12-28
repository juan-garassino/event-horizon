"""Wound Spokes, r06 opus-a: TWO FANS, WOUND.

Fans of gas are painted round the hole like the blades of a sunburst, with bare gas left between them. Every fan is ruled
with nested chevrons: straight lines parallel to its two radial edges, meeting at the fan's middle. The gas then orbits for a
time T, and the sheet is what the camera sees (bent light, light travel time): each blade is wound into a tapering arm.
BLUE = chevrons that have already lost their tip through the horizon, so each is now two lines running into the hole.
BLACK = chevrons still whole, every bit of their gas in orbit. The code decides the pen from that fact alone."""
import importlib.util
from pathlib import Path

import numpy as np
from lens import BLACK, BLUE, densify
from scipy.spatial import cKDTree

DATA = next(p for p in Path(__file__).resolve().parents if p.name == "wound-spokes") / "data" / "physics.py"
_s = importlib.util.spec_from_file_location("wound_physics", DATA)
ph = importlib.util.module_from_spec(_s); _s.loader.exec_module(ph)

# Smooth join of slow drift and free fall at 6M: r03/opus, unchanged (tested there in drafts/check_join.py).
WIDTH = 0.3


def drift(r):
    """Inward speed -dr/dt outside 6M."""
    x = np.asarray(r, float) / 6 - 1
    return ph.DRIFT * (1 + x) ** -ph.POW * (1 + (ph.POW + 0.5) * x * np.exp(-x / WIDTH))


def _join():
    from scipy.interpolate import CubicSpline
    r = np.geomspace(6, 200, 60001); f = 1 / drift(r); g = r ** -1.5 * f
    c = lambda y: np.r_[0, np.cumsum((y[1:] + y[:-1]) / 2 * np.diff(r))]
    R = np.r_[2 + np.exp(ph._z), r[1:]]
    A, B = np.r_[ph._A, c(f)[1:]], np.r_[ph._B, c(g)[1:]]
    z = np.log(R - 2); a, b = CubicSpline(z, A), CubicSpline(z, B)
    clock = lambda q: (lambda t: (a(t), b(t)))(np.log(np.asarray(q, float) - 2))
    return clock, lambda q, t: 2 + np.exp(np.interp(clock(q)[0] + t, A, z))


clock, start_radius = _join()
R_MAX = 380.0      # painted lines run this far; the page frame does the cutting


def seen(r0, phi_p, T, inc):
    """Where the camera sees, at time T, the gas painted at (r0, phi_p) at time 0: solves t + delay(phi, r) = T by bisection.
    Beyond 40M the drift moves gas by under 0.005M: bare orbits there. (r05/opus-a, unchanged.)"""
    far = r0 > 40; q0 = np.minimum(r0, 60); A0, B0 = clock(q0)
    def state(t):
        q = np.maximum(start_radius(q0, -t), 2 + 2e-5)
        return np.where(far, r0, q), phi_p + np.where(far, t * r0 ** -1.5, B0 - clock(q)[1])
    lo, hi = np.full(r0.shape, T - 900.0), np.full(r0.shape, T + 900.0)
    for _ in range(36):
        t = 0.5 * (lo + hi); r, phi = state(t); late = t + ph.delay(0, phi, r, inc) > T
        hi = np.where(late, t, hi); lo = np.where(late, lo, t)
    return state(0.5 * (lo + hi))


def chevron(d, mid, half, T, inc, scale, box, r_in, tol, rounds=8):
    """Seen image of one painted chevron: tip at distance d from the hole on the fan's middle azimuth `mid`, both arms
    parallel to the fan's edges at mid +- half. Returns (pieces, fell): two pieces if its tip has gone through the horizon."""
    e = 0.10 * d                                             # the painted tip is a small round turn, not a needle point
    def place(s):
        x = d + (np.sqrt(s * s + e * e) - e) * np.cos(half); y = s * np.sin(half)
        r, phi = seen(np.maximum(np.hypot(x, y), 2.0001), mid + np.arctan2(y, x), T, inc)
        return r, ph.sky(0, phi, r, inc)
    s = 3.0 * np.sinh(np.linspace(-1, 1, 401) * np.arcsinh((R_MAX - d) / 3.0)); r, xy = place(s)
    for _ in range(rounds):
        gap = np.hypot(*np.diff(xy, axis=0).T) * scale; live = np.maximum(r[1:], r[:-1]) > r_in - 0.02
        side = [(xy[:, 0] < box[0]), (xy[:, 0] > box[2]), (xy[:, 1] < box[1]), (xy[:, 1] > box[3])]
        off = np.any([q[1:] & q[:-1] for q in side], axis=0)
        need = np.flatnonzero((gap > tol) & live & ~(off & (gap < 40)))
        if not len(need): break
        k = np.clip(np.ceil(gap[need] / tol).astype(int), 2, 12)
        new = np.concatenate([s[i] + (s[i + 1] - s[i]) * np.arange(1, m) / m for i, m in zip(need, k)])
        rn, xn = place(new); order = np.argsort(np.r_[s, new], kind="stable")
        s, r, xy = np.r_[s, new][order], np.r_[r, rn][order], np.vstack([xy, xn])[order]
    ok = r >= r_in; idx = np.flatnonzero(np.diff(np.r_[0, ok.astype(int), 0]))
    return [xy[a:b] for a, b in zip(idx[::2], idx[1::2]) if b - a > 1], not ok.all()


def window(width, ex, ey):
    """Page rectangle in M; the hole sits at fractions (ex, ey) from the left and the bottom."""
    h = width * 180 / 267
    return (-ex * width, -ey * h, (1 - ex) * width, (1 - ey) * h)


def on_page(q, b, scale, step=0.05):
    """Points every `step` mm along strokes, in mm, those inside the page only."""
    out = []
    for p in q:
        p = densify(p * scale, step); k = (p[:, 0] > b[0] * scale) & (p[:, 0] < b[2] * scale) & (p[:, 1] > b[1] * scale) & (p[:, 1] < b[3] * scale)
        out.append(p[k])
    return np.vstack(out)


def ruling(fans, d0, d1, gap, draw, b, scale, share=0.05):
    """Tip distances of the chevrons, one list for every fan. The painted step at d is the one that brings neighbours to `gap`
    mm apart on the page at their tightest (all but `share` of their length is wider), measured on trial pairs of chevrons."""
    grid = np.r_[np.linspace(d0, 12, 14), np.geomspace(13.5, d1, 16)]; need = np.full((len(fans), len(grid)), np.nan)
    for i, (mid, half) in enumerate(fans):
        for j, d in enumerate(grid):
            e = 0.03 * d ** 0.5; P, Q = (on_page(draw(x, mid, half, 0.3)[0], b, scale) for x in (d, d + e))
            if len(P) < 300 or len(Q) < 300: continue
            need[i, j] = gap * e / np.quantile(cKDTree(Q).query(P)[0], share)
    worst = np.nanmax(np.where(np.isfinite(need), need, 0), axis=0); ok = worst > 0
    k = np.array([1, 2, 1]) / 4; law = np.interp(grid, grid[ok], worst[ok]); law = np.convolve(np.pad(law, 1, mode="edge"), k, "valid")
    out = [d0]
    while out[-1] < d1: out.append(out[-1] + float(np.interp(out[-1], grid, law)))
    return out


def piece(incl=60, T=100, fans=((62, 54), (242, 54)), gap=0.48, d0=0.45, d1=60.0, width=40, ex=0.373, ey=0.46, r_in=2.07, tol=0.12, share=0.06):
    inc = np.radians(incl); b = window(width, ex, ey); box = (b[0] - 1, b[1] - 1, b[2] + 1, b[3] + 1); scale = 267 / width
    draw = lambda d, mid, half, tol: chevron(d, np.radians(mid), np.radians(half), T, inc, scale, box, r_in, tol)
    blue, black = [], []; steps = ruling(fans, d0, d1, gap, draw, b, scale, share)
    for mid, half in fans:
        for d in steps:
            p, fell = draw(d, mid, half, tol)
            (blue if fell else black).extend(p)
    return {"layers": [("still in orbit", BLACK, black), ("falling in", BLUE, blue)], "bounds": b}
