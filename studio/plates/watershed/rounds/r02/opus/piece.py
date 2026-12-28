"""LIGHT STANDS STILL, round 2: the chalice.

A block of spacetime (flat space x, y across, Painleve-Gullstrand time up) is sawn in half through r = 0.
Front face: histories of outward-aimed light on the full diameter. Top face: the same light as circles, now.
Each escaping flash is one stroke: up the face, round the far half of its circle, down the other side.
Each trapped flash is one closed arch through r = 0. The bare paper between them is r = 2, opened by time."""
import sys
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
from physics import G_out, outgoing_ray, T_crash
from lens import BLACK, RED

W, H = 267.0, 180.0
P = dict(kx=42.0, ax=64.0, edge=114.0, sin_e=0.375, gap=5.4, d_out=0.50, d_in=0.50)


def clip(q):
    """Pieces of polyline q inside the frame, with exact end points on it."""
    a, d = q[:-1], np.diff(q, axis=0)
    t0, t1 = np.zeros(len(a)), np.ones(len(a))
    for ax, lim in ((0, W), (1, H)):
        with np.errstate(divide="ignore", invalid="ignore"):
            u, v = -a[:, ax] / d[:, ax], (lim - a[:, ax]) / d[:, ax]
        flat = d[:, ax] == 0; ins = (a[:, ax] >= 0) & (a[:, ax] <= lim)
        lo = np.where(flat, np.where(ins, 0, 2), np.minimum(u, v)); hi = np.where(flat, np.where(ins, 1, -1), np.maximum(u, v))
        t0, t1 = np.maximum(t0, lo), np.minimum(t1, hi)
    ok = t1 > t0; out, cur = [], None
    for i in np.flatnonzero(ok):
        p, r = a[i] + t0[i] * d[i], a[i] + t1[i] * d[i]
        if cur is not None and t0[i] == 0 and np.allclose(cur[-1], p, atol=1e-9): cur.append(r)
        else:
            if cur: out.append(np.array(cur))
            cur = [p, r]
    if cur: out.append(np.array(cur))
    return [c for c in out if np.hypot(*np.diff(c, axis=0).T).sum() > 1.2]


def radius_at(r0, T):
    return brentq(lambda r: G_out(r) - G_out(r0) - T, r0, r0 + T + 1, xtol=1e-12)


def piece(**kw):
    p = {**P, **kw}; kx, ax, s = p["kx"], p["ax"], p["sin_e"]
    T1 = T_crash(2 - p["gap"] / 2 / kx)                             # the top face is the instant the last trapped flash dies
    kT = p["edge"] / T1
    v = lambda r: 1 - np.sqrt(2 / r)
    perp = lambda r: kx / np.hypot(1, v(r) * kx / kT)               # mm across the lines per unit of r, on the face
    black, red = [], []
    r0 = 2 + p["gap"] / 2 / kx
    while True:                                                     # escaping light
        r1 = radius_at(r0, T1)
        if r0 * kx > max(ax, W - ax): break
        ray = outgoing_ray(r0, r1, 500)
        R = np.column_stack([ax + kx * ray[:, 0], kT * ray[:, 1]])
        a = np.linspace(0, np.pi, 1400)
        top = np.column_stack([ax + kx * r1 * np.cos(a), p["edge"] + s * kx * r1 * np.sin(a)])
        L = np.column_stack([2 * ax - R[::-1, 0], R[::-1, 1]])
        black += clip(np.vstack([R, top[1:-1], L]))
        # one law: d mm at the tightest place of the stroke (its foot, or the far side of its circle)
        r0 += p["d_out"] / min(perp(r0), s * kx * v(r1) / v(r0))
    r0 = 2 - p["gap"] / 2 / kx
    while r0 * kx > 1.5:                                            # trapped light
        ray = outgoing_ray(r0, 0, 400)
        R = np.column_stack([ax + kx * ray[:, 0], kT * ray[:, 1]])
        red += clip(np.vstack([R, np.column_stack([2 * ax - R[-2::-1, 0], R[-2::-1, 1]])]))
        r0 -= p["d_in"] / perp(r0)
    black = [q if i % 2 else q[::-1] for i, q in enumerate(black)]
    print(f"T1 {T1:.2f}  kT {kT:.2f}  mouth radius {radius_at(2+p['gap']/2/kx, T1)*kx:.1f} mm  black {len(black)} red {len(red)}")
    return {"layers": [("light that leaves", BLACK, black), ("light that does not", RED, red)], "bounds": (0, 0, W, H)}
