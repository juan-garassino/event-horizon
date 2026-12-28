"""LIGHT STANDS STILL, round 3 (opus): "Landfall".

The sheet is turned: Painleve-Gullstrand time T runs left to right, radius r runs up, and the bottom frame IS r = 0.
Behind: the saw cut through the hole, a flat wall of outward-aimed light that escapes (black rays, r > 2).
In front: the last trapped flash as a solid. Its wavefronts are true circles at equal ticks of T (red), and it
comes down on r = 0. The horizon is the level seam between them, never drawn. The first black ray leaves
exactly at the top right corner."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
from physics import G_out, outgoing_ray, r_out, T_crash
from lens import BLACK, RED

W, H = 267.0, 180.0
P = dict(kx=40.0, seam=6.0, elev=12.0, tick=0.70, d=0.48, bar=7)


def crop(q):
    """The part of a rising ray inside the frame, ending exactly on it."""
    for ax, lim in ((0, W), (1, H)):
        k = np.flatnonzero(q[:, ax] > lim)
        if len(k):
            i = k[0]; t = (lim - q[i - 1, ax]) / (q[i, ax] - q[i - 1, ax])
            q = np.vstack([q[:i], q[i - 1] + t * (q[i] - q[i - 1])])
    return q


def piece(**kw):
    p = {**P, **kw}; kx = p["kx"]; eps = p["seam"] / 2 / kx
    e = np.radians(p["elev"]); se, te = np.sin(e), np.tan(e)
    K = W / float(G_out(H / kx) - G_out(2 + eps))          # page mm per M of time: first ray meets the corner
    v = lambda r: 1 - np.sqrt(2 / r)

    black, r0 = [], 2 + eps                                 # light that leaves, on the cut plane
    while r0 * kx < H - 1.1:
        black.append(crop(outgoing_ray(r0, H / kx + 0.5, 700)[:, ::-1] * [K, kx]))
        r0 += p["d"] / (kx / np.hypot(1, v(r0) * kx / K))   # d mm measured across the lines

    red, Tc = [], T_crash(2 - eps)                          # light that does not: circles, near side of a solid
    start = RB(eps) - 2; tip = K * Tc
    for T in np.arange(-1 + 1e-6, Tc, p["tick"] / K):
        r = float(r_out(T + 1, start))
        c = (kx * np.cos(e) / K) * v(r) * te                # visible where cos(phi) > dr/dZ tan(elev)
        a = np.pi if c <= -1 else np.arccos(c)
        f = np.linspace(0, a, 700)
        q = np.column_stack([K * T - kx * r * np.cos(f) * se, kx * r * np.sin(f)])
        q[:, 1] = np.maximum(q[:, 1], 0.01)
        q = q[(q[:, 0] >= 0) & ~((q[:, 0] > tip - 0.5) & (q[:, 1] < 0.6 * p["bar"]))]      # frame; the bar r = 0 stands in front
        if len(q) > 5: red.append(q)
    red += [np.array([[tip, y], [W, y]]) for y in 0.01 + 0.6 * np.arange(p["bar"])]
    red = [q if i % 2 else q[::-1] for i, q in enumerate(red)]
    black = [q if i % 2 else q[::-1] for i, q in enumerate(black)]
    print(f"K {K:.2f} mm/M  T_crash {Tc:.2f}  tip x {tip:.1f}  black {len(black)} red {len(red)}")
    return {"layers": [("light that leaves", BLACK, black), ("light that does not", RED, red)], "bounds": (0, 0, W, H)}


def RB(eps):
    """Radius of the trapped flash one unit of time before T = 0 (exact, by inverting the closed form)."""
    from scipy.optimize import brentq
    return brentq(lambda r: G_out(2 - eps) - G_out(r) - 1, 2 - eps, 2 - 1e-6, xtol=1e-13)
