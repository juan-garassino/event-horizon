"""LIGHT STANDS STILL, round 7 (opus-b): "The Pillar". Every line is the path of one light ray aimed straight outward.
Two directions of space and time as height (linear), seen from slightly above. Blue: light exactly on r = 2; it never
moves, so its paths are straight and upright and build a pillar. Black: light from just outside; it leaves the pillar and
runs to the frame, flash after flash. Red: light from just inside; it curls over and lands on r = 0. See NOTES.md."""
import sys
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
from lens import *
from physics import G_out

W, H = 267.0, 180.0
P = dict(cx=86.0, kx=30.0, kT=7.2, elev=27.0,      # axis (mm), mm per M across, mm per M of time, view
         eps=0.032, sred=0.60, rc=0.44, eye=7,     # inner flash: 2 - eps at T = 0; mm between rays at the last front rc; fronts from there to r = 0
         dT=8.0, first=-49.0, last=10.0, e0=0.03,  # outer flashes: at 2 + e0 at times first, first + dT, ...
         gap=0.56, blue=(0.75, 1.55), halo=0.55)


def split(q, ok):
    f = np.flatnonzero(np.diff(np.r_[0, ok.astype(int), 0]))
    return [q[a:b] for a, b in zip(f[::2], f[1::2]) if b - a > 4]


def fine(q, h=0.25):
    d = np.r_[0, np.cumsum(np.hypot(*np.diff(q, axis=0).T))]; t = np.linspace(0, d[-1], max(int(d[-1] / h), 8) + 1)
    return np.column_stack([np.interp(t, d, q[:, i]) for i in (0, 1)])


def crowded_run(p, tree, gap, h=0.25):
    near = np.isfinite(tree.query(p, distance_upper_bound=gap)[0]).astype(int)
    f = np.flatnonzero(np.diff(np.r_[0, near, 0])); return (f[1::2] - f[::2]).max() * h if len(f) else 0.0


def piece(**kw):
    c = dict(P, **kw); kx, kT, cx = c["kx"], c["kT"], c["cx"]; e = np.radians(c["elev"]); ce, se = np.cos(e), np.sin(e)
    page = lambda r, T, phi: np.column_stack([cx + kx * r * np.sin(phi), kT * T * ce - kx * r * np.cos(phi) * se])  # phi = 0 faces us

    # red: the inner flash as a solid dome of rays
    r = 2 - np.geomspace(1e-3, 2 - c["rc"], 3000); T = G_out(r) - G_out(2 - c["eps"])
    lean = (kx / kT) * (1 - np.sqrt(2 / r)) * se / ce                      # a point shows where cos(phi) > lean
    k = lean > -1; a = np.arccos(np.clip(lean[k], -1, 1))
    R = page(r[k], T[k], a); L = np.column_stack([2 * cx - R[:, 0], R[:, 1]])
    outline = [np.vstack([R, L[::-1]])]; rim = cKDTree(fine(outline[0]))         # where the dome turns away from us
    a = np.linspace(0, 2 * np.pi, 4001); ring = lambda q: page(q, G_out(q) - G_out(2 - c["eps"]), a)
    t = np.diff(ring(c["rc"]), axis=0); v = (ring(c["rc"] + 0.01) - ring(c["rc"]))[1:]      # along the last front; along the rays
    d = np.r_[0, np.cumsum(abs(t[:, 0] * v[:, 1] - t[:, 1] * v[:, 0]) / np.hypot(*v.T))]   # true distance between neighbours
    n = int(d[-1] / c["sred"])
    red = [p for p in outline]
    for phi in np.interp((np.arange(n) + 0.5) / n * d[-1], d, a):       # evenly spaced where they arrive
        q = fine(page(r, T, phi)); m = np.linspace(0, 1, len(q))
        l = np.r_[0, np.cumsum(np.hypot(*np.diff(page(r, T, phi), axis=0).T))]
        ok = np.cos(phi) > np.interp(m * l[-1], l, lean)
        red += split(q, ok & (rim.query(q)[0] > c["halo"]))
    for rho in np.linspace(c["rc"], 0.04, c["eye"]):              # the last fronts, closing on r = 0
        red.append(page(rho, G_out(rho) - G_out(2 - c["eps"]), np.linspace(0, 2 * np.pi, 200)))
    from matplotlib.path import Path as MP
    dome = MP(np.vstack([R, L[::-1]]))

    # blue: the far wall of the pillar r = 2, one upright line per ray
    xs, x, (s0, s1) = [], 0.0, c["blue"]; X = 2 * kx
    while x < X: xs.append(X - x); x += s0 + (s1 - s0) * (1 - ((X - x) / X) ** 2) ** 0.5
    xs = [v for v in xs if v > s1 / 2]; xs = np.r_[xs, 0, -np.array(xs)]
    blue = []
    y = np.arange(0, H + .1, 0.25)
    for v in xs:
        q = np.column_stack([np.full_like(y, cx + v), y]); blue += split(q, ~dome.contains_points(q) & (rim.query(q)[0] > c["halo"]))

    # black: far half of each outer flash; a later flash stands in front of an earlier one, the pillar in front of all
    flashes = np.arange(c["first"], c["last"] + .1, c["dT"]); rr = 2 + np.geomspace(1e-4, 14, 3000); G = G_out(rr) - G_out(2 + c["e0"])
    black = []
    for side in (1, -1):
        for j in range(len(flashes)):
            prof = lambda t0: page(rr, t0 + G, side * np.pi / 2)
            nxt = prof(flashes[j + 1]) if j + 1 < len(flashes) else None
            if nxt is not None:
                m = (nxt[:, 1] > -5) & (nxt[:, 1] < H + 5) & (abs(nxt[:, 0] - cx) < 230)
                lip = cKDTree(fine(nxt[m])) if m.sum() > 5 else None
            kept = None                                                    # rays of one flash never cross on the sheet
            for n, d in enumerate(np.r_[0, np.linspace(0.02, 1.5, 300)]):
                q = page(rr, flashes[j] + G, side * (np.pi / 2 + d)); off = (q[:, 0] - cx) * side
                w = (off > X) & (off < 235) & (q[:, 1] > -3) & (q[:, 1] < H + 3)
                if w.sum() < 5: continue
                q = fine(q[w]); off = (q[:, 0] - cx) * side
                ok = (off > X + c["halo"]) & (q[:, 0] > -1) & (q[:, 0] < W + 1) & (q[:, 1] > -1) & (q[:, 1] < H + 1)
                if nxt is not None:
                    ok &= q[:, 1] < np.interp(off, (nxt[:, 0] - cx) * side, nxt[:, 1])
                    if lip is not None: ok &= lip.query(q)[0] > c["halo"]   # a paper-thin rest under the petal in front
                got = [p for p in split(q, ok) if len(p) > 12]
                if kept is not None: got = [p for p in got if crowded_run(p, kept, c["gap"]) < 2.5]
                if got: black += got; kept = cKDTree(np.vstack(got))
    return {"layers": [("light that leaves", BLACK, black), ("light that stands still", BLUE, blue),
                       ("light that falls", RED, red)], "bounds": (0, 0, W, H)}
