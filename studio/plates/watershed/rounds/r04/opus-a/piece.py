"""LIGHT STANDS STILL, round 4 (opus-a): "The Stone". r03/fable's falling lamp made solid: the shells of light that leave are cut
open like a stone, and the light that cannot leave lies whole inside them, on bare paper. See NOTES.md."""
import sys
from pathlib import Path
import numpy as np
import contourpy
from matplotlib.path import Path as MPath
from scipy.interpolate import CubicSpline
from scipy.spatial import cKDTree
sys.path.insert(0, str(Path(__file__).resolve().parent))
from lens import *
from ripples import fronts, G_rain

W, H = 267.0, 180.0
P = dict(k=52.4, left=0.0, ox=0.0, oy=0.0, rot=20.0, T=1.75,   # mm per M; page place of r = 0; fall axis on the page (deg); time since the lamp crossed
         tilt=36.0, side=0.0,                         # viewer leans this far from square-on, towards this direction in the cut plane (deg from the axis)
         r_in=2.40, r_max=3.6, d=1.6,                  # black fronts on the axis (M) and their step (mm)
         rise=1.0,                                     # height of a front above the ball's mid plane (M) per M of time since its flash
         r_red=1.75, red="ring", n_red=76, pole=68.0, roll=60.0, d_bowl=1.9, edge=0.35, edge_bowl=0.1)


def smooth(q, h=0.3):
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(q, axis=0).T))]; m = np.r_[True, np.diff(s) > 1e-9]
    return CubicSpline(s[m], q[m])(np.linspace(0, s[-1], max(int(s[-1] / h), 12) + 1))


def runs_of(keep, q):
    i = np.flatnonzero(np.diff(np.r_[0, keep.astype(int), 0]))
    return [q[a:b] for a, b in zip(i[::2], i[1::2]) if b - a > 4]


class View:
    """Orthographic. World: x along the fall axis, y across it, h out of the cut plane; units of M; page in mm."""
    def __init__(s, c):
        s.c = c; s.t, s.p, s.rot = np.radians([c["tilt"], c["side"], c["rot"]])
        s.eye = np.array([np.sin(s.t) * np.cos(s.p), np.sin(s.t) * np.sin(s.p), np.cos(s.t)])

    def page(s, X):
        x, y, h = X[..., 0], X[..., 1], X[..., 2]; c, S = np.cos(s.p), np.sin(s.p); u, w = x * c + y * S, -x * S + y * c
        u = u * np.cos(s.t) - h * np.sin(s.t); r = s.rot + s.p
        return np.stack([u * np.cos(r) - w * np.sin(r), u * np.sin(r) + w * np.cos(r)], -1) * s.c["k"] + [s.c["ox"], s.c["oy"]]


class Body:
    """The closed surface one flash really is: its front swept about the fall axis, lifted by h0."""
    def __init__(b, f, view, h0=0.0, m=721):
        f = smooth(f, 0.004); g = np.gradient(f, axis=0); n = np.column_stack([g[:, 1], -g[:, 0]]); n /= np.linalg.norm(n, axis=1)[:, None]
        if n[np.argmax(f[:, 1]), 1] < 0: n = -n
        ph = np.linspace(0, 2 * np.pi, m); b.f = f
        b.s = np.r_[0, np.cumsum(np.hypot(*np.diff(f, axis=0).T))]
        b.X = np.stack([np.repeat(f[:, :1], m, 1), f[:, 1:] * np.cos(ph), f[:, 1:] * np.sin(ph) + h0], -1)
        b.face = n[:, :1] * view.eye[0] + n[:, 1:] * (np.cos(ph) * view.eye[1] + np.sin(ph) * view.eye[2])
        b.q = view.page(b.X); b.lit = b._level(b.face, 0.0)                      # the edge of the body, exact: where it turns away
        b.lit = [smooth(p) for p in b.lit if len(p) > 200]

    def _level(b, F, z):
        out = []
        for l in contourpy.contour_generator(z=F).lines(z):
            j, i = l.T; a, c = np.floor(i).astype(int).clip(0, len(b.f) - 2), np.floor(j).astype(int).clip(0, b.X.shape[1] - 2)
            u, w = (i - a)[:, None], (j - c)[:, None]; g = lambda A: A[a, c] * (1 - u) * (1 - w) + A[a + 1, c] * u * (1 - w) + A[a, c + 1] * (1 - u) * w + A[a + 1, c + 1] * u * w
            out.append(g(b.q))
        return out

    def lines(b, F, levels, edge):
        """Level curves of F on the side that faces the viewer; each runs until the body turns away (kept `edge` mm inside its drawn edge)."""
        keepF = np.where(b.face > 0, 1.0, -1.0); T = cKDTree(np.vstack(b.lit)); out = []
        for z in levels:
            for l in contourpy.contour_generator(z=F).lines(z):
                j, i = l.T; ia, ja = np.rint(i).astype(int), np.rint(j).astype(int)
                a, c = np.floor(i).astype(int).clip(0, len(b.f) - 2), np.floor(j).astype(int).clip(0, b.X.shape[1] - 2); u, w = (i - a)[:, None], (j - c)[:, None]
                q = b.q[a, c] * (1 - u) * (1 - w) + b.q[a + 1, c] * u * (1 - w) + b.q[a, c + 1] * (1 - u) * w + b.q[a + 1, c + 1] * u * w
                ok = (b.face[ia, ja] > 0) & (T.query(q)[0] > edge)
                if len(q) < 8: continue
                if not ok.all() and np.hypot(*(q[0] - q[-1])) < 0.5: k = np.flatnonzero(~ok)[0]; q, ok = np.roll(q[:-1], -k, 0), np.roll(ok[:-1], -k)
                out += [smooth(p) for p in runs_of(ok, q) if T.query(p)[0].max() > 0.9]              # a slice that only grazes the edge is the edge
        return out

    def covers(b):
        e = max(b.lit, key=len); return MPath(e).contains_points


def piece(**kw):
    c = dict(P, **kw); v = View(c)
    Rs = np.arange(c["r_max"], c["r_in"] - 1e-6, -c["d"] / c["k"])
    F, r0 = fronts(np.r_[Rs, c["r_red"]], c["T"], ds=0.015); F = [f[0] for f in F]; te = G_rain(r0) - G_rain(2.0)
    up = c["rise"] * (te[-1] - te); red = Body(F[-1], v)
    if c["red"] == "ring": ball = red.lines(np.repeat(red.s[:, None], red.X.shape[1], 1), np.linspace(0, red.s[-1], c["n_red"] + 1)[1:-1], c["edge"])
    else:
        a, r = np.radians([c["pole"], c["roll"]]); e = v.eye; e1 = np.cross([0, 0, 1.0], e); e1 /= np.linalg.norm(e1); e2 = np.cross(e, e1)
        m = np.cos(a) * e + np.sin(a) * (np.cos(r) * e1 + np.sin(r) * e2); Z = red.X @ m
        ball = red.lines(Z, np.linspace(Z.min(), Z.max(), c["n_red"] + 2)[1:-1], c["edge"])
    ball += red.lit; hidden = red.covers(); black = []; T = cKDTree(np.vstack(red.lit))
    for f, h in zip(F[:-1], up):
        q = np.vstack([f[::-1], f[1:] * [1, -1]]) if abs(f[0, 1]) < 1e-9 else np.vstack([f, f[::-1] * [1, -1]])
        q = smooth(v.page(np.column_stack([q, 0 * q[:, 0] + h])))
        black += runs_of(~hidden(q) & (T.query(q)[0] > 0.45), q)
    b = Body(F[0], v, up[0]); top = F[0][:, 1].max(); q0 = v.page(np.column_stack([np.vstack([F[0], F[0][::-1] * [1, -1]]), np.full(2 * len(F[0]), up[0])]))
    st = c["d_bowl"] / (top * c["k"]); ph = np.arccos(np.clip(np.cos(v.t) + st * np.arange(1, 400), 0, 1)); ph = v.t - ph[ph > 0]    # even steps on the page ...
    ph = np.r_[ph, np.arange(ph[-1] + (ph[-1] - ph[-2]), np.pi / 2, ph[-1] - ph[-2])]                                              # ... then even steps round the keel
    bowl = b.lines(b.X[..., 2] - up[0], np.sort(-top * np.sin(ph)), c["edge_bowl"])
    low = b.X[..., 2] - up[0]; near = cKDTree(b.q[(low < 0) & (abs(b.face) < 0.03)]); inside = MPath(q0).contains_points
    rim = [p for q in b.lit for p in runs_of(~inside(q) & (near.query(q)[0] < 1.0), q)]
    if c.get("info"): print(len(F), up[[0, -2]], [len(x) for x in red.lit], [len(x) for x in b.lit])
    allb = np.vstack(black + bowl + rim + ball); lo, hi = allb.min(0), allb.max(0)
    if c.get("info"): print("size", hi - lo, "ball", red.lit[0].min(0) - lo, red.lit[0].max(0) - lo)
    at = np.array([c["left"], (H - hi[1] - lo[1]) / 2 + 0.0]) - [lo[0], 0]                                 # whole form on the sheet, centred in height
    black, bowl, rim, ball = ([q + at for q in L] for L in (black, bowl, rim, ball))
    return {"layers": [("light that leaves", BLACK, black + bowl + rim), ("light that does not", RED, ball)], "bounds": (0, 0, W, H)}
