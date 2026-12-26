"""LIGHT STANDS STILL, round 6 (opus-a). Two flashes a hair apart, one just outside the horizon, one just inside, in three
dimensions: the page plane is space, height is time. Every line is a wavefront of one flash at one moment. Black: the part of
the outer flash that escapes. Red: the inner flash, whole, until it shuts on r = 0. See NOTES.md; claims are checked in check.py."""
import sys
from pathlib import Path
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq
from scipy.spatial import cKDTree
from scipy.ndimage import gaussian_filter, gaussian_filter1d, minimum_filter
from contourpy import contour_generator
from PIL import Image, ImageDraw
sys.path.insert(0, str(Path(__file__).resolve().parent))
from lens import *
from cone import cone, rays
from physics import G_out

W, H = 267.0, 180.0
P = dict(rb=2.035, rr=1.978,                      # where the two flashes go off (M)
         elev=63.0, azim=20.0, kT=0.35,           # view; height of T = 1 M in units of r = 1 M
         k=38.3, ox=94.7, oy=-6.0,                # mm per M; page place of r = 0, T = 0
         T1=34.0, Te=17.5,
         tick=((12, 14.5, 17, 20, 25), (0.335, 0.215, 0.165, 0.135, 0.095)),       # black: time between fronts, against time (M)
         dr=1.0, pr=0.35, last=0.35,             # red: step on paper between fronts where light hangs; how it widens as light speeds up; the last one
         gap=0.45, meet=0.06, lgap=(0.405, 0.46), touch=(0.30, 0.32), tol=0.12, ends=0.3)       # see close_in; ends: red stops this close to the black lip
PX = 0.06


def escape_angle(r0):
    """Widest direction (lamp frame, from straight out) that still escapes: impact parameter L/E = 3 sqrt(3)."""
    return brentq(lambda a: r0 * np.sin(a) / (1 - np.sqrt(2 / r0) * np.cos(a)) - 27 ** 0.5, 1e-9, np.arccos(np.sqrt(2 / r0)))


def arclen(q): return np.r_[0, np.cumsum(np.hypot(*np.diff(q[:, :2], axis=0).T))]


def runs_of(v):
    f = np.flatnonzero(np.diff(np.r_[0, v.astype(int), 0])); return list(zip(f[::2], f[1::2]))


class TopMost:
    """Page raster of the greatest T (= nearest to the eye) of an opaque sheet given as F: (lines, points, 2), T same leading shape."""
    def __init__(self, F, T):
        im = Image.new("F", (int(W / PX) + 1, int(H / PX) + 1), -1e9); d = ImageDraw.Draw(im); T = np.broadcast_to(T, F.shape[:2])
        q = np.stack([F[:-1, :-1], F[:-1, 1:], F[1:, 1:], F[1:, :-1]], axis=2).reshape(-1, 4, 2); t = ((T[:-1, :-1] + T[1:, 1:]) / 2).ravel()
        on = (q[..., 0].max(1) > 0) & (q[..., 0].min(1) < W) & (q[..., 1].max(1) > 0) & (q[..., 1].min(1) < H); q, t = q[on], t[on]
        for i in np.argsort(t, kind="stable"): d.polygon([tuple(p) for p in q[i] / PX], fill=float(t[i]))
        self.a = minimum_filter(np.asarray(im), 5)                   # 0.15 mm in favour of what is seen, so that lines reach the edge
    def at(self, q):
        i = np.rint(q / PX).astype(int); ok = (i >= 0).all(1) & (i[:, 0] < self.a.shape[1]) & (i[:, 1] < self.a.shape[0])
        out = np.full(len(q), -1e9); out[ok] = self.a[i[ok, 1], i[ok, 0]]; return out


def even_steps(q, t, h):
    d = arclen(q); m = np.r_[True, np.diff(d) > 1e-9]; e = np.linspace(0, d[-1], max(int(d[-1] / h), 2) + 1)
    return np.column_stack([np.interp(e, d[m], q[m, i]) for i in (0, 1)]), np.interp(e, d[m], t[m])


def close_in(p, edges, lines, c, pen, run=2.4):
    """The parts of the front p with room beside the edges of the sheet and the other fronts. Where it closes in on one it goes on until it
    meets it (an edge: c['meet'] mm between centres; a front: c['touch'], the inks touch), or for `run` mm if it closes too slowly."""
    e = cKDTree(np.vstack(edges)).query(p)[0]; l = cKDTree(np.vstack(lines)).query(p)[0] if lines else np.full(len(p), 9.0)
    n = int(run / 0.08); out = []; done = 0; ok = (e > c["meet"]) & (l > c["touch"][pen])
    for a, b in runs_of((e >= c["gap"]) & (l >= c["lgap"][pen])):
        if (b - a) * 0.08 < 3.0: continue
        a0, b0 = a, b
        while a0 > max(done, a - n) and ok[a0 - 1]: a0 -= 1
        while b0 < min(len(p), b + n) and ok[b0]: b0 += 1
        out.append(p[a0:b0]); done = b0
    return out


def by_halves(n):
    """0..n-1 counted from the last: every 4th first, then the ones halfway between, and so on."""
    return sorted(range(n), key=lambda i: (-min(((n - 1 - i) & -(n - 1 - i)) or 4, 4), i))


def piece(**kw):
    c = dict(P, **kw); a, e, k = np.radians(c["azim"]), np.radians(c["elev"]), c["k"]
    def page(x, y, T):
        return np.stack([(x * np.cos(a) - y * np.sin(a)) * k + c["ox"],
                         ((x * np.sin(a) + y * np.cos(a)) * np.sin(e) + T * c["kT"] * np.cos(e)) * k + c["oy"]], axis=-1)
    def fan(r0, al, T):
        u, inv = np.unique(np.abs(al), return_inverse=True); F = np.empty((len(al), len(T), 2)); R = rays(r0, u, T[-1])
        for i, (j, s) in enumerate(zip(inv, np.sign(al) + (al == 0))):
            w = R[j]; m = np.r_[True, np.diff(w[:, 2]) > 1e-12]; q = PchipInterpolator(w[m, 2], w[m, :2])(np.minimum(T, w[-1, 2])); F[i] = page(q[:, 0], s * q[:, 1], T)
        return F
    def front(r0, Ts, n=600):
        """The whole wavefront of a flash at each time, closed: (len(Ts), 2n+1, 2) page points."""
        F = np.empty((len(Ts), 2 * n + 1, 2))
        for i, (T, h) in enumerate(zip(Ts, cone(r0, Ts, 0.02))):
            d = arclen(h); m = np.r_[True, np.diff(d) > 1e-9]; q = PchipInterpolator(d[m], h[m])(np.linspace(0, d[-1], n + 1)) if m.sum() > 2 else np.repeat(h[:1], n + 1, 0)
            q = np.vstack([q[::-1], q[1:] * [1, -1]]); F[i] = page(q[:, 0], q[:, 1], T)
        return F
    on = lambda F: (F[..., 0] > 0) & (F[..., 0] < W) & (F[..., 1] > 0) & (F[..., 1] < H)
    ab = escape_angle(c["rb"]); life = -G_out(c["rr"]); T = np.arange(0, c["T1"], 0.02)

    # the two sheets as opaque surfaces
    (h, al), = cone(c["rb"], [c["Te"]], 0.01, angles=True); d = arclen(h); top = np.interp(ab, al, d)
    x = np.linspace(-top, top, 401); ang = np.interp(np.abs(x), d, al) * np.sign(x); ang[0], ang[-1] = -ab, ab
    B = fan(c["rb"], ang, T); blk = TopMost(B[:, ::4], T[::4])
    r = 2 - np.geomspace(2 - c["rr"], 2 - 1e-4, 6000); Tr = G_out(r) - G_out(c["rr"])          # the ray aimed straight out, to its end
    fine = np.unique(np.r_[np.arange(0.05, life, 0.05), np.interp(np.linspace(1.6, 0.03, 60), r[::-1], Tr[::-1])])
    S = front(c["rr"], fine); red_ = TopMost(S[:, ::2], fine[:, None])
    hide_b = lambda q, t: (t < blk.at(q) - 0.5) | (t < red_.at(q))

    # black: its front, from one of the two last rays that still escape (L/E = 3 sqrt 3) to the other. It ends on those rays.
    edges = [q[m0:m1] for q in (B[0], B[-1]) for m0, m1 in runs_of(on(q) & ~hide_b(q, T)) if m1 - m0 > 10]
    black, ticks = [], [0.1]
    while ticks[-1] < c["T1"] - 0.4: ticks.append(ticks[-1] + np.interp(ticks[-1], *c["tick"]))
    ticks = np.array(ticks)
    for t0 in ticks[by_halves(len(ticks))]:
        j = int(t0 / 0.02); f = t0 / 0.02 - j; q, t = even_steps(B[:, j] * (1 - f) + B[:, j + 1] * f, np.full(len(B), t0), 0.08)
        v = on(q) & (t >= blk.at(q) - c["tol"]) & (t >= red_.at(q))
        for m0, m1 in runs_of(v):
            if arclen(q[m0:m1])[-1] > 1.5: black += close_in(q[m0:m1], edges, black, c, 0)
    black = edges + black; lip = cKDTree(np.vstack(edges))

    # red: whole fronts of the caught flash, a solid. First its outline and the line along which its
    # near half turns under, up to the last light at r = 0
    def cut(q):
        v = (blk.at(q) < -1) & (lip.query(q)[0] > c["ends"]) & (q[:, 1] > np.vstack(edges)[:, 1].min()); j = np.flatnonzero(~v)
        if len(j) and np.hypot(*(q[0] - q[-1])) < 1: q = np.vstack([q[j[0]:-1], q[:j[0] + 1]]); v = np.r_[v[j[0]:-1], v[:j[0] + 1]]
        return [q[s0:s1] for s0, s1 in runs_of(v) if arclen(q[s0:s1])[-1] > 5]
    im = gaussian_filter((red_.a > -1).astype(float), 3); edge = max(contour_generator(z=im).lines(0.5), key=len)[::3] * PX
    near = TopMost(S[:, S.shape[1] // 2::4], fine[:, None]); pole = page(0.0, 0.0, life); rows = np.arange(0, int(pole[1] / PX)); g = (near.a[rows] > -1).any(1)
    fold = np.vstack([np.column_stack([gaussian_filter1d((near.a[rows[g]] > -1).argmax(1) * PX, 30, mode="nearest"), rows[g] * PX])[::4], pole])
    u = np.clip(1 - (pole[1] - fold[:, 1]) / 12.0, 0, 1); fold[:, 0] += u * u * (3 - 2 * u) * (pole[0] - fold[-2, 0])          # its last 12 mm run into the end point
    sides, red = cut(edge) + cut(fold), []
    v = np.hypot(np.gradient(r, Tr) * np.sin(e), c["kT"] * np.cos(e)) * k; m = np.r_[0, np.cumsum(np.diff(Tr) * v[1:] / (c["dr"] * (v[1:] / v[0]) ** c["pr"]))]
    ticks = np.interp(np.arange(m[-1] - c["last"], 0, -1)[::-1], m, Tr); R = front(c["rr"], ticks, 1200);
    for i in by_halves(len(ticks)):
        q, t = even_steps(R[i], np.full(len(R[i]), ticks[i]), 0.08); lp = lip.query(q)[0]
        v = ~((t < red_.at(q) - 0.12) | (t < blk.at(q)) | (lp < c["ends"]))
        if not v.all(): j = np.flatnonzero(~v)[0]; q = np.vstack([q[j:-1], q[:j + 1]]); v = np.r_[v[j:-1], v[:j + 1]]
        for s0, s1 in runs_of(v):
            if arclen(q[s0:s1])[-1] > 1.5: red += close_in(q[s0:s1], sides, red, c, 1)
    red = sides + red
    print("fronts", len(ticks), "strokes", len(black), len(red))
    return {"layers": [("light that leaves", BLACK, black), ("light that does not", RED, red)], "bounds": (0, 0, W, H)}
