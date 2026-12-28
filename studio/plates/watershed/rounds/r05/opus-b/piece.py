"""LIGHT STANDS STILL, round 5 (opus-b): "Two Threads". See NOTES.md."""
import sys
from pathlib import Path
import numpy as np
from PIL import Image, ImageDraw
from scipy.interpolate import PchipInterpolator
from contourpy import contour_generator
from scipy.ndimage import grey_dilation, gaussian_filter, gaussian_filter1d
sys.path.insert(0, str(Path(__file__).resolve().parent))
from lens import *
from light import shoot, escape_aim
from weave import Weave, clip, ease, mend, order, runs_of, tour

W, H, h, px = 267.0, 180.0, 0.2, 0.15             # sheet inside the margins; step along a line; hidden-line raster (mm)
P = dict(rb=2.035, rr=1.975, elev=62.0, azim=2.0, kT=0.18, k=32.5, ox=94.8, oy=41.0,
         nb=290, Te=15.0, Tb=45.0, db=(0.6, 0.75), Dr=0.475, dr=(0.57, 0.85), fill=0.66, halo=0.9, reach=5.2, rreach=4.0, own=1.2, least=14.0, both=20.0)


class View:
    """From above at elev degrees; x' to the right, time up. mm on the page."""
    def __init__(s, c): s.a, s.e, s.c = np.radians(c["azim"]), np.radians(c["elev"]), c
    def __call__(s, x, y, T):
        c = s.c; u = x * np.cos(s.a) - y * np.sin(s.a); v = x * np.sin(s.a) + y * np.cos(s.a)
        return c["k"] * u + c["ox"], c["k"] * (v * np.sin(s.e) + T * c["kT"] * np.cos(s.e)) + c["oy"]


def facing(X, Y):
    """Sign of the page area element of a sheet X[time, ray]: it flips where the sheet turns its other side to us."""
    g = np.gradient; return g(X, axis=1) * g(Y, axis=0) - g(X, axis=0) * g(Y, axis=1)


def rings(r0, Ts, see, m=1300, stop=True):
    """The wavefronts of a flash at the times Ts as closed page curves through r = 0 once light has got there."""
    a = np.r_[np.geomspace(1e-9, 0.2, m), np.linspace(0.2, np.pi, m)[1:]]; a = np.r_[-a[::-1], 0, a]; Q, _ = shoot(r0, a, np.r_[0, Ts])
    for T, q in zip(Ts, Q[1:]):
        bad = ~np.isfinite(q[:, 0]) | (stop & (q[:, 1] * np.sign(a) < -1e-9) & (q[:, 0] < 0))       # beyond the axis behind the hole
        up, dn = np.flatnonzero(bad & (a > 0)), np.flatnonzero(bad & (a < 0))
        q = q[(dn[-1] + 1 if len(dn) else 0):(up[0] if len(up) else len(q))]
        if len(q) > 2:
            if len(up) and np.hypot(*q[-1]) < 1.5: q = np.vstack([[0, 0], q])
            yield T, np.column_stack(see(q[:, 0], q[:, 1], T))


def covered(rs, inside):
    """Height map of a solid made of stacked rings: latest time whose ring covers (inside) or misses (not inside) each page point."""
    n, m = int(H / px) + 1, int(W / px) + 1; M = np.full((n, m), -1.0, np.float32)
    for T, q in rs:
        im = Image.new("1", (m, n)); ImageDraw.Draw(im).polygon([tuple(t) for t in q / px], fill=1); g = np.asarray(im)
        M[g if inside else ~g] = T
    return M


def outline(rs, z=4):
    """The edge of everything the rings cover, traced on an antialiased mask (z x z samples per raster cell)."""
    n, m = int(H / px) + 1, int(W / px) + 1; im = Image.new("1", (m * z, n * z)); d = ImageDraw.Draw(im)
    for _, q in rs: d.polygon([tuple(t) for t in q / px * z], fill=1)
    g = np.asarray(im).reshape(n, z, m, z).mean((1, 3)); e = max(contour_generator(z=gaussian_filter(g, 1.5)).lines(0.5), key=len)[:-1] * px + px / 2
    e = gaussian_filter1d(e, 0.8 / px, axis=0, mode="wrap"); return np.vstack([e, e[:1]])


def sheet(X, Y, T, ok):
    """Height map of an open sheet X[time, ray]: the latest time drawn over each page point (-1: nothing there)."""
    im = Image.new("F", (int(W / px) + 1, int(H / px) + 1), -1.0); d = ImageDraw.Draw(im)
    f = ok[:-1, :-1] & ok[1:, :-1] & ok[:-1, 1:] & ok[1:, 1:] & np.isfinite(X[1:, 1:] + X[1:, :-1])
    P = np.stack([X, Y], -1) / px; on = (P > -200).all(-1) & (P[..., 0] < W / px + 200) & (P[..., 1] < H / px + 200); f &= on[:-1, :-1] | on[1:, 1:]
    for i, j in zip(*np.nonzero(f)): d.polygon([*map(tuple, (P[i, j], P[i, j + 1], P[i + 1, j + 1], P[i + 1, j]))], fill=float(T[i]))
    return np.asarray(im)


def at(M, X, Y):
    """Look the map M up at page points (nothing is drawn beyond the frame)."""
    k = np.isfinite(X) & (X > 0) & (X < W) & (Y > 0) & (Y < H); out = np.full(X.shape, -1.0)
    out[k] = M[(Y[k] / px).astype(int), (X[k] / px).astype(int)]; return out


def disc(r): i = np.arange(-int(r / px), int(r / px) + 1); return np.hypot(*np.meshgrid(i, i)) <= r / px


def curve(X, Y, ok):
    """One ray on the page, h mm between points, with its visible flag."""
    d = np.r_[0, np.cumsum(np.hypot(np.diff(X), np.diff(Y)))]; m = np.r_[True, np.diff(d) > 1e-7]
    s = np.r_[np.arange(0, d[-1], h), d[-1]]
    return PchipInterpolator(d[m], np.column_stack([X, Y])[m])(s), np.interp(s, d, ok.astype(float)) > 0.5


_cache = {}


def sheets(c):
    key = tuple(c[k] for k in ("rb", "rr", "elev", "azim", "kT", "k", "ox", "oy", "nb", "Te", "Tb", "Dr", "halo"))
    if key in _cache: return _cache[key]
    see = View(c)
    # black: the rays of the outer flash that escape, evenly spaced on its wavefront of time Te
    a = escape_aim(c["rb"]) * (1 - np.geomspace(1, 1e-9, 2500)); q, _ = shoot(c["rb"], a, np.array([0, c["Te"]])); e = []
    for s in (-1, 1):
        d = np.r_[0, np.cumsum(np.hypot(*np.diff(np.array(see(q[1, :, 0], s * q[1, :, 1], c["Te"])))))]
        e.append(np.interp(np.linspace(0, d[-1], c["nb"] + 1), d, a) * s)
    al = np.r_[e[0][::-1], e[1][1:]]; T = np.linspace(0, c["Tb"], 1300); q, _ = shoot(c["rb"], al, T)
    q[np.cumsum((q[..., 1] * np.sign(al) < -1e-9) & (q[..., 0] < 0), axis=0) > 0] = np.nan             # past the axis behind the hole
    BX, BY = see(q[..., 0], q[..., 1], T[:, None]); J = facing(BX, BY); s = np.sign(np.nanmedian(J)); bf = J * s > 0; TB = np.broadcast_to(T[:, None], BX.shape)
    # red: the inner flash, whole
    a = np.linspace(0, np.pi, 6001); _, E = shoot(c["rr"], a, np.array([0, 60.0])); 
    u = np.linspace(0, 1, 900)[:, None]
    def rays(ar):
        t = np.interp(np.abs(ar), a, E); T = t * (1 - (1 - u) ** 2.5); T[-1] += 1e-3; q, _ = shoot(c["rr"], ar, T); q[-1] = 0
        return (*see(q[..., 0], q[..., 1], T), T)
    x = np.geomspace(1e-7, np.pi, 1700); x = np.r_[-x[::-1], 0, x]; X, Y, T = rays(x)               # a fine fan: which parts show, how far apart
    rs = list(rings(c["rr"], np.arange(0.03, E.max(), 0.03), see, stop=False)); MR = covered(rs, True)
    show = (facing(X, Y) * s < 0) & (T >= at(MR, X, Y) - 0.5)
    gap = np.where(show[:, 1:] & show[:, :-1], np.hypot(np.diff(X, axis=1), np.diff(Y, axis=1)), 0).max(0)
    mu = np.r_[0, np.cumsum(np.minimum(gap, 3.0))]; n = int(mu[-1] / c["Dr"]) + 1
    ar = np.interp(np.linspace(0, mu[-1], n), mu, x)                                            # neighbours are at most Dr mm apart where they show
    RX, RY, TR = rays(ar); rf = (facing(RX, RY) * s < 0) & np.isfinite(RX)
    low = c["nb"]; ML = sheet(BX[::2, :low + 1], BY[::2, :low + 1], TB[::2, 0], bf[::2, :low + 1])       # the part that comes round in front
    on = lambda X, Y: (X > -3) & (X < W + 3) & (Y > -3) & (Y < H + 3)
    BV = on(BX, BY) & bf & (TB >= at(ML, BX, BY) - 0.4) & (TB >= at(MR, BX, BY) - 0.3)
    # two lines of the red solid for its rays to end on: its outline, and the seam where the near side ends (r = 0; lower down, the edge that hides r = 0)
    RE = outline(rs)
    RV = on(RX, RY) & rf & (TR >= at(MR, RX, RY) - np.where(ar < 0, 1.5, 0.6)) & (at(grey_dilation(ML, footprint=disc(c["halo"])), RX, RY) < 0)
    near = np.flatnonzero(ar < 0)[::-1]; last = [len(u) - 1 - np.argmax((rf & (TR >= at(MR, RX, RY) - 0.5))[::-1, i]) for i in near]
    RS = np.column_stack([RX[last, near], RY[last, near]]); RV[:, near] &= np.arange(len(u))[:, None] <= last      # the near side ends on the seam
    _cache[key] = (al, BX, BY, BV, ar, RX, RY, RV, RE, RS); return _cache[key]


def piece(**kw):
    c = dict(P, **kw); al, BX, BY, BV, ar, RX, RY, RV, RE, RS = sheets(c)
    def lay(X, Y, V, r, edges=(), start=0, fill=None):
        """Weave the rays X[time, ray]; they are laid outward from the ray `start`, coarse to fine on either side of it.
        The finest rays join at r[0] mm, coarser ones wider, up to r[1]; with `fill` the very finest only go in where there is room for them."""
        w = Weave(h); n = X.shape[1]; todo = []
        for e in edges: w.lay(curve(*e.T, np.ones(len(e)))[0], 0.5, reach=c["reach"]); w.rails.append(len(w.lines) - 1)
        for ids in (np.arange(start, n), np.arange(start, -1, -1)):
            if len(ids) > 1: o = order(len(ids)); todo += [(lev / o[-1][1], o[-1][1] - lev, ids[i]) for i, lev in o]
        for m, (_, up, i) in enumerate(sorted(todo, key=lambda t: t[0])):
            if m == 2 and not edges: w.rails = list(range(len(w.lines)))                         # the two last rays that get away edge the black sheet
            ok = np.isfinite(X[:, i]); q, v = curve(X[ok, i], Y[ok, i], V[ok, i])
            for a, b in runs_of(v):
                a, b = w.follow(q, a, b)
                d = r[0] + (r[1] - r[0]) * min((up - bool(fill)) / 4, 1.0) if up or not fill else fill
                w.lay(q[a:b], d, c["least"], c["reach"], box=(W, H), rreach=c["rreach"] if edges else None, own=c["own"], both=c["both"])
        rim = lambda p: min(*p, W - p[0], H - p[1]) < 0.01
        whole = lambda g: np.hypot(*np.diff(g, axis=0).T).sum() > (1.0 if rim(g[0]) and rim(g[-1]) else 7.0)      # no crumb of a fork that the frame cut off
        return tour([ease(g) for l in mend(w.lines, w.rails if edges else ())[0] for g in clip(l, W, H) if whole(g)])
    black = lay(BX, BY, BV, c["db"]); red = lay(RX, RY, RV, c["dr"], (RE, RS), start=int(np.argmin(np.abs(ar))), fill=c["fill"])
    return {"layers": [("light that leaves", BLACK, black), ("light that ends", RED, red)], "bounds": (0, 0, W, H)}
