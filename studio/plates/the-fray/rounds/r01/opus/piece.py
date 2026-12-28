"""The Fray, Direction B, opus r01: the rope as one opaque worldsheet that tears at L = 4M.

Time runs left to right. Every curve is an integrated worldline (data/physics.py) except the straight
bar lines, which are null generators of the horizon r = 2. The strip between neighbouring worldlines is the
real worldsheet of the dL values in between; it is opaque and hides what lies behind it, exactly.
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
import numpy as np
from scipy.ndimage import maximum_filter
from scipy.spatial import cKDTree
from physics import strand, ladder
from forms import *
from lens import *

W_, H_ = 267.0, 180.0
P = dict(S=9.0, pm=1.45, elev=28.0, az=110.0, T_left=217.5, axis=69.0, pairs=40, lo=1e-4, hi=1e-1,
         gap=0.66, sp=0.47, ramp=0.0, fine=8, inter=0.88, col=1.1, tear=2.0)
RES = 0.15                                                   # mm per depth-buffer pixel


class Buffer:
    """Dense depth buffer in page mm (the kit's HiddenLine grows surfaces by 1 px per call; this one does not)."""
    PAD = 4.0
    def __init__(self):
        self.nx, self.ny = int((W_ + 2 * self.PAD) / RES), int((H_ + 2 * self.PAD) / RES)
        self.z = np.full(self.nx * self.ny, np.inf); self.lenient = None
    def _ij(self, s):
        i = np.floor((s[:, 0] + self.PAD) / RES).astype(int); j = np.floor((s[:, 1] + self.PAD) / RES).astype(int)
        return i, j, (i >= 0) & (i < self.nx) & (j >= 0) & (j < self.ny)
    def strip(self, sa, da, sb, db):
        """Ruled strip between two curves with matched samples."""
        inn = lambda s: (s[:, 0] > -60) & (s[:, 0] < W_ + 60) & (s[:, 1] > -60) & (s[:, 1] < H_ + 60)
        ok = inn(sa) | inn(sb); sa, da, sb, db = sa[ok], da[ok], sb[ok], db[ok]
        if len(sa) < 2: return
        st_ = np.maximum(np.hypot(*np.diff(sa, axis=0).T), np.hypot(*np.diff(sb, axis=0).T))
        st_ = np.r_[0, np.cumsum(np.where(st_ > 40, 0, st_))]          # refine along the strip: no pinholes
        g = np.arange(0, st_[-1], 0.7 * RES); u = np.interp(g, st_, np.arange(len(sa)))
        f = lambda v: np.interp(u, np.arange(len(v)), v)
        sa, sb = np.column_stack([f(sa[:, 0]), f(sa[:, 1])]), np.column_stack([f(sb[:, 0]), f(sb[:, 1])])
        da, db = f(da), f(db)
        n = np.ceil(np.hypot(*(sb - sa).T) / (0.7 * RES)).astype(int) + 2
        lev = 2 ** np.ceil(np.log2(n)).astype(int)
        for k in np.unique(lev):
            m = lev == k; f = np.linspace(0, 1, k)[None, :, None]
            s = (sa[m][:, None] * (1 - f) + sb[m][:, None] * f).reshape(-1, 2)
            d = (da[m][:, None] * (1 - f[..., 0]) + db[m][:, None] * f[..., 0]).ravel()
            i, j, o = self._ij(s); np.minimum.at(self.z, j[o] * self.nx + i[o], d[o])
    def freeze(self):
        self.lenient = maximum_filter(np.where(np.isinf(self.z), 1e9, self.z).reshape(self.ny, self.nx), 3).ravel()
    def shows(self, s, d, eps):
        i, j, o = self._ij(s); out = np.ones(len(s), bool)
        out[o] = d[o] <= self.lenient[j[o] * self.nx + i[o]] + eps
        return out


def even(s, d, step=0.2):
    """Resample a projected curve evenly on the page."""
    a = np.r_[0, np.cumsum(np.hypot(*np.diff(s, axis=0).T))]
    t = np.r_[np.arange(0, a[-1], step), a[-1]]
    return np.column_stack([np.interp(t, a, s[:, 0]), np.interp(t, a, s[:, 1])]), np.interp(t, a, d)


def tidy(keep, step, hole, piece):
    """Close holes shorter than `hole` mm, then drop pieces shorter than `piece` mm."""
    keep = keep.copy()
    for a, b in runs(~keep):
        if a > 0 and b < len(keep) and (b - a) * step < hole: keep[a:b] = True
    for a, b in runs(keep):
        if (b - a) * step < piece: keep[a:b] = False
    return keep


def lev_of(i, F):
    """0 for a rope strand, 1 for the value half way between two, 2 for the quarters ..."""
    k = 0
    while (i * 2 ** k) % F: k += 1
    return k


def order(n):
    """Coarse to fine: every 8th strand first, so where the sheet turns edge on the lines thin out 8-4-2-1."""
    out = []
    for k in (8, 4, 2, 1): out += [i for i in range(0, n, k) if i not in out]
    return out


def piece(**kw):
    p = {**P, **kw}; S = p["S"]; k = p["pm"]
    cam = Camera(azim=-90.0, elev=p["elev"])
    def page(r, a, T):
        s, d = cam.project(np.column_stack([k * (T - p["T_left"]), S * r * np.cos(a), S * r * np.sin(a)]))
        s[:, 1] += p["axis"]
        return s, d
    # one uniform ladder in log|dL|, `fine` times finer than the rope; every fine-th value is a rope strand
    F = p["fine"]; lad = ladder((p["pairs"] - 1) * F + 1, p["lo"], p["hi"])
    dLs = np.r_[lad, -lad[::-1]]; h = len(lad); n = len(dLs)
    pos = np.r_[np.arange(h) / F, p["pairs"] + np.arange(h) / F]           # release order along the rope
    level = np.r_[[lev_of(i, F) for i in range(h)], [lev_of(i, F) for i in range(h)]]
    st = [strand(x, r0=60.0, r_out=60.0, step=0.05) for x in dLs]
    dT = p["gap"] / k; a0 = np.radians(p["az"])
    curve = [page(s.r, s.phi + a0, s.T + pos[i] * dT) for i, s in enumerate(st)]
    buf = Buffer()
    # the worldsheet: neighbours matched at equal r (escapers: inward leg, then outward leg)
    M = 1500
    def legs(i):
        """Sample index as a monotone function of a shared label."""
        s = st[i]; q = int(np.argmin(s.r)); return s, q
    def match(i, j):
        (a, qa), (b, qb) = legs(i), legs(j)
        if a.fate != b.fate:                                     # the tear: joined until the two fates part
            t = np.arange(0, min(a.tau[-1], b.tau[-1]), 0.03)
            ia, ib = np.interp(t, a.tau, np.arange(len(a.r))), np.interp(t, b.tau, np.arange(len(b.r)))
            sa, sb = at(i, ia)[0], at(j, ib)[0]
            far = np.hypot(*(sa - sb).T) > p["tear"]
            e = np.argmax(far) if far.any() else len(t)
            return ia[:e], ib[:e]
        if a.fate == "plunge":                                   # arc label from each end: whirl shifts smoothly
            u = np.linspace(0, 1, 2 * M); return u * qa, u * qb
        u = np.linspace(0, 1, M)
        return (np.r_[u * qa, qa + u[1:] * (len(a.r) - 1 - qa)], np.r_[u * qb, qb + u[1:] * (len(b.r) - 1 - qb)])
    def at(i, idx):
        s, d = curve[i]; g = np.arange(len(d))
        return np.column_stack([np.interp(idx, g, s[:, 0]), np.interp(idx, g, s[:, 1])]), np.interp(idx, g, d)
    for i in range(n - 1):
        ia, ib = match(i, i + 1); buf.strip(*at(i, ia), *at(i + 1, ib))
    # the horizon, far half only: an open half pipe. In the camera's frame it is y = R sin b, depth = +R cos b
    R = 2 * S; b = np.linspace(-np.pi / 2, np.pi / 2, 400); x = np.linspace(-4, W_ + 4, int(W_ / 0.1))
    d_axis = lambda xx: cam.project(np.column_stack([xx, 0 * xx, 0 * xx]))[1]
    for b0, b1 in zip(b[:-1], b[1:]):
        c = lambda q: (np.column_stack([x, np.full_like(x, p["axis"] + R * np.sin(q))]), d_axis(x) + R * np.cos(q))
        buf.strip(*c(b0), *c(b1))
    buf.freeze()

    inked, black, red = [], [None] * n, [None] * n
    def lay(s, keep, sp, least, step=0.2):
        """Where the sheet is seen edge on, a line gives way to the neighbour already drawn."""
        if inked:
            near = cKDTree(np.vstack(inked)).query(s, distance_upper_bound=sp)[0] < sp
            for a, e in runs(near):
                if (e - a) * step > 1.6: keep[a:e] = False
        keep = tidy(keep, step, 2.4, least)
        if keep.any(): inked.append(s[keep])
        return [s[a:e] for a, e in runs(keep) if e - a > 1]
    rope = [i for i in range(n) if level[i] == 0]
    seq = [(rope[j], p["sp"] + (p["ramp"] * ((j * 0.618034) % 1) if j % 2 else 0)) for j in order(len(rope))]
    # the dL values in between are in the rope too, but there they lie under their neighbours' ink: each
    # comes out from between its two neighbours where the sheet has opened wide enough to give it room
    seq += [(i, p["inter"]) for q in (1, 2, 3) for i in range(n) if level[i] == q]
    for i, sp in seq:
        s, d = even(*curve[i])
        on = (s[:, 0] >= 0) & (s[:, 0] <= W_) & (s[:, 1] >= 0) & (s[:, 1] <= H_)
        out = lay(s, on & buf.shows(s, d, 1.6), sp, 7.0 if st[i].fate == "escape" else 3.0)
        (black if st[i].fate == "escape" else red)[i] = out
    bar = []
    m = int(round(np.pi * R / p["col"])); hs = R * np.sin(np.pi * (np.arange(m + 1) / m - 0.5)); kept = []
    for q in np.argsort(-np.abs(hs), kind="stable"):             # limbs first, then inward
        if all(abs(hs[q] - o) >= 0.52 for o in kept): kept.append(hs[q])
    x = np.arange(0, W_ + 1e-9, 0.2)
    for h in sorted(kept):
        s = np.column_stack([x, np.full_like(x, p["axis"] + h)])
        keep = tidy(buf.shows(s, d_axis(x) + np.sqrt(R * R - h * h), 0.6), 0.2, 0.8, 3.0)
        bar += [s[a:e] for a, e in runs(keep) if e - a > 1]
    flat = lambda L: [q for o in L if o for q in o]
    return {"layers": [("horizon", BLACK, bar), ("escape", BLACK, flat(black)), ("singularity", RED, flat(red))],
            "bounds": (0, 0, W_, H_)}
