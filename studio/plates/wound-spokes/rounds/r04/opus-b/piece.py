"""Wound Spokes, r04 opus-b: THE WRUNG SHEET. One straight line painted through the hole, stacked moment on moment.

Across the page: space (the disk plane, in units of M). Up: time, read on the clock of the gas that carries the paint.
Each stroke is the whole painted line at one moment of far-away time t; all of them together are the line's world sheet.
Orbit shears it (dphi/dt = r^-3/2), so the sheet is wrung into a screw round the hole; clocks near the hole run slow
(dtau/dt = sqrt(1 - 3/r) on an orbit), so the same moments lie lower there and the whole sheet sags into a well of time.
The red shaft is the horizon, r = 2M, drawn by the light that hovers on it for ever."""
import importlib.util
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.ndimage import map_coordinates
from lens import BLACK, BLUE, RED

DATA = next(p for p in Path(__file__).resolve().parents if p.name == "wound-spokes") / "data" / "physics.py"
_s = importlib.util.spec_from_file_location("wound_physics", DATA)
ph = importlib.util.module_from_spec(_s); _s.loader.exec_module(ph)
WIDTH = 0.3


def drift(r):
    """Inward speed -dr/dt outside 6M: the brief's 0.02 (6/r)^4, with r03/opus's smooth join to free fall at 6M."""
    x = np.asarray(r, float) / 6 - 1
    return ph.DRIFT * (1 + x) ** -ph.POW * (1 + (ph.POW + 0.5) * x * np.exp(-x / WIDTH))


def _tables():
    """ln(r-2) -> (far time, azimuth, gas's own time) between r and 6M; differences are what the gas spends in between."""
    z = np.linspace(np.log(1e-5), np.log(4.0), 12001); r = 2 + np.exp(z)
    w = np.sqrt(2) * ph.DRIFT; sp = np.sqrt(w * w + (6 / r - 1) ** 3 / 9)
    E = np.sqrt(8 / 9 + w * w)
    cum = lambda f, x: np.r_[0, np.cumsum((f[1:] + f[:-1]) / 2 * np.diff(x))]
    inside = [c - c[-1] for c in (cum(E * r / sp, z), cum(ph.L0 / r ** 2 / sp * (r - 2), z), cum((r - 2) / sp, z))]
    R = np.geomspace(6, 400, 60001); v = drift(R)
    slow = np.sqrt(1 - 3 / R - v ** 2 / (1 - 2 / R))                  # dtau/dt of gas on a slowly sinking circular orbit
    outside = [cum(f, R) for f in (1 / v, R ** -1.5 / v, slow / v)]
    return np.r_[z, np.log(R[1:] - 2)], [np.r_[a, b[1:]] for a, b in zip(inside, outside)]


_Z, (_T, _P, _C) = _tables()
_t, _p, _c = (CubicSpline(_Z, q) for q in (_T, _P, _C))


def gas(r, t):
    """Gas now at r, a far time t after painting: (azimuth gained, own time elapsed)."""
    z = np.log(np.asarray(r, float) - 2); z0 = np.interp(_t(z) + t, _T, _Z)
    return _p(z0) - _p(z), _c(z0) - _c(z)


def place(r, phi, tau, azim, elev, rise):
    """Orthographic view from `elev` degrees above the disk plane: page coordinates in M, and depth (larger = farther).
    phi = 0 is nearest the camera, pi/2 right; gas moves toward growing phi."""
    e = np.radians(elev); a = phi + np.radians(azim)
    X, Y, Z = r * np.sin(a), -r * np.cos(a), rise * tau
    return np.stack([X, Y * np.sin(e) + Z * np.cos(e)], -1), Y * np.cos(e) - Z * np.sin(e)


class Buffer:
    """Depth buffer: triangles of the sheets drawn exactly (depth is linear on each)."""

    def __init__(self, box, res):
        self.box, self.res = box, res
        self.nx, self.ny = int((box[2] - box[0]) * res) + 1, int((box[3] - box[1]) * res) + 1
        self.z = np.full((self.ny, self.nx), np.inf)

    def add(self, s, d):
        """s: (U, V, 2) grid on the page, d: its depth. Bilinear splats at under one pixel."""
        q = (s - np.array(self.box[:2])) * self.res
        du = np.hypot(*np.moveaxis(np.diff(q, axis=0), -1, 0)); dv = np.hypot(*np.moveaxis(np.diff(q, axis=1), -1, 0))
        need = np.maximum(np.maximum(du[:, :-1], du[:, 1:]), np.maximum(dv[:-1], dv[1:]))
        lo = np.minimum(np.minimum(q[:-1, :-1], q[1:, 1:]), np.minimum(q[1:, :-1], q[:-1, 1:]))
        hi = np.maximum(np.maximum(q[:-1, :-1], q[1:, 1:]), np.maximum(q[1:, :-1], q[:-1, 1:]))
        on = (hi[..., 0] >= 0) & (hi[..., 1] >= 0) & (lo[..., 0] < self.nx) & (lo[..., 1] < self.ny)
        k = np.clip(np.ceil(need * 1.5).astype(int) + 1, 2, 40)
        for m in np.unique(k[on]):
            i, j = np.nonzero(on & (k == m)); f = np.linspace(0, 1, m); fu, fv = (g.ravel()[:, None] for g in np.meshgrid(f, f))
            mix = lambda A: A[i, j] * (1 - fu) * (1 - fv) + A[i + 1, j] * fu * (1 - fv) + A[i, j + 1] * (1 - fu) * fv + A[i + 1, j + 1] * fu * fv
            x, y, dd = np.rint(mix(q[..., 0])).astype(int), np.rint(mix(q[..., 1])).astype(int), mix(d)
            ok = (x >= 0) & (x < self.nx) & (y >= 0) & (y < self.ny)
            np.minimum.at(self.z, (y[ok], x[ok]), dd[ok])

    def visible(self, s, d, eps, gap=5, crumb=1.0):
        """Pieces of a curve that nothing nearer hides; gaps and crumbs of a pixel or two are healed."""
        q = (s - np.array(self.box[:2])) * self.res; i = np.rint(q).astype(int)
        inside = (i[:, 0] >= 1) & (i[:, 0] < self.nx - 1) & (i[:, 1] >= 1) & (i[:, 1] < self.ny - 1)
        # farthest of the 3 x 3 pixels: a point is hidden only if everything round it is covered by something nearer
        near = np.full(len(s), -np.inf)
        for a in (-1, 0, 1):
            for b in (-1, 0, 1):
                near[inside] = np.maximum(near[inside], self.z[i[inside, 1] + b, i[inside, 0] + a])
        show = ~inside | (d <= near + eps)
        L = np.r_[0, np.cumsum(np.hypot(*np.diff(q, axis=0).T))]
        for value, limit in ((False, gap), (True, crumb * self.res)):
            e = np.flatnonzero(np.diff(np.r_[0, (show == value).astype(int), 0]))
            for a, b in zip(e[::2], e[1::2]):
                if L[b - 1] - L[a] < limit and (a > 0 or value) and (b < len(s) or value): show[a:b] = not value
        e = np.flatnonzero(np.diff(np.r_[0, show.astype(int), 0]))
        return [s[a:b] for a, b in zip(e[::2], e[1::2]) if b - a > 1]


def piece(T=110.0, dt=1.45, azim=286.0, elev=39.0, rise=0.49, width=62.5, ex=0.60, ey=0.045, r_in=2.05, spokes=2, gen=0.56, res=60, eps=0.2):
    h = width * 180 / 267; box = (-ex * width, -ey * h, (1 - ex) * width, (1 - ey) * h)
    r = np.r_[np.geomspace(90, 6, 7000), 2 + np.geomspace(4, r_in - 2, 3000)[1:]]
    ts = np.linspace(0, T, round(T / dt) + 1); fine = np.linspace(0, T, int(T * 2) + 1)
    view = dict(azim=azim, elev=elev, rise=rise); buf = Buffer(box, res)
    def curve(k, t, rr=r):
        dphi, tau = gas(rr, t); return place(rr, 2 * np.pi * k / spokes + dphi, tau, **view)
    for k in range(spokes):
        g = [curve(k, t, r[::14]) for t in fine]
        buf.add(np.stack([a for a, _ in g]), np.stack([b for _, b in g]))
    # the horizon: light that hovers at r = 2M for ever, one upright line per angle, from the well up through the frame
    e = np.radians(elev); up = np.array([-60.0, 60.0]) + (T * rise * 0.7)
    f = np.radians(np.linspace(-90, 90, 181)); tube = np.stack(np.broadcast_arrays(2 * np.sin(f)[:, None], -2 * np.cos(f)[:, None], np.linspace(*up, 300)), -1)
    proj = lambda q: (np.stack([q[..., 0], q[..., 1] * np.sin(e) + q[..., 2] * np.cos(e)], -1), q[..., 1] * np.cos(e) - q[..., 2] * np.sin(e))
    buf.add(*proj(tube)); light = []
    n = int(4 / (gen * width / 267)); x = np.linspace(-1.99, 1.99, n)
    for a in x:
        q = np.column_stack([np.full(4000, a), np.full(4000, -np.sqrt(4 - a * a)), np.linspace(*up, 4000)])
        light += buf.visible(*proj(q), eps)
    halves = [[], []]
    for t in ts:
        for k in range(spokes):
            halves[k % 2] += buf.visible(*curve(k, t), eps)
    return {"layers": [("one half of the line", BLACK, halves[0]), ("the other half", BLUE, halves[1]), ("the horizon", RED, light)], "bounds": box}
