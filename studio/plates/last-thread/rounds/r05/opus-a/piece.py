"""THREAD r05 opus-a, "Shell in shell in shell": every line on the sheet closes on itself or runs off the frame.

Inside the hole r is the time and space is a tube. Lay every moment of one comoving piece of space, t = -T..T, on one axis
at one true scale: hoop radius r = 1 + cos(eta), distance along the axis x = T tan(eta/2), so r(x) = 2 T^2 / (T^2 + x^2).
eta = 0 is the horizon (widest hoop), eta = pi the last moment (the thread, x without limit).
Three pieces of space of different length T stand on the same axis and share the horizon hoop:
  body    T = 0.45, seen from outside, skin striped by light sent ONE way round (phi - eta = const);
  shell 2 T = 1.45, cut open (only its far wall), striped by light sent the OTHER way round (phi + eta = const);
  shell 3 T = 9, cut open, tiled by light sent BOTH ways: every tile is the same angle and the same light time.
Tone: a stripe or tile is filled by its own border, repeated inward at an even pitch: nested closed lines (stripes), or closed
pairs of rays (tiles). The one open line is the red ray, which runs along the thread to the frame.

Method: the sheet is ray cast on a fine raster (which surface, which eta, phi), each region becomes a mask, and lines are the
level curves of the distance to the region's edge.
"""
import numpy as np
from contourpy import contour_generator
from scipy.ndimage import distance_transform_edt as edt, gaussian_filter
from lens import *

MM, VIEW, TILT = 68.0, 36.0, 12.0          # mm per M; lean of the lit tail to the viewer; axis angle on the sheet (degrees)
CX, CY = 0.29, 0.42                        # centre of the horizon hoop in the frame
RES, PAD = 0.12, 11.0                      # mm: raster cell; how far the raster goes on outside the frame
INSET, RHO = 0.27, 0.26                    # mm: first line inside a region edge; radius of the tightest turn
HALO = 1.0                                 # mm of bare paper behind an edge that stands in front
BODY = dict(T=0.45, n=18, hand=1, share=0.72, pitch=0.56, phase=0.10, red=11)
SHELL2 = dict(T=1.45, n=16, hand=-1, share=0.74, pitch=0.62, phase=0.35)
SHELL3 = dict(T=9.0, n=26, hand=1, phase=0.10, dark=0.65, pale=1.5)
R_END = 0.10                               # M: girth at which the stripes get narrower than two pen lines; from this hoop on the skin is one black

BW, BH = 267 / MM, 180 / MM
BOUNDS = (-CX * BW, -CY * BH, (1 - CX) * BW, (1 - CY) * BH)
C, S = np.cos(np.radians(VIEW)), np.sin(np.radians(VIEW))
CT, ST = np.cos(np.radians(TILT)), np.sin(np.radians(TILT))
XS = (np.arange(-PAD, 267 + PAD, RES) - CX * 267).astype(np.float32)          # paper mm, origin at the horizon hoop
YS = (np.arange(-PAD, 180 + PAD, RES) - CY * 180).astype(np.float32)
_x, _y = np.meshgrid(XS / MM, YS / MM)
U, V = _x * CT + _y * ST, -_x * ST + _y * CT                                  # along and across the axis on paper


def cast(T, front, n):
    """Depth d of the first wall met by each line of sight (front) or of the last one (far wall). NaN where there is none."""
    g = np.unique(np.r_[np.sinh(np.linspace(-5, 5, n)) * 7 / np.sinh(5), np.linspace(-7, 7, n)])[::-1].astype(np.float32)
    base, v2 = U * S / C, V * V                                               # base: closest approach to the axis
    def f(d): return (d * C - U * S) ** 2 + v2 - (2 * T * T / (T * T + (U * C + d * S) ** 2)) ** 2
    lo = np.full(U.shape, np.nan, np.float32); hi = lo.copy(); p = f(base + g[0])
    for a, b in zip(g[:-1], g[1:]):
        q = f(base + b)
        m = ((p > 0) & (q <= 0) & np.isnan(lo)) if front else ((p <= 0) & (q > 0))
        lo[m], hi[m] = (base[m] + a), (base[m] + b); p = q
    ok = np.isfinite(lo); a, b, u, w = (z[ok].astype(float) for z in (lo, hi, U, v2)); s = 1 if front else -1
    for _ in range(22):
        c = 0.5 * (a + b); out = s * ((c * C - u * S) ** 2 + w - (2 * T * T / (T * T + (u * C + c * S) ** 2)) ** 2) > 0
        a, b = np.where(out, c, a), np.where(out, b, c)
    d = np.full(U.shape, np.nan); d[ok] = 0.5 * (a + b); return d


def coords(d, T):
    return 2 * np.arctan((U * C + d * S) / T), np.arctan2(V, d * C - U * S)    # eta, phi


def rings(mask, pitch):
    """The edge of a region repeated inward at an even pitch; a neck too thin for two lines is rounded off, never pinched."""
    E = gaussian_filter((edt(mask) - 0.5) * RES, 0.8); out = []; k = 0
    while True:
        core = E >= INSET + k * pitch + RHO; k += 1
        if not core.any(): return out
        F = gaussian_filter((edt(~core) - 0.5) * RES, 1.0)
        for q in contour_generator(XS, YS, F).lines(RHO):
            if length([q]) > 9: out.append(np.vstack([gaussian_smooth(q)]))


def gaussian_smooth(q):
    from scipy.ndimage import gaussian_filter1d
    closed = np.hypot(*(q[0] - q[-1])) < 1e-6; q = densify(q, 0.1)
    r = gaussian_filter1d(q[:-1] if closed else q, 2.0, axis=0, mode="wrap" if closed else "nearest")
    return np.vstack([r, r[:1]])[::2] if closed and len(r) % 2 == 0 else (np.vstack([r, r[:1]]) if closed else r)


def order(strokes):
    """Shorter pen travel: next stroke is the nearest one left."""
    left, at, out = list(strokes), np.array([XS[0], YS[0]]), []
    while left:
        e = np.array([[q[0], q[-1]] for q in left]); d = np.hypot(*(e - at).transpose(2, 0, 1))
        i, j = np.unravel_index(d.argmin(), d.shape); q = left.pop(i); q = q[::-1] if j else q; out.append(q); at = q[-1]
    return out


def clip(strokes):
    """Keep what is on the page; a closed line cut by the frame starts at the frame."""
    out = []
    for q in strokes:
        q = densify(q, 0.2)
        on = (q[:, 0] > -CX * 267) & (q[:, 0] < (1 - CX) * 267) & (q[:, 1] > -CY * 180) & (q[:, 1] < (1 - CY) * 180)
        if on.all(): out.append(q); continue
        if np.hypot(*(q[0] - q[-1])) < 0.05:
            k = int(np.flatnonzero(~on)[0]); q, on = np.vstack([q[k:-1], q[:k]]), np.r_[on[k:-1], on[:k]]
        out += [q[max(a - 1, 0):b + 1] for a, b in runs(on) if (b - a) * 0.2 > 8]
    return out


def red_ray(d, T, phi0):
    """The middle ray of the lit stripe where the stripe is too thin to fill: visible part, mm."""
    e = np.linspace(0, np.pi - 0.02, 60000); x = T * np.tan(e / 2); r = 1 + np.cos(e); p = phi0 + e
    y, z = r * np.cos(p), r * np.sin(p); dd = x * S + y * C; u = x * C - y * S
    q = np.column_stack([u * CT - z * ST, u * ST + z * CT]) * MM
    i, j = np.rint((q[:, 0] - XS[0]) / RES), np.rint((q[:, 1] - YS[0]) / RES)
    ok = (i >= 0) & (i < len(XS)) & (j >= 0) & (j < len(YS)); i, j = i.clip(0, len(XS) - 1).astype(int), j.clip(0, len(YS) - 1).astype(int)
    seen = ok & (np.abs(np.nan_to_num(d[j, i], nan=99) - dd) < 0.12); return q, seen, r


def ahead(d, here):
    """Cells where one part of a surface passes in front of another part of itself."""
    z = np.where(here, d, -50.0); cut = np.zeros(here.shape, bool)
    for ax in (0, 1):
        pad = [(0, 0), (0, 0)]; pad[ax] = (0, 1); cut |= np.pad(np.abs(np.diff(z, axis=ax)) > 0.2, pad)
    return cut


def phase_of(eta, phi, sh, hand):
    """Stripe number (its fraction is the place inside the stripe) and the paper width of one period, mm."""
    D = 2 * np.pi / sh["n"]; c, s = np.cos(phi), np.sin(phi); g = []
    for ax in (0, 1): g.append((c * np.gradient(s, RES, axis=ax) - s * np.gradient(c, RES, axis=ax) - hand * np.gradient(eta, RES, axis=ax)) / D)
    A = (phi - hand * eta) / D + sh["phase"]; ok = np.isfinite(A) & np.isfinite(g[0]) & np.isfinite(g[1])
    return np.where(np.isfinite(A), A, 0.0), np.where(ok, 1 / np.maximum(np.hypot(*[np.nan_to_num(q) for q in g]), 1e-6), 0.0)


def rays(tile, A, P, sh, pitch):
    """A tile filled with light rays, two and two joined at the tile's edge: closed loops, no loose end."""
    m = max(1, round(np.median(P[tile]) / (2 * pitch)))                       # loops per tile
    B = A * m; off = np.abs(B % 1 - 0.5) * P / m                              # mm from the middle of a loop
    F = np.minimum(np.where(tile, P / m / 4 - off, -1.0), (edt(tile) - 0.5) * RES - INSET)
    F = gaussian_filter(np.maximum(F, -0.6), 0.6)
    return [gaussian_smooth(q) for q in contour_generator(XS, YS, F).lines(0.0) if length([q]) > 9]


def piece():
    d = cast(BODY["T"], True, 200); body = np.isfinite(d); eta, phi = coords(d, BODY["T"]); cut = ahead(d, body)
    A, P = phase_of(eta, phi, BODY, 1); sh = BODY["share"]; tail = body & (1 + np.cos(np.nan_to_num(eta)) < R_END)
    own = body & ((np.floor(A).astype(int) % BODY["n"]) == BODY["red"]) & (A % 1 < sh)
    thick = own & ~tail; red = rings(thick & ~cut, BODY["pitch"])
    q, seen, girth = red_ray(d, BODY["T"], (BODY["red"] - BODY["phase"] + sh / 2) * 2 * np.pi / BODY["n"])
    i, j = ((q[:, k] - o) / RES for k, o in ((0, XS[0]), (1, YS[0])))
    i, j = i.clip(0, len(XS) - 1).astype(int), j.clip(0, len(YS) - 1).astype(int)
    alone = seen & (girth < R_END); line = []; near = np.zeros(body.shape, bool)
    for a, b in runs(alone):
        if length([q[a:b]]) < 5: continue
        line.append(q[a:b][::5]); near[j[a:b], i[a:b]] = True
        gap = cKDTree(np.vstack(red)); w, k = gap.query(line[-1][0])          # the ray leaves the tip of the innermost loop
        if w < 3: line[-1] = np.vstack([gap.data[k], line[-1]])
    black = body & ~cut & ~own & ((A % 1 < sh) | tail) | (tail & ~cut)
    seam = tail & (edt(tail) * RES < 0.2); black &= ~seam                     # the hoop itself stays bare: stripes and thread both close on it
    black &= edt(~thick) * RES > 0.3
    if near.any(): black &= edt(~near) * RES > 0.28
    strokes = rings(black, BODY["pitch"])

    d = cast(SHELL2["T"], False, 160); wall = np.isfinite(d); eta, phi = coords(d, SHELL2["T"])
    A, _ = phase_of(eta, phi, SHELL2, SHELL2["hand"]); ink = wall & (A % 1 < SHELL2["share"])
    strokes += rings(ink & ~ahead(d, wall) & (edt(~body) * RES > HALO), SHELL2["pitch"])

    front = body | wall; d = cast(SHELL3["T"], False, 90); eta, phi = coords(d, SHELL3["T"])
    A, P = phase_of(eta, phi, SHELL3, SHELL3["hand"]); B, _ = phase_of(eta, phi, SHELL3, -SHELL3["hand"])
    free = np.isfinite(d) & (edt(~front) * RES > HALO); odd = (np.floor(A) + np.floor(B)) % 2
    for v, pitch in ((0, SHELL3["dark"]), (1, SHELL3["pale"])): strokes += rays(free & (odd == v), A, P, SHELL3, pitch)
    L = lambda qs: [s / MM for s in order(clip(qs))]
    return {"layers": [("space", BLACK, L(strokes)), ("light", RED, L(red + line))], "bounds": BOUNDS}
