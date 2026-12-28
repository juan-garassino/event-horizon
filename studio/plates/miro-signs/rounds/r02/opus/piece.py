"""SMALL UNIVERSE WITH A HOLE, round 2. Living signs around a Schwarzschild hole, in one observer's sky.

World units are millimetres on the 267 x 180 sheet; S mm = 1 M. Observer at infinity, 60 deg from the disk axis,
the whole sky rolled by ROLL. Positions are computed; a slow seeded wobble is the hand.
Every form is a signed distance field (mm, positive inside). Where forms meet, the fields are combined, so each
coloured cell owns one closed, drawn contour, and its tone runs from contour to contour.
"""
import numpy as np
from functools import lru_cache
from contourpy import contour_generator
from scipy.integrate import solve_ivp
from scipy.ndimage import gaussian_filter, gaussian_filter1d, map_coordinates
from matplotlib.path import Path as MPath
from lens import *
from forms import *

W0, H0 = 267.0, 180.0
S = 6.0                                   # mm per M
C = np.array([107.0, 71.5])               # the hole, on the sheet
INC, ROLL = np.radians(60.0), np.radians(24.0)
BLACK_P, LINE_P, RED_P, BLUE_P, GREY_P = 0.475, 0.52, 0.68, 0.66, 0.80   # tone: line pitch in mm, hole darkest
GAP = 0.8                                 # paper left between a form and what it covers
BODY = 4.55                               # black body (M); the ring of light sits at the true 3 sqrt 3
RU, EPS, PHI_END = 4.4, 0.092, np.radians(84.0)     # whirl radius (M), start above it, azimuth of the farthest point
INK, REDC, BLUEC = "#111111", "#d3202a", "#1f4fb4"
R_ROLL = np.array([[np.cos(ROLL), np.sin(ROLL)], [-np.sin(ROLL), np.cos(ROLL)]])
SB = np.radians(118) - ROLL               # bearing of the star behind the hole
STAR = (8.2 * np.array([np.cos(SB), np.sin(SB)]), 27.0, 3.6)      # source offset, depth and size (M)
CONES = [(22.0, -13.0, 21.0), (9.6, 14.0, 10.5)]                  # r (M), bearing on the sheet (deg), half height (mm)
unit = lambda a: np.column_stack([np.cos(a), np.sin(a)])


# ---------- exact light: b of a point at radius r, seen by a far observer across an angle gamma ----------
@lru_cache(maxsize=None)
def sweep_table(r):
    """(gamma, b), gamma increasing: angle swept by a ray from infinity to radius r, for every impact parameter b."""
    x, wx = np.polynomial.legendre.leggauss(400)
    t, wt = (x + 1) / 2, wx / 2
    bmax = r / np.sqrt(1 - 2 / r); g, bs = [], []
    F = lambda u, b: 1 / b ** 2 - u * u * (1 - 2 * u)
    for b in bmax * np.sin(np.linspace(1e-4, np.pi / 2 - 1e-4, 260)):          # before the periastron
        if b < BC or r > 3:
            u1 = 1 / r; u = u1 * (1 - t * t)                                    # sqrt end point removed
            g.append(np.sum(wt * 2 * t * u1 / np.sqrt(np.maximum(F(u, b), 1e-300)))); bs.append(b)
    for b in BC + (bmax - BC) * np.geomspace(1 - 1e-6, 1e-5, 260):             # past the periastron
        rts = np.roots([2, -1, 0, 1 / b ** 2]); rts = np.sort(rts[np.abs(rts.imag) < 1e-9].real); up = rts[rts > 0][0]
        full = lambda a, z: np.sum(wt * 2 * t * (z - a) / np.sqrt(np.maximum(F(z - (z - a) * t * t, b), 1e-300)))
        g.append(full(0, up) + full(1 / r, up)); bs.append(b)
    g, bs = np.array(g), np.array(bs); o = np.argsort(g)
    return g[o], bs[o]


@lru_cache(maxsize=None)
def b_map():
    """b(r, gamma) on a fine grid in ln r, for smooth curves."""
    rs = np.geomspace(4.3, 45, 150); gm = np.linspace(0.02, 4.6, 1200)
    return RGI((np.log(rs), gm), np.array([np.interp(gm, *sweep_table(float(v))) for v in rs]), method="linear")


def b_of(r, gamma):
    return b_map()(np.column_stack([np.log(r), gamma]))


def sky(xy):
    """Observer's sky in M (disk frame) -> sheet in mm."""
    return C + S * np.asarray(xy) @ R_ROLL


def see(r, phi):
    """Direct image (M) of the disk-plane point at radius r, azimuth phi (0 = nearest to us, growing the way the disk turns)."""
    b = b_of(r, np.arccos(np.clip(np.sin(INC) * np.cos(phi), -1, 1)))
    a = np.arctan2(np.sin(phi), np.cos(phi) * np.cos(INC))
    return np.column_stack([b * np.sin(a), -b * np.cos(a)])


def lens_star(beta, D, order):
    """Source points beta (N x 2, M) in a plane D behind the hole -> their first or second image, in M."""
    h = np.hypot(*beta.T); psi = np.arctan2(h, D); r = np.hypot(h, D)
    b = b_of(r, np.pi - psi if order == 0 else np.pi + psi)
    return (1 if order == 0 else -1) * beta / h[:, None] * b[:, None]


# ---------- the hand: fields, cells and tone ----------
G = 0.12
XS, YS = np.arange(0, W0 + G, G), np.arange(0, H0 + G, G)
SHAPE = (len(YS), len(XS))
OUT = -9.0                                # value of a field far from its form


def wob(t, seed, amp, waves=5):
    """Slow seeded wobble, periodic in t."""
    rng = np.random.default_rng(seed); k = np.arange(2, waves + 1)
    y = lambda s: sum(a / q * np.sin(q * s + p) for q, a, p in zip(k, co, ph))
    co, ph = rng.normal(size=len(k)), rng.uniform(0, 6.28, len(k))
    return amp * y(t) / np.abs(y(np.linspace(0, 2 * np.pi, 400))).max()


def box(p, pad):
    (x0, y0), (x1, y1) = p.min(0) - pad, p.max(0) + pad
    i0, i1 = max(int(y0 / G), 0), min(int(y1 / G) + 2, SHAPE[0]); j0, j1 = max(int(x0 / G), 0), min(int(x1 / G) + 2, SHAPE[1])
    X, Y = np.meshgrid(XS[j0:j1], YS[i0:i1])
    return (slice(i0, i1), slice(j0, j1)), np.column_stack([X.ravel(), Y.ravel()]), X.shape


def field(poly):
    """Signed distance (mm) to a closed outline, positive inside."""
    poly = np.vstack([poly, poly[:1]]); f = np.full(SHAPE, OUT); w, q, sh = box(poly, 4)
    d = cKDTree(densify(poly, 0.05)).query(q)[0]
    f[w] = np.where(MPath(poly).contains_points(q), d, np.maximum(-d, OUT)).reshape(sh)
    return f


minus = lambda a, b, gap=GAP: np.minimum(a, -b - gap)       # a, passing behind b with a sliver of paper between
both = np.minimum


def at(f, q):
    return map_coordinates(f, [q[:, 1] / G, q[:, 0] / G], order=1, mode="nearest")


def cell(f, phi, pitch, inset=0.34, small=7.0, outline=True):
    """One coloured cell: its closed contour, and tone along the level lines of phi (mm), each from contour to contour."""
    f = gaussian_filter(f, 2.2); out = []; keep = []
    for q in contour_generator(XS, YS, f).lines(0.0):
        a = 0.5 * abs(np.sum(q[:-1, 0] * q[1:, 1] - q[1:, 0] * q[:-1, 1]))
        if a > small: keep.append(q)
    if outline: out += keep
    rows, cols = np.flatnonzero((f > 0).any(1)), np.flatnonzero((f > 0).any(0))
    w = (slice(rows[0], rows[-1] + 2), slice(cols[0], cols[-1] + 2)); X, Y = np.meshgrid(XS[w[1]], YS[w[0]])
    Z = phi(np.column_stack([X.ravel(), Y.ravel()])).reshape(X.shape); inside = f[w] > 0
    gen = contour_generator(XS[w[1]], YS[w[0]], Z)
    for k in range(int(np.floor(Z[inside].min() / pitch)), int(Z[inside].max() / pitch) + 1):
        for q in gen.lines((k + 0.5) * pitch):
            q = densify(q, 0.1); v = at(f, q)
            for a, b in runs(v > inset):
                if (b - a) * 0.1 < 1.3: continue
                p = q[a:b].copy()
                if not outline or any(MPath(o).contains_point(p[len(p) // 2]) for o in keep): out.append(p)
    return out


def turned(center, seed, amp=0.7):
    """Tone as brush sweeps around a point outside the form, with a slow tremor: exact pitch, no centre in sight."""
    c0 = np.asarray(center, float)
    def phi(q):
        v = q - c0; return np.hypot(*v.T) + wob(np.arctan2(v[:, 1], v[:, 0]) * 2, seed, amp, 6)
    return phi


# ---------- the signs ----------
def orbit():
    """Zoom-whirl orbit, exact timelike geodesic: it leaves the whirl at r = 4.4 M, turns outward to 22 M and starts back."""
    L2 = RU ** 2 / (RU - 3); E = np.sqrt((1 - 2 / RU) * (1 + L2 / RU ** 2))
    turn = lambda p, y: y[1] if p > 3 else -1.0
    sol = solve_ivp(lambda p, y: [y[1], 1 / L2 - y[0] + 3 * y[0] ** 2], (0, 14), [1 / (RU + EPS), -np.sqrt(6 / RU - 1) * EPS / RU ** 2],
                    rtol=1e-10, atol=1e-12, dense_output=True, events=turn)
    pe = sol.t_events[0][0]; p = np.linspace(0, pe + 0.30, 9000); r = 1 / sol.sol(p)[0]; phi = p - pe + PHI_END
    c = sky(see(r, phi)); c = np.column_stack([gaussian_filter1d(c[:, i], 14, mode="nearest") for i in (0, 1)])
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(c, axis=0).T))]; g = np.linspace(0, s[-1], int(s[-1] / 0.2))
    c = np.column_stack([np.interp(g, s, c[:, i]) for i in (0, 1)]); r = np.interp(g, s, r)
    body = int(np.interp(np.interp(pe, p, s), g, np.arange(len(g))))          # the traveller, at its farthest point
    clock = 1 / (1 - 2 / r); clock = np.maximum(clock - clock[body], 0) / (clock.max() - clock[body])
    w = 1.6 + 3.2 * clock ** 0.65                                             # fat where its clock runs slow
    w *= 1 + 0.10 * np.sin(g / 17.0 + 1.0) * np.sin(g / 41.0)                 # the hand presses and lets go
    w *= np.clip(g / 26, 0, 1) ** 0.7 * np.clip((g[-1] - g) / 9, 0, 1) ** 0.7
    return c, w, body


def orbit_field(c, w):
    """Signed distance to the line's own edge, and the distance from its left edge (tone runs along that edge)."""
    f = np.full(SHAPE, OUT); win, q, sh = box(c, 5); tree = cKDTree(c); d, i = tree.query(q, distance_upper_bound=9.0)
    ok = np.isfinite(d); v = np.full(len(q), OUT); v[ok] = np.maximum(w[i[ok]] / 2 - d[ok], OUT); f[win] = v.reshape(sh)
    t = np.gradient(c, axis=0); t /= np.hypot(*t.T)[:, None]
    def phi(p):
        _, j = tree.query(p); e = p - c[j]
        return e[:, 0] * -t[j, 1] + e[:, 1] * t[j, 0] + w[j] / 2
    return f, phi


def disk_crescent(level):
    """Outline of the part of the disk that reaches us brighter than `level` of its peak."""
    L = Lens(60, wide=True); al = np.linspace(np.pi / 2, 5 * np.pi / 2, 500); r = np.geomspace(6.001, 45, 700)
    A, R = np.meshgrid(al, r, indexing="ij"); F = L.flux(0, A.ravel(), R.ravel())[0].reshape(A.shape)
    q = max(contour_generator(al, r, np.nan_to_num(F).T).lines(level * np.nanmax(F)), key=len)[:-1]
    return sky(L.image(0, q[:, 0], q[:, 1]))


def star(order, seed=3, arms=5):
    """One hand-drawn star behind the hole, mapped by the exact lens: leaf arms fused into one body."""
    beta0, D, size = STAR; rng = np.random.default_rng(seed); F, axes = [], []
    for k in range(arms):
        a = 2 * np.pi * (k + 1 / 6) / arms + rng.normal(0, 0.09); L = 0.97 * size * rng.uniform(0.9, 1.1)
        t = np.linspace(0, 1, 160); w = 0.165 * size * np.sin(np.pi * np.clip(0.30 + 0.70 * t, 0, 1)) ** 0.9
        bend = 0.08 * L * np.sin(np.pi * t) * rng.choice([-1, 1]); d = np.array([np.cos(a), np.sin(a)]); n = np.array([-d[1], d[0]])
        ax = np.outer(t * L, d) + np.outer(bend, n)
        e = [sky(lens_star(beta0 + ax + np.outer(s * w, n), D, order)) for s in (1, -1)]
        F.append(field(np.vstack([e[0], e[1][::-1]]))); axes.append(sky(lens_star(beta0 + ax, D, order)))
    F = np.array(F); own = F.argmax(0); U = F.max(0); out = cell(U, lambda q: q[:, 0], 1e3)       # the one contour
    U = gaussian_filter(U, 2.2)
    for k in range(arms):
        c = axes[k]; tr = cKDTree(c := densify(c, 0.05)); t = np.gradient(c, axis=0); t /= np.hypot(*t.T)[:, None]
        def phi(p):
            j = tr.query(p)[1]; e = p - c[j]; return e[:, 0] * -t[j, 1] + e[:, 1] * t[j, 0]
        rest = np.delete(F, k, 0).max(0); m = both(U, F[k] - rest + 0.10)       # up to the seam with the neighbouring arm
        if (gaussian_filter(m, 2.2) > 0.34).any(): out += cell(m, phi, (0.56, 0.50)[order], inset=(0.34, 0.30)[order], outline=False)
    return out


def light_cone(r, bearing, h, seed):
    """Light cone at radius r in the time of falling rain (Painleve-Gullstrand), hole to the left, time upward:
    light leaves inward at dr/dt = -1 - sqrt(2/r) and outward at 1 - sqrt(2/r), so the sign leans to the hole."""
    v = C + S * r * np.array([np.cos(bearing), np.sin(bearing)]); out = []; q = np.linspace(0, 1, 120)
    fall = np.sqrt(2 / r)
    for s in (1, -1):
        a, b = np.array([-1 - fall, 1.0]) * h * s, np.array([1 - fall, 1.0]) * h * s
        na, nb = [np.array([-e[1], e[0]]) / np.hypot(*e) for e in (a, b)]
        ea = v + np.outer(q, a) - np.outer(0.09 * h * np.sin(np.pi * q), na); eb = v + np.outer(q, b) + np.outer(0.09 * h * np.sin(np.pi * q), nb)
        m = np.linspace(0, 1, 90)[1:-1]; ch = eb[-1] - ea[-1]
        rim = ea[-1] + np.outer(m, ch) + np.outer(4 * m * (1 - m) * 0.15 * np.hypot(*ch), [0, s])
        f = field(np.vstack([ea, rim, eb[::-1]])) - 0.02
        out.append((f, turned(v - s * np.array([0, 0.25 * h]), seed + s, 0.25)))
    return out


def piece():
    ink, red, blue = [], [], []
    c, w, k = orbit(); line, along = orbit_field(c, w); th = np.linspace(0, 2 * np.pi, 900)
    body = field(C + unit(th) * (BODY * S + wob(th, 4, 0.8))[:, None])
    a0 = np.pi + ROLL                                                          # the side turning toward us
    half = 0.75 + 0.95 * np.cos((th - a0) / 2) ** 2 + wob(th, 9, 0.12); mid = BC * S + 0.4
    ring = both(field(C + unit(th) * (mid + half)[:, None]), -field(C + unit(th) * (mid - half)[:, None]))
    disk = field(disk_crescent(DISK))
    ball_c = c[k]; R = 8.4; ball = field(ball_c + unit(th) * (R + wob(th, 8, 0.3))[:, None])
    d = (C - ball_c) / np.hypot(*(C - ball_c)); day = field(ball_c + d * 1.25 * R + unit(th) * 1.42 * R)

    ink += cell(minus(body, line), turned(C + [-3, 39], 11, 0.22), BLACK_P)
    red += cell(both(line, body), along, LINE_P)
    line = minus(line, ball); ink += cell(minus(line, body, 0.75), along, LINE_P, small=3)
    full = orbit_field(c, w)[0]
    red += cell(minus(ring, full), lambda q: np.hypot(*(q - C).T) , 0.56, small=4)
    inner = sky(Lens(60, wide=True).image(0, np.linspace(0, 2 * np.pi, 1500), np.full(1500, 6.001))); tr = cKDTree(densify(inner, 0.05))
    rest = minus(minus(disk, full), ring); win = np.nonzero(rest > -2); side = np.full(SHAPE, OUT)       # the line splits the disk in two
    side[win] = np.where(along(np.column_stack([XS[win[1]], YS[win[0]]])) > 1, 9.0, OUT)
    red += cell(both(rest, -side), lambda q: tr.query(q)[0], RED_P); red += cell(both(rest, side), along, RED_P)
    red += cell(both(ball, day), turned(ball_c - d * 1.3 * R, 5, 0.2), RED_P)
    ink += cell(minus(ball, day, 0.7), turned(ball_c - d * 1.3 * R, 5, 0.2), LINE_P)
    for o in (0, 1): blue += star(o)
    for (r, be, h), sd in zip(CONES, (21, 31)):
        (f, a), (p, b) = light_cone(r, np.radians(be), h, sd); blue += cell(f, a, BLUE_P); ink += cell(p, b, GREY_P)
    return {"layers": [("light", REDC, red), ("sky and future", BLUEC, blue), ("matter and past", INK, ink)], "bounds": (0, 0, W0, H0)}


DISK = 0.46
