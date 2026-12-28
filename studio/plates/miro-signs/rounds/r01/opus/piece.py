"""SMALL UNIVERSE WITH A HOLE. A sky of living signs around a Schwarzschild hole, everything in one observer's sky.

World units are millimetres on the 267 x 180 sheet; S mm = 1 M. Observer at infinity, 60 deg from the disk axis,
the whole sky rolled by ROLL. Positions and sizes are computed; a slow seeded wobble (under 3 %) is the hand.
"""
import numpy as np
from functools import lru_cache
from scipy.ndimage import gaussian_filter, gaussian_filter1d
from matplotlib.path import Path as MPath
from lens import *
from forms import *

W0, H0 = 267.0, 180.0
S = 6.0                                   # mm per M
C = np.array([102.0, 76.0])               # the hole, on the sheet
INC, ROLL = np.radians(60.0), np.radians(24.0)
P = 0.54                                  # solid pitch, mm
GAP = 0.75                                # paper left between a form and what it covers
PHI0, RA = 93, 25.0
INK, REDC, BLUEC = "#111111", "#d3202a", "#1f4fb4"
R_ROLL = np.array([[np.cos(ROLL), np.sin(ROLL)], [-np.sin(ROLL), np.cos(ROLL)]])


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
    gam = np.arccos(np.clip(np.sin(INC) * np.cos(phi), -1, 1)); b = b_of(r, gam)
    a = np.arctan2(np.sin(phi), np.cos(phi) * np.cos(INC))            # bearing on the sky, lens.py's alpha
    return np.column_stack([b * np.sin(a), -b * np.cos(a)])


def lens_star(beta, D, order):
    """Source points beta (N x 2, M) in a plane D behind the hole -> their first or second image, in M."""
    h = np.hypot(*beta.T); psi = np.arctan2(h, D); r = np.hypot(h, D)
    b = b_of(r, np.pi - psi if order == 0 else np.pi + psi)
    return (1 if order == 0 else -1) * beta / h[:, None] * b[:, None]


# ---------- the hand ----------
def wob(n, seed, amp, waves=5, closed=True):
    """Slow seeded wobble: a few low harmonics, zero mean."""
    rng = np.random.default_rng(seed); t = np.linspace(0, 2 * np.pi, n)
    k = np.arange(2, waves + 1) if closed else np.arange(1, waves + 1) * 0.5
    y = sum(rng.normal() / q * np.sin(q * t + rng.uniform(0, 6.28)) for q in k)
    return amp * y / np.abs(y).max()


def _res(c, n):
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(c, axis=0).T))]; u = np.linspace(0, s[-1], n)
    return np.column_stack([np.interp(u, s, c[:, 0]), np.interp(u, s, c[:, 1])])


def cut(strokes, poly, inside, minlen=1.2):
    """Parts of the strokes inside / outside a closed outline (another form's own edge)."""
    out, path = [], MPath(poly)
    for q in strokes:
        q = densify(np.asarray(q, float), 0.12); k = path.contains_points(q)
        out += [q[a:b] for a, b in runs(k if inside else ~k) if (b - a) * 0.12 > minlen]
    return out


def normal(c):
    t = np.gradient(c, axis=0); t /= np.maximum(np.hypot(*t.T), 1e-9)[:, None]
    return np.column_stack([-t[:, 1], t[:, 0]])


def band(c, w):
    """A loaded brush line: bristles at one exact pitch, side by side along c. Where the line swells a bristle joins at
    its outer side, where it thins one leaves (left and right in turn), so it is solid ink at every width."""
    n = normal(c); out = [c]
    for k in range(1, int(w.max() / 2 / P) + 2):
        for sgn, late in ((1, -0.25), (-1, 0.25)):
            out += [(c + sgn * n * k * P)[a:b] for a, b in runs(w / 2 >= (k + late) * P) if b - a > 12]
    return out


def flow_tone(base, poly, h=0.1, outline=True):
    """Tone inside a closed form: curves at equal steps from `base` (a true curve of the form), each running until it
    meets the form's own outline. Exact pitch everywhere, no seam."""
    from contourpy import contour_generator
    poly = np.vstack([poly, poly[:1]]); tree = cKDTree(densify(base, 0.05)); lo, hi = poly.min(0) - 1, poly.max(0) + 1
    xs, ys = np.arange(lo[0], hi[0], h), np.arange(lo[1], hi[1], h); X, Y = np.meshgrid(xs, ys); q = np.column_stack([X.ravel(), Y.ravel()])
    D = gaussian_filter(tree.query(q)[0].reshape(X.shape), 1.0); gen = contour_generator(xs, ys, D)
    edge, path, out = cKDTree(densify(poly, 0.05)), MPath(poly), [poly] if outline else []
    for k in range(0, int(D.max() / P) + 1):
        for c in ([base] if k == 0 else gen.lines(k * P)):
            c = densify(np.asarray(c), 0.1); ok = path.contains_points(c) & (edge.query(c)[0] > (0.47 if outline else 0.0))
            out += [c[i:j] for i, j in runs(ok) if j - i > 12]
    return out


# ---------- the signs ----------
def orbit(rp=4.84, ra=RA, phi0=np.radians(PHI0), chi0=-0.97 * np.pi, chi1=0.86 * np.pi):
    """Bound zoom-whirl orbit: exact timelike geodesic, chi = -pi and pi are farthest, 0 is closest."""
    f = lambda r: 1 - 2 / r
    L2 = (f(ra) - f(rp)) / (f(rp) / rp ** 2 - f(ra) / ra ** 2); E = np.sqrt(f(ra) * (1 + L2 / ra ** 2))
    chi = np.linspace(chi0, chi1, 9000); up, ua = 1 / rp, 1 / ra
    u = (up + ua) / 2 + (up - ua) / 2 * np.cos(chi)
    d = 1 / np.sqrt(1 - 2 * (up + ua + u)); phi = phi0 + np.r_[0, np.cumsum((d[1:] + d[:-1]) / 2 * np.diff(chi))]
    r = 1 / u; c = sky(see(r, phi)); c = np.column_stack([gaussian_filter1d(c[:, i], 12) for i in (0, 1)])
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(c, axis=0).T))]; g = np.linspace(0, s[-1], int(s[-1] / 0.25))
    r, phi, c = np.interp(g, s, r), np.interp(g, s, phi), np.column_stack([np.interp(g, s, c[:, i]) for i in (0, 1)])
    return c, r, phi, E / (1 - 2 / r), g


def disk_crescent(level=0.52):
    """Where the disk shines at more than `level` of its peak, as we receive it: inner and outer edge, tip to tip."""
    from contourpy import contour_generator
    L = Lens(60, wide=True); al = np.linspace(np.pi / 2, 5 * np.pi / 2, 500); r = np.geomspace(6.001, 45, 700)
    A, R = np.meshgrid(al, r, indexing="ij"); F = L.flux(0, A.ravel(), R.ravel())[0].reshape(A.shape)
    q = max(contour_generator(al, r, np.nan_to_num(F).T).lines(level * np.nanmax(F)), key=len)[:-1]
    q = np.roll(q, -int(q[:, 0].argmin()), axis=0); j = int(q[:, 0].argmax())
    e = [q[:j + 1], np.vstack([q[j:], q[:1]])[::-1]]; e.sort(key=lambda p: p[:, 1].mean())
    return [sky(L.image(0, p[:, 0], p[:, 1])) for p in e]


def star(order, beta0, D, size, seed=3, arms=6):
    """A hand-drawn star, held behind the hole and seen through it: leaf arms, mapped by the exact lens."""
    rng = np.random.default_rng(seed); strokes, outs = [], []
    for k in range(arms):
        a = 2 * np.pi * k / arms + rng.normal(0, 0.09); L = size * (1.0, 0.66)[k % 2] * rng.uniform(0.86, 1.12)
        t = np.linspace(0, 1, 120); w = 0.135 * size * np.sin(np.pi * t ** 0.6)
        bend = 0.07 * L * np.sin(np.pi * t) * rng.choice([-1, 1]); d = np.array([np.cos(a), np.sin(a)]); n = np.array([-d[1], d[0]])
        ax = np.outer(0.07 * size + t * L, d) + np.outer(bend, n)
        e = [sky(lens_star(beta0 + ax + np.outer(s * w, n), D, order)) for s in (1, -1)]
        arm = np.vstack([e[0], e[1][::-1]]); s = flow_tone(sky(lens_star(beta0 + ax, D, order)), arm, 0.06, outline=False)
        for other in outs: s = cut(s, disc_grow(other, 0.25), False)      # no arm is drawn twice at the heart
        strokes += s; outs.append(arm)
    return strokes, outs


def light_cone(r, bearing, h=13.0, seed=0):
    """Light cone of an event at distance r, time upward, the hole to the left (ingoing Eddington-Finkelstein):
    the ingoing edge always leans 45 deg to the hole, the outgoing one stands up as (1 - 2/r) / (1 + 2/r)."""
    v = C + S * r * np.array([np.cos(bearing), np.sin(bearing)]); out = []
    slope = (1 - 2 / r) / (1 + 2 / r)
    for s in (1, -1):                                                   # future above, past below
        a, b = np.array([-1.0, 1.0]) * h * s, np.array([slope, 1.0]) * h * s
        q = np.linspace(0, 1, 90); L = []
        ea = v + np.outer(q, a) + np.outer(0.07 * h * np.sin(np.pi * q), [0.7, 0.7 * s])       # hand-bowed sides
        eb = v + np.outer(q, b) + np.outer(0.07 * h * np.sin(np.pi * q), [-0.8, 0.2 * s])
        def arc(k):
            m = np.linspace(0, 1, 60); sag = 0.16 * np.hypot(*(ea[k] - eb[k]))
            return ea[k] + np.outer(m, eb[k] - ea[k]) + np.outer(4 * m * (1 - m) * sag, [0, s])
        edge = np.vstack([ea, arc(89)[1:-1], eb[::-1]])
        L = [edge]
        pitch = P / (h / 89.0)
        for k in np.arange(89 - pitch, 6, -pitch):
            i = int(k); f = k - i; c = arc(i) * (1 - f) + arc(i + 1) * f
            w = np.hypot(*(c[-1] - c[0])); e = min(0.42 / w, 0.45); L.append(_res(c, 200)[int(200 * e):200 - int(200 * e)])
        out.append((L, edge))
    return out


def ball(c0, R, toward, seed=8):
    """The orbiting body, lit by the disk: day side toward the hole, night side away, split by a bowed terminator."""
    d = toward / np.hypot(*toward); n = np.array([-d[1], d[0]]); t = np.linspace(-np.pi / 2, np.pi / 2, 200)
    rr = R * (1 + wob(400, seed, 0.03)); day = c0 + (rr[:200] * np.cos(t))[:, None] * d + (rr[:200] * np.sin(t))[:, None] * n
    night = c0 - (rr[200:] * np.cos(t))[:, None] * d + (rr[200:] * np.sin(t))[:, None] * n
    o = c0 - 1.15 * R * d; disc = np.vstack([day, night[::-1]]); v = np.linspace(-np.pi, np.pi, 1200)   # every curve turns about o
    arc = lambda q: o + q * (np.cos(v)[:, None] * d + np.sin(v)[:, None] * n)
    halves = []
    for q, keep_in in ((1.42 * R, False), (1.42 * R - GAP, True)):
        whole = np.vstack([disc, disc[:1]]); out = cut([whole], arc(q), keep_in) + cut([arc(q)], disc, True)
        for k in range(1, 60):
            z = q + (-k if keep_in else k) * P
            if z > 0.5: out += cut([arc(z)], disc_grow(disc, -0.42), True)
        halves.append(out)
    return halves[0], halves[1], disc


def piece():
    ink, red, blue = [], [], []
    c, r, phi, clock, g = orbit()
    w = 1.7 + 4.4 * (clock - clock.min()) / (clock.max() - clock.min())       # fat where its clock runs slow
    w = np.maximum(w * np.clip(g / 14, 0, 1) ** 0.8, 0.05)                    # it comes in from a point
    # the body rides the end of the line
    day, night, disc = ball(c[-1], 10.0, C - c[-1])
    # the line passes over its own earlier turns
    line = cross_over(c, w, band(c, w))
    line = cut(line, disc_grow(disc, GAP), False)
    tau = np.r_[0, np.cumsum(r[1:] ** 2 * np.diff(phi))]                      # proper time, up to the constant L
    beads = []
    for x in np.interp(tau[-1] * (np.arange(7) + 0.45) / 7.2, tau, np.arange(len(c))).astype(int):
        if r[x] < 12: continue
        t = np.linspace(0, 2 * np.pi, 80); p = c[x] + np.column_stack([np.cos(t), np.sin(t)]) * (2.4 * (1 + wob(80, x, 0.05)))[:, None]
        line = cut(line, disc_grow(p, 0.6), False); beads += [c[x] + (p - c[x]) * f for f in np.arange(1, 0.1, -P / 2.4)]
    # hole: a black body that swells a little, and its ring of light, thick on the side that turns toward us
    t = np.linspace(0, 2 * np.pi, 721); u = np.column_stack([np.cos(t), np.sin(t)]); wv = 1 + wob(721, 4, 0.03)
    hole = C + u * (BC * S * wv)[:, None]
    solid = [C + (hole - C) * f for f in np.arange(1, 0.004, -P / (BC * S))]
    road = cKDTree(c); from_under = lambda q: np.vstack([q[(k := int(road.query(q[:-1])[0].argmin())):-1], q[:k + 1]])
    solid = [from_under(q) for q in solid]                                    # loops start under the line, so no seam shows
    a0 = np.pi + ROLL; th = np.linspace(a0 - 2.05, a0 + 2.05, 600); q = np.cos((th - a0) / 2.05 * np.pi / 2) ** 1.3
    ri = np.interp(np.mod(th, 2 * np.pi), t, BC * S * wv) + 1.0; uu = np.column_stack([np.cos(th), np.sin(th)])
    ring = band(C + uu * (ri + 2.2 * q)[:, None], 4.4 * q)
    I, O = disk_crescent(); cres = np.vstack([I, O[::-1]]); aa = np.linspace(0, 2 * np.pi, 900)
    fill = flow_tone(sky(Lens(60, wide=True).image(0, aa, np.full(900, 6.001))), cres)          # steps from the disk's inner edge, r = 6
    under = lambda st: off_road(st, c, w, minlen=2.6)
    ink += beads; ink += cut(line, hole, False); blue += cut(line, hole, True)
    solid = under(solid); ink += cut(solid, cres, False); blue += cut(solid, cres, True)
    red += under(cut(fill, disc_grow(hole, GAP), False)); red += under(cut(ring, cres, False)); blue += under(cut(ring, cres, True))
    for o in (0, 1):
        s, arms = star(o, *STAR); s = under(s); blue += cut(s, cres, False); ink += cut(s, cres, True)
        for p in arms:
            red = cut(red, disc_grow(p, 0.0), False, 1.0)
    for rr, be, h in CONES:
        (f, _), (p, _) = light_cone(rr, np.radians(be), h); blue += f; ink += p
    red += day; ink += night
    return {"layers": [("disk light", REDC, red), ("starlight", BLUEC, blue), ("matter", INK, ink)], "bounds": (0, 0, W0, H0)}


SB = np.radians(131) - ROLL                 # the star's true bearing from the hole
STAR = (9.0 * np.array([np.cos(SB), np.sin(SB)]), 27.0, 3.5)
CONES = [(21.0, -13, 21), (9.8, 26, 8.5)]            # r (M), bearing on the sheet, half height (mm)


def disc_grow(p, d):
    m = p.mean(0); v = p - m; h = np.hypot(*v.T)[:, None]
    return m + v * (h + d) / h


def off_road(strokes, c, w, grow=GAP, minlen=1.2):
    """Strokes with the parts under the line removed, up to the line's own edge."""
    tree = cKDTree(c); out = []
    for q in strokes:
        q = densify(np.asarray(q, float), 0.12); d, i = tree.query(q)
        out += [q[a:b] for a, b in runs(d > w[i] / 2 + grow) if (b - a) * 0.12 > minlen]
    return out


def cross_over(c, w, strands):
    """Where the line meets itself, the later pass lies on top."""
    tree = cKDTree(c); N = len(c); out = []
    for q in strands:
        q = np.asarray(q); own = tree.query(q)[1]; k0 = own.copy()
        # index along the line of each strand point: the strand was built from consecutive samples
        base = int(np.round(np.median(k0 - np.arange(len(q)))))
        idx = np.clip(np.arange(len(q)) + base, 0, N - 1); keep = np.ones(len(q), bool)
        for j, nb in enumerate(tree.query_ball_point(q, w.max() / 2 + GAP)):
            nb = np.asarray(nb); nb = nb[nb > idx[j] + 80]
            if len(nb) and (np.hypot(*(c[nb] - q[j]).T) < w[nb] / 2 + GAP).any(): keep[j] = False
        out += [q[a:b] for a, b in runs(keep) if b - a > 5]
    return out
