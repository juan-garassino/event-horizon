"""Curator's own earlier round, kept as a working example of the kit (run from scripts via PYTHONPATH=studio/kit). Design round r02: answers the r01 critique + two new plates. usage: round2.py OUT_DIR [names...]"""
import sys, json
import numpy as np
from scipy.interpolate import griddata
from scipy.ndimage import gaussian_filter
from scipy.integrate import quad
import matplotlib.pyplot as plt
from lens import *
from eventHorizon.physics.geodesics import impact_parameter

out = sys.argv[1]; only = set(sys.argv[2:]); L = Lens(80); RIN, ROUT = L.r[0], L.r[-1]
ANG = np.linspace(0, 2 * np.pi, 1441) + np.pi / 2          # start/end on the right side, not bottom centre
def ring(n, r): return L.image(n, ANG, np.full_like(ANG, r))
EDGES = [ring(0, RIN + 1e-6), ring(0, ROUT - 1e-6)]
def ghost_rings(radii):
    """Visible ghost arcs, outermost first so the thin ring over the shadow is drawn once."""
    res = []
    for r in sorted(radii, reverse=True):
        g = ring(1, r); res += split(g, ~L.covered(g))
    return res
def contour(X, Y, Z, levels):
    fig, ax = plt.subplots(); cs = ax.contour(X, Y, Z, levels=levels); plt.close(fig)
    return [np.asarray(s) for lev in cs.allsegs for s in lev if len(s) > 6]
infos = []
def want(n): return not only or n in only

if want("isoradials"):
    radii = np.arange(6, 50.1, 4)
    infos.append(finish("isoradials", [("direct", BLACK, [ring(0, min(max(r, RIN + 1e-6), ROUT - 1e-6)) for r in radii]),
                                       ("ghost", RED, ghost_rings(radii[::1]))], out, spacing=0.7, minlen=4))

if want("spiral"):
    t = np.linspace(0, 1, 60000); turns = 24; dr = (ROUT - RIN - 0.6) / turns
    r = RIN + 0.3 + (ROUT - RIN - 0.6) * t; a = 2 * np.pi * turns * t + np.pi / 2
    xy = L.image(0, a, r); F, _ = L.flux(0, a, r); tone = (F / np.nanmax(F)) ** 0.55
    gap = np.hypot(*(L.image(0, a, np.clip(r + dr, RIN, ROUT)) - xy).T)       # distance to the next turn
    amp = np.minimum(0.5 * tone, 0.36 * np.nan_to_num(gap, nan=0.0))
    d = np.gradient(xy, axis=0); nrm = np.column_stack([-d[:, 1], d[:, 0]]) / (np.hypot(*d.T)[:, None] + 1e-12)
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(xy, axis=0).T))]
    wob = xy + nrm * (amp * np.sin(2 * np.pi * s / 0.55))[:, None]
    infos.append(finish("spiral", [("direct", BLACK, split(wob)), ("ghost", RED, ghost_rings(np.linspace(8, 48, 8)))], out, spacing=0.7, minlen=4))

if want("graph_paper"):
    def lines(n):
        res = []
        for c in np.arange(-47.5, 48, 5):
            u = np.linspace(-50, 50, 2500)
            for X, Y in ((np.full_like(u, c), u), (u, np.full_like(u, c))):
                r = np.hypot(X, Y); a = np.mod(np.arctan2(Y, X) + np.pi / 2, 2 * np.pi)
                xy = L.image(n, a, r); ok = (r > RIN) & (r < ROUT)
                if n: ok &= ~L.covered(xy)
                res += split(xy, ok)
        return res
    infos.append(finish("graph_paper", [("edges", BLACK, EDGES), ("direct", BLACK, lines(0)), ("ghost", RED, lines(1))], out, spacing=0.5, retrace=12, minlen=3))

if want("orbit_streaks"):
    aa, rr = np.meshgrid(ANG, L.r); FMAX = np.nanmax(L.flux(0, aa.ravel(), rr.ravel())[0])
    res = []
    for k, r in enumerate(RIN + 0.3 + (ROUT - RIN - 0.6) * np.linspace(0, 1, 40) ** 1.35):
        a = np.linspace(0, 2 * np.pi, 6000); rr_ = np.full_like(a, r); xy = L.image(0, a, rr_); F, _ = L.flux(0, a, rr_)
        s = np.r_[0, np.cumsum(np.hypot(*np.diff(xy, axis=0).T))]; cell = 4.2      # world units, about 11 mm
        ncell = max(int(s[-1] / cell), 3); edges = np.linspace(0, s[-1], ncell + 1)
        for j, (e0, e1) in enumerate(zip(edges[:-1], edges[1:])):
            mid = 0.5 * (e0 + e1) + (k % 3) * (e1 - e0) / 3; i = min(np.searchsorted(s, mid % s[-1]), len(F) - 1)
            tone = min((F[i] / FMAX) ** 0.5, 1.0)
            if tone < 0.12: continue
            half = 0.5 * (e1 - e0) * min(tone * 1.25, 0.9)
            seg = xy[(s >= mid - half) & (s <= mid + half)]
            if len(seg) > 2: res.append(seg)
    infos.append(finish("orbit_streaks", [("edges", BLACK, EDGES), ("direct", BLACK, res), ("ghost", RED, ghost_rings(np.linspace(8, 48, 8)))], out, spacing=0.6, minlen=2.5))

if want("ridgeline") or want("isoredshift"):
    aa, rr = np.meshgrid(np.linspace(0, 2 * np.pi, 900), np.linspace(RIN + 1e-3, ROUT - 1e-3, 320))
    a, r = aa.ravel(), rr.ravel(); P0 = L.image(0, a, r); F0, Z0 = L.flux(0, a, r); P1 = L.image(1, a, r); F1, _ = L.flux(1, a, r)
    gx, gy = np.meshgrid(np.linspace(-50, 50, 1000), np.linspace(-16, 24, 640))
    G = np.column_stack([gx.ravel(), gy.ravel()]); inside = L.covered(G).reshape(gx.shape)
    ok0 = np.isfinite(P0).all(1); ok1 = np.isfinite(P1).all(1)
    fd = np.nan_to_num(griddata(P0[ok0], F0[ok0], G, method="linear")).reshape(gx.shape) * inside
    zd = griddata(P0[ok0], Z0[ok0], G, method="linear").reshape(gx.shape)
    rd = griddata(P0[ok0], r[ok0], G, method="linear").reshape(gx.shape)
    fg = np.nan_to_num(griddata(P1[ok1], F1[ok1], G, method="linear")).reshape(gx.shape) * ~inside

if want("ridgeline"):
    x = gx[0]; amp = 8.0 / np.sqrt(fd.max()); layers = []
    for field, colour, label in ((gaussian_filter(fd, 3), BLACK, "disk"), (gaussian_filter(fg, 3), RED, "ghost")):
        strokes = []; env = np.full_like(x, -np.inf)
        for y0 in np.linspace(-15.5, 23.5, 44):
            prof = field[np.argmin(np.abs(gy[:, 0] - y0))]; h = amp * np.sqrt(prof)
            yy = y0 + h; vis = (yy > env + 1e-9) & (h > 0.04); env = np.maximum(env, np.where(h > 0.04, yy, -np.inf))
            strokes += split(np.column_stack([x, yy]), vis)
        layers.append((label, colour, strokes))
    infos.append(finish("ridgeline", layers, out, spacing=0.4, retrace=8, minlen=3))

if want("isoredshift"):
    Z = gaussian_filter(np.where(np.isfinite(zd), zd, 1.0), 1.5); Z = np.where(inside & (rd > 7.2) & (rd < ROUT - 0.3), Z, np.nan)
    v = Z[np.isfinite(Z)]; lev = np.quantile(v, np.linspace(0.04, 0.96, 24))      # equal-area levels
    blue = contour(gx, gy, Z, lev[lev < 1]); red = contour(gx, gy, Z, lev[lev > 1]); zero = contour(gx, gy, Z, [1.0])
    infos.append(finish("isoredshift", [("edges", BLACK, EDGES + zero), ("approaching", BLUE, blue), ("receding", RED, red),
                                        ], out, spacing=0.5, retrace=10, minlen=4))

if want("tilt_fan"):
    a = np.linspace(0, 2 * np.pi, 721) + np.pi / 2; d = []; incs = np.arange(4, 76.1, 4.5)
    for k, inc in enumerate(incs):
        b = impact_parameter(np.mod(a, 2 * np.pi), 20.0, np.radians(inc), 0, 1.0)
        c = np.column_stack([b * np.cos(a - np.pi / 2), b * np.sin(a - np.pi / 2)])
        stop = 0.5 + 0.35 * (k % 4)                                              # staggered stop before the two poles
        d += split(c, np.minimum(np.hypot(c[:, 0] - 20, c[:, 1]), np.hypot(c[:, 0] + 20, c[:, 1])) > stop)
    g = []
    for inc in (76, 52, 28, 4):
        b = impact_parameter(np.mod(a, 2 * np.pi), 20.0, np.radians(inc), 1, 1.0)
        g += split(np.column_stack([b * np.cos(a - np.pi / 2), b * np.sin(a - np.pi / 2)]))
    infos.append(finish("tilt_fan", [("direct", BLACK, d), ("ghost", RED, g)], out, spacing=0.6, minlen=5))

def deflection_table():
    bs = BC + np.geomspace(0.02, 400, 500); res = []
    for b in bs:
        up = np.roots([2, -1, 0, 1 / b ** 2]).real; up = np.sort(up[up > 0])[0]
        f = lambda w: 2 * w / np.sqrt(max(1 / b ** 2 - (up - w * w) ** 2 + 2 * (up - w * w) ** 3, 1e-300))
        res.append(2 * quad(f, 0, np.sqrt(up), limit=200)[0] - np.pi)
    return bs, np.array(res)

if want("light_paths"):
    def ray(b, x0=42.0, h=2e-3):
        phi = np.arctan2(abs(b), x0); u = np.sin(phi) / abs(b); du = np.cos(phi) / abs(b); pts = []
        f = lambda u, du: (du, 3 * u * u - u)
        while True:
            pts.append((np.cos(phi) / u, np.sign(b) * np.sin(phi) / u))
            if u > 0.5: return np.array(pts), True
            if u < 1 / 60 and du < 0 or phi > 8 * np.pi: return np.array(pts), False
            k1 = f(u, du); k2 = f(u + h / 2 * k1[0], du + h / 2 * k1[1]); k3 = f(u + h / 2 * k2[0], du + h / 2 * k2[1]); k4 = f(u + h * k3[0], du + h * k3[1])
            u += h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]); du += h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1]); phi += h
    bs = np.r_[np.arange(0.6, 5.0, 0.8), BC - 0.02, BC + 0.02, np.arange(6.0, 18.6, 1.0)]
    esc, cap = [], []; RC = 18.5
    for b in np.r_[bs, -bs]:
        p, c = ray(b); p = p[::20]
        (cap if c else esc).extend(split(p, np.hypot(*p.T) < RC))
    th = np.radians(10.0); dv = np.array([np.cos(th), np.sin(th)]); circ = lambda R: np.column_stack([R * np.cos(ANG), R * np.sin(ANG)])
    infos.append(finish("light_paths", [("hole, disk, frame", BLACK, [circ(2.0), circ(RC)] + [np.outer([6, RC], sg * dv) for sg in (1, -1)]),
                                        ("escaping", BLACK, esc), ("captured + photon sphere", RED, [circ(3.0)] + cap)], out, spacing=0.4, retrace=6, minlen=3))

# NEW: unrolled map - screen angle across, impact parameter up; direct image, ghost and photon ring as bands
if want("unrolled"):
    al = np.linspace(0, 2 * np.pi, 1441); d, g = [], []
    for r in np.linspace(RIN + 1e-3, ROUT - 1e-3, 34):
        d += split(np.column_stack([al, np.log(L.b(0, al, np.full_like(al, r)))]))
    for r in np.linspace(RIN + 1e-3, ROUT - 1e-3, 12):
        g += split(np.column_stack([al, np.log(L.b(1, al, np.full_like(al, r)))]))
    crit = [np.column_stack([al, np.full_like(al, np.log(BC))])]
    sc = 1.9   # stretch so the page is filled
    S_ = lambda st: [q * [1, sc] for q in st]
    infos.append(finish("unrolled", [("direct", BLACK, S_(d)), ("ghost + critical line", RED, S_(crit + g))], out, spacing=0.5, retrace=8, minlen=4))

# NEW: lensed sky - no disk at all; a tilted globe grid behind the hole, bent by the deflection of light
if want("lensed_sky"):
    bs, de = deflection_table()
    gx2, gy2 = np.meshgrid(np.linspace(-28, 28, 1400), np.linspace(-19.5, 19.5, 980)); b = np.hypot(gx2, gy2); psi = np.arctan2(gy2, gx2)
    Th = np.interp(b, bs, de) - b / 400.0 * 0 ; Th = np.where(b > BC + 0.02, Th, np.nan)       # source angle from the point straight behind
    v = np.stack([np.sin(Th) * np.cos(psi), np.sin(Th) * np.sin(psi), np.cos(Th)])            # direction on the sky (z = straight behind, deflected back toward centre)
    v[0] *= -1; v[1] *= -1
    t = np.radians(28); ax_ = np.array([np.sin(t) * 0.8, np.cos(t), np.sin(t) * 0.6]); ax_ /= np.linalg.norm(ax_)
    e1 = np.cross(ax_, [0, 0, 1.0]); e1 /= np.linalg.norm(e1); e2 = np.cross(ax_, e1)
    lat = np.arcsin(np.clip(np.tensordot(ax_, v, 1), -1, 1)); lon = np.arctan2(np.tensordot(e2, v, 1), np.tensordot(e1, v, 1))
    par = contour(gx2, gy2, lat, np.radians(np.arange(-75, 76, 15)))
    mer = contour(gx2, gy2, np.where(np.abs(np.cos(6 * lon)) > 0.15, np.sin(6 * lon), np.nan) * 0 + np.sin(6 * lon), [0.0])
    mer = [m for q in mer for m in split(q)]
    shadow = [np.column_stack([BC * np.cos(ANG), BC * np.sin(ANG)])]
    infos.append(finish("lensed_sky", [("shadow", BLACK, shadow), ("parallels", BLACK, par), ("meridians", RED, mer)], out,
                        bounds=(-28, -19.5, 28, 19.5), spacing=0.6, retrace=4, minlen=3))

json.dump(infos, open(f"{out}/info_{'_'.join(sorted(only)) or 'all'}.json", "w"), indent=1, default=float)
