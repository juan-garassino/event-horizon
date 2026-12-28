"""Curator's own earlier round, kept as a working example of the kit (run from scripts via PYTHONPATH=studio/kit). Design round r03: full-page representations. Lines run to the page edge; the only cuts are the page
frame, the horizon/shadow, and the ghost where the disk in front covers it. usage: round3.py OUT [names]"""
import sys, json
import numpy as np
from scipy.interpolate import griddata
from scipy.ndimage import gaussian_filter
from scipy.integrate import quad
import matplotlib.pyplot as plt
from lens import *
from eventHorizon.physics.geodesics import impact_parameter

out = sys.argv[1]; only = set(sys.argv[2:])
def want(n): return not only or n in only
WIN = (-36.0, -21.5, 36.0, 27.04)                     # world window that maps exactly onto the A4 drawing area
ANG = np.linspace(0, 2 * np.pi, 2881) + np.pi / 2
needs_lens = not only or only - {"tilt_fan", "light_paths", "lensed_sky"}
if needs_lens:
    L = Lens(80, wide=True); RIN, ROUT = L.r[0] + 1e-6, L.r[-1] - 1e-6
    def ring(n, r): return L.image(n, ANG, np.full_like(ANG, r))
    def ghost_gap(radii):
        """Ghost arcs that are really visible: in the gap between the shadow and the disk's inner edge."""
        res = []
        for r in sorted(radii, reverse=True):
            g = ring(1, r); res += split(g, ~L.covered(g))
        return res
    GHOST = ("ghost", RED, ghost_gap(np.geomspace(6.5, 150, 9)), 0.6)
def contour(X, Y, Z, levels):
    fig, ax = plt.subplots(); cs = ax.contour(X, Y, Z, levels=levels); plt.close(fig)
    return [np.asarray(s) for lev in cs.allsegs for s in lev if len(s) > 6]
infos = []

if want("isoradials"):
    radii = np.geomspace(6.0, 158, 22)
    infos.append(finish("isoradials", [("direct", BLACK, [ring(0, min(max(r, RIN), ROUT)) for r in radii]), GHOST], out, bounds=WIN))

if want("spiral"):
    t = np.linspace(0, 1, 140000); turns = 30; k = np.log(158 / 6.2)
    r = 6.2 * np.exp(k * t); a = 2 * np.pi * turns * t + np.pi / 2
    xy = L.image(0, a, r); F, _ = L.flux(0, a, r); tone = (F / np.nanmax(F)) ** 0.5
    gap = np.hypot(*(L.image(0, a, np.clip(r * np.exp(k / turns), RIN, ROUT)) - xy).T)
    amp = np.minimum(0.5 * tone, 0.34 * np.nan_to_num(gap, nan=0.0))
    d = np.gradient(xy, axis=0); nrm = np.column_stack([-d[:, 1], d[:, 0]]) / (np.hypot(*d.T)[:, None] + 1e-12)
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(xy, axis=0).T))]
    infos.append(finish("spiral", [("direct", BLACK, split(xy + nrm * (amp * np.sin(2 * np.pi * s / 0.5))[:, None])), GHOST], out, bounds=WIN))

if want("graph_paper"):
    res = []
    for c in np.arange(-157.5, 158, 5):
        u = np.linspace(-160, 160, 9000)
        for X, Y in ((np.full_like(u, c), u), (u, np.full_like(u, c))):
            r = np.hypot(X, Y); a = np.mod(np.arctan2(Y, X) + np.pi / 2, 2 * np.pi)
            res += split(L.image(0, a, r), (r > RIN) & (r < ROUT))
    infos.append(finish("graph_paper", [("inner edge", BLACK, [ring(0, RIN)]), ("direct", BLACK, res), GHOST], out, bounds=WIN))

if want("ridgeline") or want("isoredshift"):
    aa, rr = np.meshgrid(np.linspace(0, 2 * np.pi, 1100), np.geomspace(6.001, 159.9, 420))
    a, r = aa.ravel(), rr.ravel(); P0 = L.image(0, a, r); F0, Z0 = L.flux(0, a, r)
    gx, gy = np.meshgrid(np.linspace(WIN[0] - 1, WIN[2] + 1, 1300), np.linspace(WIN[1] - 1, WIN[3] + 1, 880))
    G = np.column_stack([gx.ravel(), gy.ravel()]); inside = L.covered(G).reshape(gx.shape); ok0 = np.isfinite(P0).all(1)
    fd = np.nan_to_num(griddata(P0[ok0], F0[ok0], G, method="linear")).reshape(gx.shape) * inside
    zd = griddata(P0[ok0], Z0[ok0], G, method="linear").reshape(gx.shape)
    rd = griddata(P0[ok0], r[ok0], G, method="linear").reshape(gx.shape)

if want("ridgeline"):
    x = gx[0]; field = gaussian_filter(fd, 2.5); amp = 7.0 / np.sqrt(field.max()); strokes = []; env = np.full_like(x, -np.inf)
    for y0 in np.linspace(WIN[1] - 0.5, WIN[3] - 1.0, 62):
        prof = field[np.argmin(np.abs(gy[:, 0] - y0))]; yy = y0 + amp * np.sqrt(prof)
        vis = yy > env + 1e-9; env = np.maximum(env, yy); strokes += split(np.column_stack([x, yy]), vis)
    infos.append(finish("ridgeline", [("profiles", BLACK, strokes)], out, bounds=WIN))

if want("isoredshift"):
    Z = gaussian_filter(np.where(np.isfinite(zd), zd, 1.0), 1.2); Z = np.where(inside & (rd > 6.4), Z, np.nan)
    blue = contour(gx, gy, Z, np.arange(0.70, 0.999, 0.02)); red = contour(gx, gy, Z, np.arange(1.02, 1.62, 0.02)); zero = contour(gx, gy, Z, [1.0])
    infos.append(finish("isoredshift", [("inner edge + no shift", BLACK, [ring(0, RIN)] + zero), ("approaching", BLUE, blue), ("receding", RED, red)], out, bounds=WIN))

if want("unrolled"):
    al = np.linspace(-np.pi, np.pi, 2001) + np.pi; d, g = [], []     # bottom of the image at the page centre
    for r in np.geomspace(6.0, 158, 40):
        d += split(np.column_stack([al, 1.15 * np.log(L.b(0, al, np.full_like(al, min(max(r, RIN), ROUT))))]))
    for r in np.geomspace(6.5, 150, 7):
        g += split(np.column_stack([al, 1.15 * np.log(L.b(1, al, np.full_like(al, r)))]))
    crit = [np.column_stack([al, np.full_like(al, 1.15 * np.log(BC))])]
    infos.append(finish("unrolled", [("direct", BLACK, d), ("critical line", RED, crit), ("ghost", RED, g, 0.6)], out))

if want("tilt_fan"):
    a = np.linspace(0, 2 * np.pi, 1441) + np.pi / 2; d = []; R0 = 16.0; hole = 0.28
    def curve(inc, n):
        b = impact_parameter(np.mod(a, 2 * np.pi), R0, np.radians(inc), n, 1.0)
        return np.column_stack([b * np.cos(a - np.pi / 2), b * np.sin(a - np.pi / 2)])
    for inc in np.arange(2, 86.1, 4.0):
        c = curve(inc, 0)      # every curve passes the same two points: leave one small clean eye there
        d += split(c, np.minimum(np.hypot(c[:, 0] - R0, c[:, 1]), np.hypot(c[:, 0] + R0, c[:, 1])) > hole)
    g = [q for inc in (86, 62, 38, 14) for q in split(curve(inc, 1))]
    eyes = [np.column_stack([sx * R0 + hole * np.cos(ANG), hole * np.sin(ANG)]) for sx in (1, -1)]
    infos.append(finish("tilt_fan", [("direct", BLACK, d + eyes), ("ghost", RED, g, 0.6)], out, bounds=(-27.5, -19.5, 27.5, 17.6)))

def deflection_table():
    bs = BC + np.geomspace(0.01, 600, 700); res = []
    for b in bs:
        up = np.roots([2, -1, 0, 1 / b ** 2]).real; up = np.sort(up[up > 0])[0]
        f = lambda w: 2 * w / np.sqrt(max(1 / b ** 2 - (up - w * w) ** 2 + 2 * (up - w * w) ** 3, 1e-300))
        res.append(2 * quad(f, 0, np.sqrt(up), limit=200)[0] - np.pi)
    return bs, np.array(res)

if want("light_paths"):
    WL = (-26.0, -17.5, 26.0, 17.56)
    def ray(b, x0=60.0, h=2e-3):
        phi = np.arctan2(abs(b), x0); u = np.sin(phi) / abs(b); du = np.cos(phi) / abs(b); pts = []
        f = lambda u, du: (du, 3 * u * u - u)
        while True:
            pts.append((np.cos(phi) / u, np.sign(b) * np.sin(phi) / u))
            if u > 0.5: return np.array(pts), True
            if u < 1 / 90 and du < 0 or phi > 8 * np.pi: return np.array(pts), False
            k1 = f(u, du); k2 = f(u + h / 2 * k1[0], du + h / 2 * k1[1]); k3 = f(u + h / 2 * k2[0], du + h / 2 * k2[1]); k4 = f(u + h * k3[0], du + h * k3[1])
            u += h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]); du += h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1]); phi += h
    bs = np.r_[np.arange(0.5, 5.0, 0.75), BC - 0.015, BC + 0.015, np.arange(5.75, 17.6, 0.75)]
    esc, cap = [], []
    for b in np.r_[bs, -bs]:
        p, c = ray(b); (cap if c else esc).append(p[::15])
    th = np.radians(10.0); dv = np.array([np.cos(th), np.sin(th)]); circ = lambda R: np.column_stack([R * np.cos(ANG), R * np.sin(ANG)])
    infos.append(finish("light_paths", [("horizon + disk", BLACK, [circ(2.0)] + [np.outer([6, 60], sg * dv) for sg in (1, -1)]),
                                        ("escaping", BLACK, esc), ("captured + photon sphere", RED, [circ(3.0)] + cap)], out, bounds=WL))

if want("lensed_sky"):
    WS = (-30.0, -20.2, 30.0, 20.25); D = 55.0
    bs, de = deflection_table()
    gx2, gy2 = np.meshgrid(np.linspace(WS[0], WS[2], 1800), np.linspace(WS[1], WS[3], 1214)); b = np.hypot(gx2, gy2); psi = np.arctan2(gy2, gx2)
    Th = np.where(b > BC + 0.42, b / D - np.interp(b, bs, de), np.nan)      # where on the sky this ray came from (0 = straight behind)
    v = np.stack([np.sin(Th) * np.cos(psi), np.sin(Th) * np.sin(psi), np.cos(Th)])
    ax_ = np.array([0.35, 0.9, 0.25]); ax_ /= np.linalg.norm(ax_); e1 = np.cross(ax_, [0, 0, 1.0]); e1 /= np.linalg.norm(e1); e2 = np.cross(ax_, e1)
    lat = np.degrees(np.arcsin(np.clip(np.tensordot(ax_, v, 1), -1, 1))); lon = np.arctan2(np.tensordot(e2, v, 1), np.tensordot(e1, v, 1))
    par = contour(gx2, gy2, lat, np.arange(-80, 81, 8)); mer = contour(gx2, gy2, np.sin(18 * lon), [0.0])
    plain_lat = np.degrees(np.arcsin(np.clip(np.tensordot(ax_, np.stack([b / D * np.cos(psi), b / D * np.sin(psi), np.sqrt(np.clip(1 - (b / D) ** 2, 0, 1))]), 1), -1, 1)))
    shadow = [np.column_stack([BC * np.cos(ANG), BC * np.sin(ANG)])]
    infos.append(finish("lensed_sky", [("shadow", BLACK, shadow), ("parallels", BLACK, par), ("meridians", RED, mer)], out, bounds=WS))

json.dump(infos, open(f"{out}/info_{'_'.join(sorted(only)) or 'all'}.json", "w"), indent=1, default=float)
