"""One-line spiral, round 10, line opus-b: THE COMB, finished. Lengths in page mm, M = 1.

Two pen strokes. Black: a thread wound on the disk, by light that comes over the hole (image order 0). Red: a second thread
on the same disk, by light that went round the hole (order 1). One scale for both: crest-to-trough length in mm =
CREST * (F / Fmax)^POWER, F the observed flux of the place on the disk. Where a black band stands in front of the red, the red light is
stopped: there the red is still, a plain line passing under the band.
The black does not stop at r = 2: it winds on over the horizon itself, in equal steps of latitude from the equator
(where the disk plane meets it) to the pole, each point placed by the light ray that lands there. The red falls from 6M as matter
that started from rest far away, and closes on the horizon's equator as its own light shows it: the edge of the shadow."""
import sys; from pathlib import Path
import numpy as np
sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if p.name == "spiral") / "data"))
import physics as P
from scipy.interpolate import CubicSpline
from scipy.ndimage import gaussian_filter1d, minimum_filter1d
from scipy.spatial import cKDTree

TAU = 2 * np.pi
CFG = dict(incl=74, S=7.7, at=(180, 119), roll=-28, crest=27., power=.72, wave=(1.15, 1.3), smooth=22., soft=.15, least=1.02, halo=1.0, turns=21, phase=(.35, 0.), frame=True)
# where each thread is led, from the arrival inwards: sky angle in degrees, counted on from the first turn (0 below the hole, 90 receding, 180 above,
# 270 approaching) and either r in M or, for the turns laid by eye, the distance in mm from the hole's centre on the page; then r = 6M at azimuth `six`
BLACK = dict(start=60, knots=((180, 17.6, 0), (270, 21.6, 0), (300, 0, 88.), (330, 0, 67.), (360, 0, 66.5), (390, 0, 68.), (420, 0, 77.), (450, 0, 101.), (480, 0, 92.),
             (540, 14.0, 0), (630, 15.5, 0), (675, 0, 52.), (690, 0, 45.), (720, 0, 41.), (750, 0, 43.5), (780, 0, 56.), (810, 0, 83.), (840, 0, 79.),
             (900, 10.1, 0), (990, 9.4, 0), (1080, 7.3, 0)), six=1200, p0=3.0)
RED = dict(start=184, knots=((45, 52., 0), (60, 36., 0), (90, 40., 0), (180, 48., 0), (270, 49., 0), (285, 47., 0), (300, 33., 0), (315, 17.5, 0), (330, 11.5, 0),
           (360, 10.2, 0), (390, 8.2, 0), (405, 7.0, 0)), six=572, p0=21.77)


class Winding:
    """r(phi): arrival from infinity, 1/r smooth through the knots, free fall inside 6M; depth() goes on below 0 past r = 2."""
    def __init__(self, n, C, start, knots, six, p0):
        I = np.radians(C["incl"]); self.phi0, self.phi6, self.soft = np.radians(start), np.radians(six), C["soft"]; e = .03
        self.mid = lambda phi: (phi + P.sky_angle(phi - n * np.pi, I)) / 2          # the parameter: smooth at the tips and in front alike
        far = np.geomspace(2, 400, 4000); t, q = [self.phi0], [0.]
        for al, r, mm in knots:
            al = np.radians(al); t.append(P.azimuth(al, I) + n * np.pi); q.append(1 / (r or np.interp(mm / C["S"], P.b(n, np.full(4000, al), far, I), far)))
        t += [self.phi6, self.phi6 + e]; q += [1 / 6, 1 / (6 - e * p0 / TAU)]
        self.curve = CubicSpline(self.mid(np.array(t)), q)
        self.fr = np.linspace(6, 2, 4001); self.fall = P.plunge(self.fr, P.inflow(p0)); self.phih = self.phi6 + self.fall[-1]
        self.end = (self.fr[-1] - self.fr[-40]) / (self.fall[-1] - self.fall[-40])
    def depth(self, phi, rate=0.):
        """r - 2 down to the horizon, eased over `soft` M into a steady -rate per radian beyond it."""
        x = phi - self.phi6; q = np.interp(x, self.fall, self.fr) - 2 + self.end * np.clip(x - self.fall[-1], 0, None)
        g = -rate * (phi - self.phih)
        return np.where(x < 0, 1 / np.maximum(self.curve(self.mid(np.clip(phi, self.phi0, self.phi6))), 1 / 399) - 2,
                        g + self.soft * np.logaddexp(0, (q - g) / self.soft))


def cum(y, x): return np.r_[0, np.cumsum((y[1:] + y[:-1]) / 2 * np.diff(x))]
def inside(q): return (q[:, 0] > 15) & (q[:, 0] < 282) & (q[:, 1] > 15) & (q[:, 1] < 195)
def arc(p): return np.r_[0, np.cumsum(np.hypot(*np.diff(p, axis=0).T))]

_psi = np.linspace(0, np.pi, 1441)
_land = np.r_[0, P._solve(_psi[1:], np.full(1440, 2.0))]        # impact parameter of the ray that lands on r = 2 after turning psi


def globe(lat, phi, I):
    """Image (b, sky angle) of the horizon's own point at latitude lat over the disk plane and azimuth phi, by the direct ray."""
    f, g = np.cos(lat) * np.cos(phi), np.sin(lat)
    down, right, us = f * np.cos(I) - g * np.sin(I), np.cos(lat) * np.sin(phi), f * np.sin(I) + g * np.cos(I)
    return np.interp(np.arccos(np.clip(us, -1, 1)), _psi, _land), np.arctan2(right, down)


def page(b, a, C):                                      # y down; a positive roll lowers the approaching (left) side
    x, y = b * C["S"] * np.sin(a), b * C["S"] * np.cos(a); R = np.radians(C["roll"]); c, s = np.cos(R), np.sin(R)
    return np.column_stack([C["at"][0] + c * x + s * y, C["at"][1] - s * x + c * y])


def thread(n, kw, C, front=None):
    """One stroke. front: (tree, half width) of the bands that stand before this thread."""
    I = np.radians(C["incl"]); w = Winding(n, C, **kw); rate = 0.
    stop = w.phih + .9
    if n == 0: rate = np.pi / 2 / (C["turns"] * TAU)
    a0, a1 = P.sky_angle(np.array([w.phi0 + 1e-4, stop]) - n * np.pi, I)
    a = np.linspace(a0, a1, 40000); azim = lambda a: P.azimuth(a, I) + n * np.pi
    k2 = 2.6                                            # M of depth outside per radian of latitude inside: the eased bend has one slope
    p = page(P.b(n, a, np.clip(2 + w.depth(azim(a), rate * k2), 2, 400), I), a, C)
    s = arc(p); out = np.flatnonzero(~inside(p) & (azim(a) < w.phi6)); i = out[-1] if len(out) else 0
    t = np.arange(max(s[i] - 8, 0), s[-1], .03); a = np.interp(t, s, a); y = w.depth(azim(a), rate * k2); r = 2 + np.maximum(y, 0)
    b = P.b(n, a, np.clip(r, 2, 400), I); p = page(b, a, C)
    F = np.where(r > 6, P.flux(n, a, np.maximum(r, 6.0001), I)[0], 0) / P.flux_peak(I)
    size = C["crest"] * F ** C["power"]
    size = size * np.clip((size - .25) / .6, 0, 1)      # thinner than the pen: still
    g = np.gradient(gaussian_filter1d(p, 10, axis=0), axis=0); ang = np.unwrap(np.arctan2(g[:, 1], g[:, 0]))
    soft = gaussian_filter1d(ang, C["smooth"] / .03, mode="nearest")
    lean = np.clip(ang - soft, -1.1, 1.1); soft = ang - lean
    d = np.column_stack([np.sin(soft), -np.cos(soft)])  # square to the line; the swing is symmetric
    up = dn = size / 2
    if front is not None:                               # a black band in front stops this light: the swing ends short of its edge
        tree, half = front; free = []
        for sg in (1, -1):
            f = np.full(len(t), 99.)
            for h in np.arange(0, size.max() / 2 + .3, .15)[::-1]:
                near, j = tree.query(p + sg * h * d); f[near < half[j] + C["halo"]] = h
            free.append(np.maximum(f - .15, 0))
        calm = lambda z: gaussian_filter1d(minimum_filter1d(z, int(3.6 / .03)), 1.5 / .03)       # it dies away and returns over a few waves, without a hook
        up, dn = calm(np.minimum(up, free[0])), calm(np.minimum(dn, free[1])); up, dn = (z * np.clip((up + dn - .05) / .5, 0, 1) for z in (up, dn))
    size = up + dn
    lam = C["wave"][n] * (1 + 1.2 * np.exp(-size / 1.0))
    squeeze = 1 - size / 2 * np.abs(np.gradient(soft, .03))         # how much closer the strands are at the inner end of the fan
    lam = np.maximum(lam, gaussian_filter1d(C["least"] / np.clip(squeeze, .3, 1), 60))
    x = TAU * cum(np.cos(lean) / lam, t) + C["phase"][n]
    u = cum(np.hypot(1, 2.6 * size / lam) / .06, t); u = np.interp(np.arange(0, u[-1]), u, t)          # about 0.05 mm of ink per sample
    x, size, lam, up, dn, y, r, a = (np.interp(u, t, z) for z in (x, size, lam, up, dn, y, r, a)); p, d = (np.column_stack([np.interp(u, t, z) for z in q.T]) for q in (p, d)); t = u
    c = .40 * np.clip(size / lam - .9, 0, 1.6) / 1.6; th = x.copy()
    for _ in range(40): th -= (th - c * np.sin(2 * th) - x) / (1 - 2 * c * np.cos(2 * th) + .15)
    v = np.sin(th); xy = p + d * np.where(v > 0, up, dn)[:, None] * v[:, None]
    i = np.flatnonzero(inside(xy))[0]; xy, p, y, r, a, size = (z[i:] for z in (xy, p, y, r, a, size))          # the frame crops the band itself, crest by crest
    if n == 0:                                          # on over the horizon: a rhumb line from its equator to its pole
        k = np.flatnonzero(y > 0)[-1] + 1; xy = xy[:k]
        ph = np.arange(azim(a[k - 1]) + .001, w.phih + C["turns"] * TAU + 1, .002); lat = -w.depth(ph, rate * k2) / k2
        ok = (lat > 0) & (lat < np.radians(89.2)); xy = np.vstack([xy, page(*globe(lat[ok], ph[ok], I), C)])
    else:                                               # from one pen width off, once round the edge and closed
        k = np.flatnonzero(r > 2 + .03)[-1]; a, xy = a[:k], xy[:k]; e = np.linspace(a[-1], a[-1] + TAU, 1441)
        xy = np.vstack([xy, page(P.b(n, e, 2 + (r[k] - 2) * (np.clip(1 - (e - e[0]) / .7, 0, 1) ** 2 + np.clip(1 - (e[-1] - e) / .7, 0, 1) ** 2), I), e, C)])
    q = np.clip(xy, [15.02, 15.02], [281.98, 194.98]); j = np.argmax(size)
    print("black red".split()[n], f"{arc(xy)[-1]/1000:.1f} m, enters {xy[0].round(1)} r={r[0]:.0f} swing {size[0]:.1f}, x {xy[:,0].min():.0f}-{xy[:,0].max():.0f} y {xy[:,1].min():.0f}-{xy[:,1].max():.0f}; "
          f"tallest {size[j]:.1f} mm at r={r[j]:.1f} {p[j].round()}; clipped {int((np.abs(q-xy).max(1)>.02).sum())}; ends {xy[-1].round(1)}", flush=True)
    loud = size > .8
    return q, (cKDTree(p[loud][::40]), size[loud][::40] / 2)


def vertices(q, tol=.008):
    """Points along a drawn curve, at most 0.47 mm apart and closer where it bends, so that every crest keeps its round cap."""
    s = arc(q); keep = np.r_[True, np.diff(s) > 1e-9]; q, s = q[keep], s[keep]
    e = np.linspace(0, s[-1], int(s[-1] / .04)); f = np.column_stack([np.interp(e, s, z) for z in q.T]); h = gaussian_filter1d(f, 1.5, axis=0)
    g = np.gradient(h, e, axis=0); k = np.abs(g[:, 0] * np.gradient(g[:, 1], e) - g[:, 1] * np.gradient(g[:, 0], e))
    n = cum(np.maximum(1 / .47, np.sqrt(k / (8 * tol))), e); at = np.interp(np.linspace(0, n[-1], int(np.ceil(n[-1])) + 1), n, e)
    return np.column_stack([np.interp(at, e, z) for z in f.T])


def padded(f):
    """The exporter keeps one point per 0.5 mm of path, wherever that falls, which blunts the crests. Lengthen every step to exactly
    0.5 mm with a small detour whose tip the exporter always drops: then it keeps exactly the chosen vertices, and the detours are never drawn."""
    j = np.diff(f, axis=0); c = np.hypot(*j.T); o = np.column_stack([-j[:, 1], j[:, 0]]) / c[:, None]; mid = (f[1:] + f[:-1]) / 2
    assert c.max() < .5; o *= np.where(((np.array([148.5, 105.]) - mid) * o).sum(1) < 0, -1, 1)[:, None]
    out = np.empty((2 * len(f) - 1, 2)); out[::2] = f; out[1::2] = mid + o * np.sqrt(.0625 - c ** 2 / 4)[:, None]
    return out


def window(y):
    """The black line first draws the edge of the sheet, then turns in from it at height y: nothing starts on bare paper."""
    x0, y0, x1, y1 = 15.02, 15.02, 281.98, 194.98; c = [(x1, y), (x1, y0), (x0, y0), (x0, y1), (x1, y1), (x1, y)]; out = []
    for a, b in zip(np.array(c), np.array(c[1:])):
        m = int(np.hypot(*(b - a)) / .47) + 1; out.append(a + (b - a) * (np.arange(m) / m)[:, None])
    return np.vstack(out)


def piece(C=CFG, black=BLACK, red=RED):
    k, bands = thread(0, black, C); r, _ = thread(1, red, C, bands); k, r = vertices(k), vertices(r)
    if C["frame"]: k[0, 0] = 281.98; k = np.vstack([window(k[0, 1]), k])
    return {"layers": [("round the hole", "#c8102e", [padded(r) * [1, -1]]), ("over the hole", "#111111", [padded(k) * [1, -1]])], "bounds": P.BOUNDS}
