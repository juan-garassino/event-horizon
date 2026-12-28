"""One-line spiral, round 11, line opus-b: THE COMB, both lines arrive. Lengths in page mm, M = 1.

Two pen strokes. Black: a thread wound on the disk, by light that comes over the hole (image order 0). Red: a second thread on the
same disk, by light that crossed the disk plane once and came round the hole (order 1). One scale for both: crest-to-trough length
in mm = CREST * sqrt(F / Fmax), the amplitude of the light, F the observed flux of the place on the disk. It is never muted: where the
red runs behind a black band it keeps its height and only its strands stand further apart (light seen through the band in front).
Neither line stops at r = 2. Black winds on over the near half of the horizon, equal steps of latitude, equator to pole. Red falls from
rest far away, lands on the same horizon seen the other way round and runs on over its far half: the light needs less and less
of its extra half turn, and when that is used up the red lies on the rim, along the black."""
import sys; from pathlib import Path
import numpy as np
sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if p.name == "spiral") / "data"))
import physics as P
from scipy.interpolate import CubicSpline
from scipy.ndimage import gaussian_filter1d
from scipy.spatial import cKDTree

TAU = 2 * np.pi
CFG = dict(incl=74, S=7.7, at=(180, 119), roll=-28, crest=25., power=.5, wave=(1.15, 1.3), smooth=26., soft=.15, least=.92, turns=21,
           phase=(.35, 0.), open=(.20, .95), edge=.30, frame=True)
X0, Y0, X1, Y1 = 15.02, 15.02, 281.98, 194.98           # the frame, as the pen draws it
# where each thread is led, from the arrival inwards: sky angle in degrees, counted on from the first turn (0 below the hole, 90 receding, 180 above,
# 270 approaching) and either r in M or, for the turns laid by eye, the distance in mm from the hole's centre on the page; then r = 6M at azimuth `six`,
# from where matter falls freely with energy^2 E2 and angular momentum L
BLACK = dict(start=60, knots=((180, 0, 92.5), (225, 0, 100.4), (270, 21.7, 0), (300, 0, 97.), (330, 0, 77.), (360, 0, 71.5), (390, 0, 68.5), (420, 0, 76.), (450, 0, 99.5), (480, 0, 91.),
             (540, 13.6, 0), (630, 15.3, 0), (675, 0, 49.5), (690, 0, 42.5), (720, 0, 39.5), (750, 0, 43.), (780, 0, 55.), (810, 0, 81.), (840, 0, 77.),
             (900, 9.35, 0), (990, 9.2, 0), (1080, 7.3, 0)), six=1200, E2=8 / 9 + P.inflow(3.0) ** 2, L=P.L0)
RED = dict(start=184, knots=((45, 54., 0), (60, 46., 0), (90, 47., 0), (180, 49., 0), (270, 47., 0), (285, 45., 0), (300, 34., 0), (315, 21.5, 0), (330, 14.2, 0),
           (360, 10.4, 0), (390, 8.6, 0)), six=565, E2=1., L=3.)
# red on the horizon's far half: how much of its extra half turn the light still makes, by sky angle; 1 at the landing, 0 on the rim
ASHORE = ((449, .69), (480, .605), (510, .566), (540, .545), (570, .535), (600, .529), (630, .524), (660, .519), (690, .511), (720, .500), (750, .486), (780, .473), (810, .425), (840, .23))
REST, BEND = 912., 40.                                  # sky angle at which it lies along the black; degrees over which the fall eases into that course


def cum(y, x): return np.r_[0, np.cumsum((y[1:] + y[:-1]) / 2 * np.diff(x))]
def arc(p): return np.r_[0, np.cumsum(np.hypot(*np.diff(p, axis=0).T))]
def comb(f, *rows): return [np.column_stack([f(c) for c in z.T]) if z.ndim == 2 else f(z) for z in rows]


def fall(E2, L, n=4001):
    """Free fall from 6M to the horizon: radii, and the azimuth swept to reach them (du/dphi)^2 = E2/L^2 - (1 - 2u)(1/L^2 + u^2)."""
    u = np.linspace(1 / 6, 1 / 2, n); return 1 / u, cum(1 / np.sqrt(E2 / L ** 2 - (1 - 2 * u) * (1 / L ** 2 + u ** 2)), u)


class Winding:
    """r(phi): arrival from infinity, 1/r smooth through the knots, free fall inside 6M; depth() goes on below 0 past r = 2."""
    def __init__(self, n, C, start, knots, six, E2, L):
        I = np.radians(C["incl"]); self.phi0, self.phi6, self.soft = np.radians(start), np.radians(six), C["soft"]; e = .03
        self.mid = lambda phi: (phi + P.sky_angle(phi - n * np.pi, I)) / 2          # the parameter: smooth at the tips and in front alike
        far = np.geomspace(2, 400, 4000); t, q = [self.phi0], [0.]
        for al, r, mm in knots:
            al = np.radians(al); t.append(P.azimuth(al, I) + n * np.pi); q.append(1 / (r or np.interp(mm / C["S"], P.b(n, np.full(4000, al), far, I), far)))
        self.fr, self.fall = fall(E2, L); self.phih = self.phi6 + self.fall[-1]
        t += [self.phi6, self.phi6 + e]; q += [1 / 6, 1 / np.interp(e, self.fall, self.fr)]
        self.curve = CubicSpline(self.mid(np.array(t)), q)
        self.end = (self.fr[-1] - self.fr[-40]) / (self.fall[-1] - self.fall[-40])
    def depth(self, phi, rate=0.):
        """r - 2 down to the horizon, eased over `soft` M into a steady -rate per radian beyond it."""
        x = phi - self.phi6; q = np.interp(x, self.fall, self.fr) - 2 + self.end * np.clip(x - self.fall[-1], 0, None)
        g = -rate * (phi - self.phih)
        return np.where(x < 0, 1 / np.maximum(self.curve(self.mid(np.clip(phi, self.phi0, self.phi6))), 1 / 399) - 2,
                        g + self.soft * np.logaddexp(0, (q - g) / self.soft))


_psi = np.linspace(0, np.pi, 1441)
_land = np.r_[0, P._solve(_psi[1:], np.full(1440, 2.0))]        # impact parameter of the ray that lands on r = 2 after turning psi


def round_the_back(a, f, I):
    """Image distance b of the ray at sky angle a that lands on the horizon after turning f half turns more than the light of the rim."""
    return P._spl.ev(P.sweep_angle(a, I) + f * np.pi, np.full(np.shape(a), np.log(2.)))


def globe(lat, phi, I):
    """Image (b, sky angle) of the horizon's own point at latitude lat over the disk plane and azimuth phi, by the direct ray."""
    f, g = np.cos(lat) * np.cos(phi), np.sin(lat)
    down, right, us = f * np.cos(I) - g * np.sin(I), np.cos(lat) * np.sin(phi), f * np.sin(I) + g * np.cos(I)
    return np.interp(np.arccos(np.clip(us, -1, 1)), _psi, _land), np.arctan2(right, down)


def page(b, a, C):                                      # y down; a positive roll lowers the approaching (left) side
    x, y = b * C["S"] * np.sin(a), b * C["S"] * np.cos(a); R = np.radians(C["roll"]); c, s = np.cos(R), np.sin(R)
    return np.column_stack([C["at"][0] + c * x + s * y, C["at"][1] - s * x + c * y])


def black_path(kw, C):
    """Centre line of the black thread over the disk, and the climb on the horizon after it. Returns p, r, sky angle, tail, (sky angle, b) of the landing."""
    I = np.radians(C["incl"]); w = Winding(0, C, **kw); rate = np.pi / 2 / (C["turns"] * TAU); k2 = 2.6      # M of depth outside per radian of latitude inside
    a = np.linspace(*P.sky_angle(np.array([w.phi0 + 1e-4, w.phih + .9]), I), 60000); y = w.depth(P.azimuth(a, I), rate * k2)
    k = np.flatnonzero(y > 0)[-1] + 1; a, y = a[:k], y[:k]; b = P.b(0, a, np.clip(2 + y, 2, 400), I)
    ph = np.arange(P.azimuth(a[-1], I) + .001, w.phih + C["turns"] * TAU + 1, .002); lat = -w.depth(ph, rate * k2) / k2
    ok = (lat > 0) & (lat < np.radians(89.2)); gb, ga = globe(lat[ok], ph[ok], I)
    return page(b, a, C), 2 + y, a, page(gb, ga, C), (np.r_[a, a[-1] + np.unwrap(ga - a[-1])[:1200] - np.round((ga[0] - a[-1]) / TAU) * TAU], np.r_[b, gb[:1200]])


def red_path(kw, C, rim):
    """Centre line of the red thread: on the disk down to r = 2, then over the horizon's far half to the black line `rim` (sky angle, b)."""
    I = np.radians(C["incl"]); w = Winding(1, C, **kw); w.soft = 1e-3; fine = lambda x: P.azimuth(x, I) + np.pi
    a = np.linspace(P.sky_angle(w.phi0 + 1e-4 - np.pi, I), P.sky_angle(w.phih - np.pi, I), 40000); r = np.clip(2 + w.depth(fine(a)), 2, 400); b = P.b(1, a, r, I)
    lap = np.round((rim[0][-1] - np.radians(REST)) / TAU) * TAU; edge = lambda x: np.interp(x + lap, *rim)
    turned = np.linspace(.03, TAU - .01, 40000); left = lambda x, q: (np.interp(q, P._spl.ev(turned, np.full(40000, np.log(2.))), turned) - P.sweep_angle(x, I)) / np.pi
    last = np.radians(REST - np.array([40., 0.])); al, share = np.radians([k[0] for k in ASHORE]), np.array([k[1] for k in ASHORE])
    curve = CubicSpline(np.r_[al, last], np.r_[share, left(last, edge(last)) + [.045, 0]], bc_type=((2, 0.), (1, 0.)))
    e = np.linspace(a[-1], last[-1], 30000); q = round_the_back(e, curve(e), I); x = (e - e[0]) / np.radians(BEND); g = np.clip(1 - x, 0, 1) ** 3
    q = q + (b[-1] - q[0]) * g * (1 + 3 * x + 6 * x * x) + ((b[-1] - b[-200]) / (a[-1] - a[-200]) - (q[1] - q[0]) / (e[1] - e[0])) * np.radians(BEND) * x * g * (1 + 3 * x)
    k = np.flatnonzero((q - edge(e)) * C["S"] > .05)[-1]; e, q = e[1:k], q[1:k]; f = left(e, q)       # it crosses the edge of the shadow without a bend, and ends when it has no width of its own
    return page(np.r_[b, q], np.r_[a, e], C), np.r_[r, np.full(len(e), 2.)], np.r_[a, e], (e, q, f)


def ribbon(n, p, r, a, C):
    """Even steps along a centre line, from just outside the frame, and the length of the tremor there."""
    I = np.radians(C["incl"]); s = arc(p); far = np.flatnonzero(((p < [X0, Y0]) | (p > [X1, Y1])).any(1) & (r > 6)); i = far[-1] if len(far) else 0
    t = np.arange(max(s[i] - 12, 0), s[-1], .03); a, r = np.interp(t, s, a), np.interp(t, s, r); p = np.column_stack([np.interp(t, s, c) for c in p.T])
    F = np.where(r > 6, P.flux(n, a, np.maximum(r, 6.0001), I)[0], 0) / P.flux_peak(I); size = gaussian_filter1d(C["crest"] * F ** C["power"], 30)
    return dict(n=n, t=t, p=p, r=r, a=a, size=size * np.clip((size - .25) / .6, 0, 1))       # thinner than the pen: still


def tremble(R, C, other):
    """The drawn line: the swing across the centre line, and its strands further apart where the other band lies on the same paper."""
    n, t, p, size = R["n"], R["t"], R["p"], R["size"]
    g = np.gradient(gaussian_filter1d(p, 10, axis=0), axis=0); ang = np.unwrap(np.arctan2(g[:, 1], g[:, 0]))
    soft = gaussian_filter1d(ang, C["smooth"] / .03, mode="nearest"); lean = np.clip(ang - soft, -1.1, 1.1) * np.clip((size - .8) / 3, 0, 1); soft = ang - lean     # a faint tremor stands square to its line
    d = np.column_stack([np.sin(soft), -np.cos(soft)])  # square to the line; the swing is symmetric
    loud = other["size"] > .8; tree = cKDTree(other["p"][loud][::20]); half = other["size"][loud][::20] / 2; both = np.zeros(len(t))
    for h in np.linspace(-1, 1, 9):                     # share of this strand that lies on the other band
        m, j = tree.query(p + (h * size / 2)[:, None] * d); both += np.clip((half[j] + .8 - m) / .8, 0, 1) / 9
    both = gaussian_filter1d(both, 2.2 / .03) * np.clip((size - .7) / 1.8, 0, 1)
    lam = C["wave"][n] * (1 + .7 * np.exp(-size / .9)) * (1 + C["open"][n] * np.minimum(1, 1.6 * both))
    squeeze = 1 - size / 2 * np.abs(np.gradient(soft, .03))         # how much closer the strands are at the inner end of the fan
    lam = np.maximum(lam, gaussian_filter1d(C["least"] / np.clip(squeeze, .3, 1), 60))
    x = TAU * cum(np.cos(lean) / lam, t) + C["phase"][n]
    lo, hi = -size / 2, size / 2; cut = np.zeros(len(t), bool)       # the frame crops the band: every strand turns just inside it
    for k, (e0, e1) in enumerate(((X0 + C["edge"], X1 - C["edge"]), (Y0 + C["edge"], Y1 - C["edge"]))):
        with np.errstate(divide="ignore"): z = np.sort(np.column_stack([(e0 - p[:, k]) / d[:, k], (e1 - p[:, k]) / d[:, k]]), axis=1)
        cut |= (z[:, 0] > lo) | (z[:, 1] < hi); lo, hi = np.maximum(lo, z[:, 0]), np.minimum(hi, z[:, 1])
    mid, amp = (hi + lo) / 2, (hi - lo) / 2; ok = amp > min(.45, size[cut].max() / 3 if cut.any() else 0) if cut.any() else np.ones(len(t), bool)
    i0 = np.flatnonzero(~ok & (R["r"] > 6) & cut); i0 = i0[-1] + 1 if len(i0) else 0
    u = cum(np.hypot(1, 2.6 * size / lam) / .06, t); u = np.interp(np.arange(0, u[-1]), u, t); u = u[u >= t[i0]]          # about 0.05 mm of ink per sample
    x, size, lam, mid, amp = comb(lambda c: np.interp(u, t, c), x, size, lam, mid, amp); p, d = comb(lambda c: np.interp(u, t, c), p, d)
    c = .40 * np.clip(size / lam - .9, 0, 1.6) / 1.6; th = x.copy()
    for _ in range(40): th -= (th - c * np.sin(2 * th) - x) / (1 - 2 * c * np.cos(2 * th) + .15)
    v = np.sin(th); xy = p + d * (mid + amp * v)[:, None]
    if not cut.any(): return xy
    gap = np.column_stack([xy - [X0, Y0], [X1, Y1] - xy]); tip = (gap.min(1) < C["edge"] + .02) & (np.abs(v) > .9995) & (amp > .8)
    k = np.argmax(tip); j = gap[k].argmin(); k += np.argmax(arc(xy[k:k + 200]) > .7); o = xy[k] - xy[k + 4]
    return np.vstack([xy[k] + o * gap[k, j] / abs(o[j % 2]), xy[k:]])      # the pen leaves the frame straight along the first strand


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


def straight(*c):
    out = [a + (b - a) * (np.arange(m) / m)[:, None] for a, b in zip(np.array(c, float), np.array(c[1:], float)) for m in [int(np.hypot(*(b - a)) / .47) + 1]]
    return np.vstack(out + [np.array(c[-1:], float)])


def lines(C=CFG, black=BLACK, red=RED, report=True):
    kp, kr, ka, tail, rim = black_path(black, C); rp, rr, ra, ashore = red_path(red, C, rim)
    K, R = ribbon(0, kp, kr, ka, C), ribbon(1, rp, rr, ra, C); k, r = tremble(K, C, R), tremble(R, C, K); k = np.vstack([k, tail])
    if report:
        for name, q, B in (("black", k, K), ("red", r, R)):
            j = B["size"].argmax(); print(name, f"{arc(q)[-1]/1000:.1f} m, first tip {q[0].round(2)} at r={np.interp(12, B['t'], B['r']):.0f} swing {np.interp(12, B['t'], B['size']):.1f}; "
                f"tallest {B['size'][j]:.1f} at r={B['r'][j]:.1f} {B['p'][j].round()}; x {q[:,0].min():.1f}-{q[:,0].max():.1f} y {q[:,1].min():.1f}-{q[:,1].max():.1f}; ends {q[-1].round(1)}", flush=True)
    return k, r, dict(K=K, R=R, ashore=ashore, rim=rim)


def piece(C=CFG, black=BLACK, red=RED):
    k, r, _ = lines(C, black, red); y = k[0, 1]
    k = np.vstack([straight((X1, y), (X1, Y0), (X0, Y0), (X0, Y1), (X1, Y1), (X1, y))[:-1], vertices(k)]) if C["frame"] else vertices(k)
    r = vertices(r)                                     # both lines leave the frame itself: black draws it, red starts on it
    return {"layers": [("round the hole", "#c8102e", [padded(r) * [1, -1]]), ("over the hole", "#111111", [padded(k) * [1, -1]])], "bounds": P.BOUNDS}
