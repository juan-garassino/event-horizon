"""One-line spiral, round 9, line opus-b: THE COMB. Lengths in page mm, M = 1.

Two pen strokes. Black: a thread wound on the disk, by light that comes over the hole. Red: a second thread on the same
disk, by light that went round the hole. Each enters at the page frame as a still line, trembles, goes still at 6M, falls
freely and runs into its own image of the horizon.
One scale for both pens, every turn and every direction: crest-to-trough length in mm = CREST * (F / Fmax)^POWER, F the
observed flux. The crest direction is the line's normal, smoothed over the tips, so that the comb fans evenly.
Horizon landing and frame entry after r08/opus-a."""
import sys; from pathlib import Path
import numpy as np
sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if p.name == "spiral") / "data"))
import physics as P
from scipy.interpolate import PchipInterpolator, CubicSpline
from scipy.ndimage import gaussian_filter1d

TAU = 2 * np.pi
CFG = dict(incl=74, S=7.7, at=(180, 119), roll=-28, crest=27., power=.85, wave=(1.15, 1.3), smooth=26., soft=.15, least=.95)
# r (M) at disk azimuth (degrees: 0 nearest us, 90 receding, 180 behind the hole, 270 approaching), from the arrival inwards
BLACK = dict(start=60, knots=((180, 18.), (270, 20.8), (360, 19.), (450, 11.8), (540, 14.3), (630, 15.2), (720, 13.3), (810, 9.4), (900, 10.2), (990, 9.4), (1080, 7.3)), six=1200, p0=3.0)
RED = dict(start=184, knots=((270, 150.), (360, 90.), (450, 60.), (500, 44.), (527, 24.), (541, 11.8), (552, 8.8), (566, 7.2), (590, 6.4)), six=620, p0=6.0)


class Winding:
    """r(phi): arrival from infinity, 1/r smooth through the knots, free fall inside 6M, eased onto r = 2."""
    def __init__(self, start, knots, six, p0, soft):
        self.phi0, self.phi6 = np.radians(start), np.radians(six)
        t, q = np.array(knots, float).T; t = np.radians(t); e = .06
        self.curve = PchipInterpolator(np.r_[self.phi0, t, self.phi6, self.phi6 + e], np.r_[0, 1 / q, 1 / 6, 1 / (6 - e * p0 / TAU)])
        fr = np.linspace(6, 2, 4001); fall = P.plunge(fr, P.inflow(p0))
        self.deep = np.linspace(0, fall[-1] + 2, 8001); q = np.interp(self.deep, fall, fr)
        past = self.deep > fall[-1]; q[past] = 2 + (self.deep[past] - fall[-1]) * (fr[-1] - fr[-40]) / (fall[-1] - fall[-40])
        self.rin = 2 + soft * np.logaddexp(0, (q - 2) / soft); self.stop = self.phi6 + fall[-1] + .9
    def __call__(self, phi):
        u = self.curve(np.clip(phi, self.phi0, self.phi6))
        return np.where(phi < self.phi6, 1 / np.maximum(u, 1 / 399), np.interp(phi - self.phi6, self.deep, self.rin))


def cum(y, x): return np.r_[0, np.cumsum((y[1:] + y[:-1]) / 2 * np.diff(x))]
def inside(q): return (q[:, 0] > 15) & (q[:, 0] < 282) & (q[:, 1] > 15) & (q[:, 1] < 195)


def thread(n, kw, C, wave=True):
    I, S, R = np.radians(C["incl"]), C["S"], np.radians(C["roll"]); w = Winding(**kw, soft=C["soft"])
    def page(b, a):                                     # y down; a positive roll lowers the approaching (left) side
        x, y = b * S * np.sin(a), b * S * np.cos(a); c, s = np.cos(R), np.sin(R)
        return np.column_stack([C["at"][0] + c * x + s * y, C["at"][1] - s * x + c * y])
    a0, a1 = P.sky_angle(np.array([w.phi0 + 1e-4, w.stop]) - n * np.pi, I)
    a = np.linspace(a0, a1, 40000); r = w(P.azimuth(a, I) + n * np.pi)
    p = page(P.b(n, a, np.clip(r, 2, 400), I), a)
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(p, axis=0).T))]; out = np.flatnonzero(~inside(p) & (r > 12)); i = out[-1] if len(out) else 0
    t = np.arange(s[i], s[-1], .03); a = np.interp(t, s, a); r = w(P.azimuth(a, I) + n * np.pi)
    b = P.b(n, a, np.clip(r, 2, 400), I); p = page(b, a)
    F = np.where(r > 6, P.flux(n, a, np.maximum(r, 6.0001), I)[0], 0) / P.flux_peak(I)
    size = C["crest"] * F ** C["power"]
    size = size * np.clip((size - .25) / .6, 0, 1)      # thinner than the pen: still
    size *= np.clip((t - t[0]) / 45, 0, 1) ** 2        # comes in over the frame as a still line
    g = np.gradient(gaussian_filter1d(p, 10, axis=0), axis=0); ang = np.unwrap(np.arctan2(g[:, 1], g[:, 0]))
    soft = gaussian_filter1d(ang, C["smooth"] / .03, mode="nearest")
    lean = np.clip(ang - soft, -1.1, 1.1); soft = ang - lean
    d = np.column_stack([np.sin(soft), -np.cos(soft)])  # square to the line; the swing is symmetric
    lam = C["wave"][n] * (1 + 1.2 * np.exp(-size / 1.0))
    squeeze = 1 - size / 2 * np.abs(np.gradient(soft, .03))         # how much closer the strands are at the inner end of the fan
    lam = np.maximum(lam, gaussian_filter1d(C["least"] / np.clip(squeeze, .3, 1), 60))
    x = TAU * cum(np.cos(lean) / lam, t)
    c = .40 * np.clip(size / lam - .9, 0, 1.6) / 1.6; th = x.copy()
    for _ in range(40): th -= (th - c * np.sin(2 * th) - x) / (1 - 2 * c * np.cos(2 * th) + .15)
    xy = p + (d * (size / 2 * np.sin(th))[:, None] if wave else 0)
    k = np.flatnonzero(r > 2 + .03)[-1]; a, xy = a[:k], xy[:k]           # from here on the fall and the horizon are one pen width
    e = np.linspace(a[-1], a[-1] + TAU, 1441); xy = np.vstack([xy, page(P.b(n, e, 2 + (r[k] - 2) * (np.clip(1 - (e - e[0]) / .7, 0, 1) ** 2 + np.clip(1 - (e[-1] - e) / .7, 0, 1) ** 2), I), e)])
    q = np.clip(xy, [15.01, 15.01], [281.99, 194.99])
    j = np.argmax(size); L = np.hypot(*np.diff(xy, axis=0).T).sum() / 1000
    print("black red".split()[n], f"{L:.1f} m, enters {xy[0].round(1)} r={r[0]:.0f}, x {xy[:,0].min():.0f}-{xy[:,0].max():.0f} y {xy[:,1].min():.0f}-{xy[:,1].max():.0f}; "
          f"tallest {size[j]:.1f} mm at r={r[j]:.1f} {p[j].round()}; clipped {int((np.abs(q-xy).max(1)>.02).sum())}; ends {xy[-1].round(1)}", flush=True)
    return q * [1, -1]


def piece(C=CFG, black=BLACK, red=RED):
    return {"layers": [("over the hole", "#111111", [thread(0, black, C)]), ("round the hole", "#c8102e", [thread(1, red, C)])], "bounds": P.BOUNDS}
