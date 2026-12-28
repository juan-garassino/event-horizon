"""One-line spiral, round 7, line opus-a: TWO LINES, NO PEN LIFT. Lengths in page mm, M = 1, seen at 80 degrees.

Black: a thread on the disk plane, seen directly, ONE stroke. Red: a thread on the same plane, wound looser, seen
only by light that went round the hole (its second image), ONE stroke. Each comes in over the page frame, winds
inward, trembles with the light that reaches us, goes still at 6M, falls, and goes once round its own image of the
horizon (r = 2), where it closes. Nothing hides anything. The red winding is chosen so that its four passes over the
hole, squeezed by the lens into 2 mm, stay a pen width apart: no stacking, so no pen lift.
The solver (swing curves, Wien wavelength, meander) is that of r06/opus; winding, framing, start and ending are new."""
import sys; from pathlib import Path
import numpy as np
sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if p.name == "spiral") / "data"))
import physics as P

INCL, TAU = np.radians(80), 2 * np.pi
S, AT = 8.2, (157.5, 107.0)                       # mm per M; the hole's centre on the page
SLACK, SOFT = .5, .05                              # weight of 6/r in the winding law; M: the bend onto the horizon is rounded
WAVE, CLEAR, LEAN = 1.35, 1.0, 1.0                  # wavelength at F = Fmax; paper kept between turns; swing along ray (0) .. normal (1)
SWEEP = (80.0, np.inf)                                     # M per turn: the arriving stretch closes in no faster than this
ROOM = 11.0                                        # mm: no lane counts as wider than this
PEAK = P.flux_peak(INCL)
#        tight  open power land (deg)
BLACK = (1.1, 13.0, 9.0, 620)
RED = (6.0, 13.0, 3.0, 640)

_r = np.r_[np.linspace(6, 20, 4001), np.geomspace(20, 400, 4001)[1:]]
_fe = P.flux_observed_vec(_r, 1.0, np.ones_like(_r))


class Winding:
    """r(phi) of one thread: lane = tight / ((Fe/Fe_max)^(1/3) + 3/r) * (1 + (r/open)^power) M per turn outside 6M
    (close where the gas glows, swinging out of the page beyond `open`), free fall inside 6M, then once round r = 2."""
    def __init__(self, n, tight, open_, power, land):
        lane = tight / (np.cbrt(np.maximum(_fe / _fe.max(), 0)) + SLACK * 6 / _r) * (1 + (_r / open_) ** power)
        lane = 1 / (1 / lane + 1 / SWEEP[n])
        self.back = np.r_[0, np.cumsum((1 / lane[1:] + 1 / lane[:-1]) / 2 * np.diff(_r))]         # turns from 6M out to r
        fr = np.linspace(6, 2, 4001); fall = P.plunge(fr, P.inflow(lane[0])); self.fall = fall[-1]  # same slope at 6M
        self.phi6 = float(P.azimuth(np.radians(land), INCL)) + n * np.pi - self.fall
        self.deep = np.linspace(0, self.fall + 1, 6001); q = np.interp(self.deep, fall, fr)
        past = self.deep > self.fall; q[past] = 2 - (self.deep[past] - self.fall) * 1.09
        self.rin = 2 + SOFT * np.logaddexp(0, (q - 2) / SOFT)
        self.start = self.phi6 - TAU * (self.back[-1] + 1); self.stop = self.phi6 + self.fall + TAU + .06

    def __call__(self, phi):
        t = (self.phi6 - phi) / TAU
        return np.where(t >= 0, np.interp(t, self.back, _r), np.interp(-TAU * t, self.deep, self.rin, right=2.0))


def cum(y, a): return np.r_[0, np.cumsum((y[1:] + y[:-1]) / 2 * np.diff(a))]


def thread(n, setting):
    """The whole trembling thread in image n (0 direct, 1 ghost): one polyline, page mm, y down, from the frame inward."""
    radius = Winding(n, *setting)
    a0, a1 = P.sky_angle(np.array([radius.start, radius.stop]) - n * np.pi, INCL)
    phi = lambda a: P.azimuth(a, INCL) + n * np.pi

    def lnb(a, t):                                 # log image radius of the thread shifted outward by t turns
        return np.log(P.b(n, a, np.clip(radius(phi(a) - TAU * t), 2, 400), INCL) * S)
    slope = lambda a, t: (lnb(a + 2e-3, t) - lnb(a - 2e-3, t)) / 4e-3
    rise = lambda a, t: (lnb(a, t + 2e-3) - lnb(a, t - 2e-3)) / 4e-3

    def drift(a, t):                               # d(alpha)/dt along a swing curve
        k = slope(a, t); return -LEAN * k * rise(a, t) / (1 + LEAN * k * k)

    def inside(px, py): return (px > 15) & (px < 282) & (py > 15) & (py < 195)

    a = np.linspace(a0, a1, int((a1 - a0) / 1e-3)); m = np.exp(lnb(a, 0))
    on = inside(AT[0] + m * np.sin(a), AT[1] + m * np.cos(a))
    first = np.flatnonzero(~on)[-1]                # the LAST time it is outside the frame: the line enters here, once
    a = a[max(first - 200, 0):]; m = np.exp(lnb(a, 0)); k = slope(a, 0)
    across = m * (1 + LEAN * k * k) / np.sqrt(1 + (LEAN * k) ** 2)      # mm between swing curves, per radian
    s = cum(np.maximum(across * 26 / WAVE, m * np.sqrt(1 + k * k) / .2), a)
    a, across = (np.interp(np.arange(0, s[-1]), s, q) for q in (a, across))
    m = np.exp(lnb(a, 0)); k = slope(a, 0); r = radius(phi(a))
    flux = np.where(r > 6, P.flux(n, a, np.maximum(r, 6.0001), INCL)[0], 0) / PEAK
    tone = flux ** .7                              # share of the lane that is filled: a tone scale
    lam = WAVE * np.maximum(flux, 1e-3) ** -.25    # Wien: wavelength ~ 1 / observed temperature

    gap = [m * np.abs(np.exp(lnb(a, t) - lnb(a, 0)) - 1) / np.sqrt(1 + k * k) for t in (1, -1)]  # mm to each neighbour
    share = [.5 * (1 - np.minimum(CLEAR / np.maximum(g, 1e-6), .34)) for g in gap]                # of a turn, free to fill
    share[0] = share[0] * np.minimum(1, 1.15 * gap[1] / np.maximum(gap[0], 1e-6))                 # first turn: its outer lane is off the sheet
    share = [h * np.minimum(1, ROOM / np.maximum(g, 1e-6)) for h, g in zip(share, gap)]
    swing = sum(h * g for h, g in zip(share, gap)) * tone                                        # mm, crest to trough
    f = np.clip((swing - .08) / .2, 0, 1); f = f * f * (3 - 2 * f)      # far thinner than the pen: drawn straight

    x = TAU * cum(across / lam, a)
    c = .42 * np.clip(swing / lam - .9, 0, 1.6) / 1.6                   # tall waves: broad crests, parallel strands
    th = x.copy()
    for _ in range(40): th -= (th - c * np.sin(2 * th) - x) / (1 - 2 * c * np.cos(2 * th) + .15)
    w = np.sin(th)
    goal = np.where(w > 0, share[0], share[1]) * tone * f * w
    b, h = a.copy(), goal / 8                      # follow the swing curve: 8 midpoint steps
    for i in range(8):
        b += h * drift(b + h / 2 * drift(b, i * h), (i + .5) * h)
    q = np.exp(lnb(b, goal)); xy = np.column_stack([q * np.sin(b), q * np.cos(b)])
    u, v = np.sin(a), np.cos(a); e = np.column_stack([u - k * v, v + k * u]) / np.sqrt(1 + k * k)[:, None]   # outward normal
    high = np.where(w > 0, share[0] * gap[0], share[1] * gap[1]) * tone * f * w
    v = np.clip((gap[1] - 11) / 7, 0, 1); v = (v * v * (3 - 2 * v))[:, None]     # arriving stretch (no real neighbour): straight crests
    xy = (1 - v) * xy + v * (m[:, None] * np.column_stack([np.sin(a), np.cos(a)]) + high[:, None] * e) + AT
    i = np.flatnonzero(~inside(*xy.T))[-1] + 1     # first point on the sheet; put it exactly on the frame
    p, o = xy[i], xy[i - 1]; lim = np.array([[15, 15], [282, 195.0]])
    with np.errstate(divide="ignore", invalid="ignore"): cut = (lim - p) / (o - p)
    edge = p + np.nanmin(np.where(cut >= 0, cut, np.nan)) * (o - p)
    return dict(xy=np.vstack([edge, xy[i:]]) * [1, -1], r=r[i:], tone=flux[i:], swing=(swing * f)[i:], gap=gap[0][i:], a=a[i:])


def piece():
    out = []
    for n, name, colour, setting in ((0, "thread", "#111111", BLACK), (1, "ghost", "#c8102e", RED)):
        d = thread(n, setting); q = d["xy"]; o = d["r"] > 6; j = np.argmax(d["swing"])
        print(f"{name}: 1 line, {np.hypot(*np.diff(q, axis=0).T).sum() / 1000:.1f} m, enters at ({q[0][0]:.0f},{-q[0][1]:.0f}) at r = {d['r'][0]:.0f}M, "
              f"closes at ({q[-1][0]:.0f},{-q[-1][1]:.0f}); x {q[:, 0].min():.0f}-{q[:, 0].max():.0f}, y {-q[:, 1].max():.0f}-{-q[:, 1].min():.0f}; "
              f"turns {np.ptp(d['a']) / TAU:.1f}; gap >= {d['gap'][o].min():.2f}; tallest swing {d['swing'][j]:.1f} mm; tone <= {d['tone'].max():.2f}")
        out.append((name, colour, [q]))
    return {"layers": out, "bounds": P.BOUNDS}
