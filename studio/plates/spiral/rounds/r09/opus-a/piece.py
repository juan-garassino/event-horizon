"""One-line spiral, round 9, line opus-a: TWO THREADS, ONE LIGHT. Lengths in page mm, M = 1, seen at INCL.

Black: a thread on the disk plane, by light that comes over the hole. Red: a looser thread on the same plane, by light
that went round the hole (second image). Each is ONE pen stroke: in over the page frame as a still line, wound up,
trembling, still again at 6M, free fall, and into its own image of the horizon, which it follows once and closes.
Tremor height is one scale in mm for the whole sheet and both pens: TALL * (F / Fmax)^POWER, F the light that REACHES us.
So a thread is still inside 6M (no light is made), and the red is still where the disk (or gas falling from it) stands in front (none gets through).
Solver after r08/opus-a, r07/opus-b; separate red winding after r07/opus-a."""
import sys; from pathlib import Path
import numpy as np
sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if p.name == "spiral") / "data"))
import physics as P
from scipy.interpolate import PchipInterpolator

TAU = 2 * np.pi
INCL = np.radians(74)
S, AT, ROLL = 7.7, (167., 113.5), np.radians(30)      # mm per M; the hole's centre on the page; the camera's roll
TALL, POWER, WAVE = 16.5, .71, (.97, .98)               # mm: tremor, crest to trough, at F = Fmax; its power; wavelength, black and red
ENTER = 60.                                            # mm: the tremor grows from nothing over this, at the frame (drawing, not light)
DIM = .013                                             # light level below which the trembling dies away softly
SOFT = .30                                             # M: the bend onto the horizon is rounded over this
EDGE, FADE = 16., 13.                                # M: front edge of the disk under the ribbon; mm: the light comes back over this
PEAK = P.flux_peak(INCL)
#            turns  lane at 6M  outer p  growth  ecc  apse(deg) arrival azimuth past straight behind (deg)  bend-in (rad)
BLACK = dict(turns=3.05, p0=3.6, p1=18.7, bow=1.0, ecc=.13, apse=9, come=3, into=.10)
# red: r at given turns after its arrival (whole + half: over the hole), then free fall from 6M; three passes over the hole
RED = dict(knots=((.5, 300.), (1.0, 9.6)), turns=1.33, p0=6.0, come=3.6)


class Winding:
    """r(phi), phi unwrapped, r falling as phi grows: from infinity, ellipses shrinking and rounding to 6M, free fall, r = 2."""
    def __init__(self, turns, p0, come, p1=0, bow=0, ecc=0, apse=0, into=0, knots=None):
        self.__dict__.update(turns=turns, p0=p0, p1=p1, bow=bow, ecc=ecc, apse=np.radians(apse), into=into)
        self.phi0 = np.pi + np.radians(come); self.phi6 = self.phi0 + TAU * turns
        if knots:                                       # 1/r through the knots, joining the fall without a kink
            t, q = np.array([(0, np.inf), *knots, (turns, 6.)]).T; t = np.r_[t, turns + .02]
            self.curve = PchipInterpolator(t, np.r_[1 / q, 1 / (6 - .02 * p0)])
        self.knots = knots
        fr = np.linspace(6, 2, 4001); fall = P.plunge(fr, P.inflow(p0)); self.fall = fall[-1]
        self.deep = np.linspace(0, self.fall + 2, 8001); q = np.interp(self.deep, fall, fr)
        past = self.deep > self.fall; end = (fr[-1] - fr[-40]) / (fall[-1] - fall[-40])
        q[past] = 2 + (self.deep[past] - self.fall) * end
        self.rin = 2 + SOFT * np.logaddexp(0, (q - 2) / SOFT)
        self.stop = self.phi6 + self.fall + .9

    def __call__(self, phi):
        if self.knots:
            u = self.curve(np.clip((phi - self.phi0) / TAU, 0, self.turns))
            return np.where(phi < self.phi6, 1 / np.maximum(u, 1 / 399), np.interp(phi - self.phi6, self.deep, self.rin))
        x = np.clip((self.phi6 - phi) / TAU, 0, None); f = x / self.turns; q = self.p0 * self.turns / (self.p1 - 6)
        p = 6 + (self.p1 - 6) * (q * f + (1 - q) * f ** (1 + self.bow))
        e = self.ecc * f * np.clip(x / .6, 0, 1) ** 2
        u = (1 + e * np.cos(phi - self.apse)) / p * -np.expm1(-np.clip(phi - self.phi0, 0, None) / self.into)
        return np.where(phi < self.phi6, 1 / np.maximum(u, 1 / 399), np.interp(phi - self.phi6, self.deep, self.rin))


def cum(y, a): return np.r_[0, np.cumsum((y[1:] + y[:-1]) / 2 * np.diff(a))]

def page(m, a):
    x, y, c, q = m * np.sin(a), m * np.cos(a), np.cos(ROLL), np.sin(ROLL)      # y down; the roll lifts the right-hand side
    return np.column_stack([AT[0] + c * x + q * y, AT[1] - q * x + c * y])

def ramp(x): x = np.clip(x, 0, 1); return x * x * (3 - 2 * x)

def inside(q): return (q[:, 0] > 15) & (q[:, 0] < 282) & (q[:, 1] > 15) & (q[:, 1] < 195)


def thread(n, setting):
    """The whole line in image n (0 over the hole, 1 round it), page mm, y down, from the frame to the closed horizon."""
    w = Winding(**setting)
    a0, a1 = P.sky_angle(np.array([w.phi0 + 1e-4, w.stop]) - n * np.pi, INCL)
    phi = lambda a: P.azimuth(a, INCL) + n * np.pi
    lnb = lambda a, d: np.log(P.b(n, a, np.clip(w(phi(a)) + d, 2, 400), INCL) * S)       # d = M outward in the disk
    slope = lambda a, d: (lnb(a + 2e-3, d) - lnb(a - 2e-3, d)) / 4e-3
    rise = lambda a, d: (lnb(a, d + 5e-3) - lnb(a, d - 5e-3)) / 1e-2

    a = np.linspace(a0, a1, int((a1 - a0) / 1e-3)); m = np.exp(lnb(a, 0)); k = slope(a, 0)
    along = m * np.sqrt(1 + k * k); s = cum(along * 26 / WAVE[n], a); a = np.interp(np.arange(0, s[-1]), s, a)
    m = np.exp(lnb(a, 0)); k = slope(a, 0); r = w(phi(a)); along = m * np.sqrt(1 + k * k)
    F = np.where(r > 6, P.flux(n, a, np.maximum(r, 6.0001), INCL)[0], 0) / PEAK
    if n:                                               # the opaque disk, out to the black ribbon's front edge, blocks the light behind it
        front = lambda R: P.b(0, a, np.full_like(a, R), INCL) * S
        F = F * (1 - ramp((m - front(4.)) / 4 + 1) * ramp((front(EDGE) - m) / FADE + 1))
    swing = TALL * F ** POWER * F / (F + DIM)           # mm on the page, crest to trough, square to the line
    q = page(m, a); o = np.flatnonzero(~inside(q)); far = cum(along, a)        # mm along the thread since it entered the sheet
    swing = swing * ramp((far - far[o[-1] if len(o) else 0] - 6) / ENTER)       # it enters still
    f = np.clip((swing - .1) / .9, 0, 1); f = f * f * (3 - 2 * f)       # thinner than the pen: drawn straight
    lam = WAVE[n] * (1 + .5 * np.exp(-swing / 1.2))        # one wavelength; a little longer where the wave is hardly thicker than the pen
    dx, dy = np.gradient(m * np.sin(a), a), np.gradient(m * np.cos(a), a)
    bend = np.abs(np.gradient(np.unwrap(np.arctan2(dy, dx)), a)) / along
    pack = np.clip(1 - bend * swing / 2, .50, 1)        # round the tips the strands fan: count them where they are closest
    x = TAU * cum(along * pack / lam, a)
    c = .42 * np.clip(swing / lam - .9, 0, 1.6) / 1.6   # tall waves: parallel strands, round crests
    th = x.copy()
    for _ in range(40): th -= (th - c * np.sin(2 * th) - x) / (1 - 2 * c * np.cos(2 * th) + .15)
    goal = swing / 2 * f * np.sin(th)
    b, d, N = a.copy(), np.zeros_like(a), 10                # walk that many mm outward or inward, square to the family of turns
    def step(b, d):
        q, u, g = np.exp(lnb(b, d)), slope(b, d), np.maximum(rise(b, d), 1e-5); e = np.sqrt(1 + u * u)
        return -u / (q * e), e / (q * g)                    # d(angle), d(M in the disk) per mm; the first is -u*rise/(1+u^2) * the second
    for _ in range(N):
        p1, p2 = step(b, d); p1, p2 = step(b + p1 * goal / N / 2, d + p2 * goal / N / 2); b += p1 * goal / N; d += p2 * goal / N
    xy = page(np.exp(lnb(b, d)), b)
    e = np.linspace(a[-1], a[-1] + TAU, 1441)
    xy = np.vstack([xy, page(P.b(n, e, np.full_like(e, 2.), INCL) * S, e)])
    out = np.flatnonzero(~inside(xy)); i = out[-1] + 1   # it is outside the frame for the last time just before i
    p, o = xy[i], xy[i - 1]; lim = np.array([[15, 15], [282, 195.]])
    with np.errstate(divide="ignore", invalid="ignore"): cut = (lim - p) / (o - p)
    xy = np.vstack([p + np.nanmin(np.where(cut >= 0, cut, np.nan)) * (o - p), xy[i:]])

    prev = lambda v: np.interp(a - TAU, a, v, left=np.nan)               # the same direction one turn earlier (further out)
    rout = w(phi(a) - TAU); gap = m * (np.exp(np.log(P.b(n, a, np.clip(rout, 2, 400), INCL) * S) - np.log(m)) - 1) / np.sqrt(1 + k * k)
    free = (gap - swing * f / 2 - prev(swing * f) / 2)[i:]; o = (r[i:] > 2.2) & np.isfinite(free) & (np.arange(len(a) - i) > 0) & (rout[i:] < 390)
    j = np.argmin(np.where(o, free, 9e9)); t = np.argmax((swing * f)[i:]); L = np.hypot(*np.diff(xy, axis=0).T).sum() / 1000
    tops = [np.interp((2 * q + 1) * np.pi, a, m) for q in range(-1, 9) if a[i] < (2 * q + 1) * np.pi < a[-1]]
    rt = [np.interp((2 * q + 1) * np.pi, a, r) for q in range(-1, 9) if a[i] < (2 * q + 1) * np.pi < a[-1]]
    print("black red".split()[n], f"{L:.1f} m, enters {xy[0].round(1)} at r={r[i]:.0f}, ends {xy[-1].round(1)}, x {xy[:,0].min():.0f}-{xy[:,0].max():.0f} y {xy[:,1].min():.0f}-{xy[:,1].max():.0f}, frame crossings {np.abs(np.diff(inside(xy[1:]).astype(int))).sum()}"
          f"; least paper between turns {free[j]:.2f} at {page(m[i:][j:j+1], a[i:][j:j+1])[0].round(0)} r {r[i:][j]:.1f}; tallest {(swing*f)[i:][t]:.1f} mm at r {r[i:][t]:.1f} {page(m[i:][t:t+1], a[i:][t:t+1])[0].round(0)}; over the top b {np.round(tops,1)} r {np.round(rt,1)}", flush=True)
    return xy * [1, -1]


def piece():
    return {"layers": [("over", "#111111", [thread(0, BLACK)]), ("round", "#c8102e", [thread(1, RED)])], "bounds": P.BOUNDS}
