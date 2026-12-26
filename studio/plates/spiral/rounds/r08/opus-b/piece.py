"""One-line spiral, round 8, line B: RED SUN, SEEN FROM BELOW THE DISK. Lengths in page mm, M = 1.

The observer sits under the disk plane instead of over it, with the camera rolled. The bent far half of the disk now
hangs down as a black bowl and the second image, light that went round the hole, rises over the disk's edge as a red sun.
Two pen strokes: black (first image) and red (second image). The black pen
first draws the window of the page, then turns in from it; the red enters at the top edge. Each winds in, trembles with the light we receive, goes still at 6M, falls freely and runs into its own image of the horizon."""
import sys; from pathlib import Path
import numpy as np
from scipy.optimize import brentq
sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if p.name == "spiral") / "data"))
import physics as P

TAU = 2 * np.pi
INCL = np.radians(77)                              # from the disk's other axis: 103 degrees from the one it spins about
S, AT, ROLL = 7.45, (152.5, 95.), np.radians(31)   # mm per M; hole on the page; roll (positive: left side goes down)
POWER, TIGHT = .3, 1.16                          # crest height ~ F^0.3, the light as an eye would rank it
LOOSE = .5                                         # TIGHT: least mm from crest to crest inside a tip; LOOSE: extra room outside it
PEAK = P.flux_peak(INCL)
BLACK = dict(l6=2.6, lane=2.9, power=6., land=72., arrive=45., turns=5, share=.95, clear=1.6, wave=1.2, window=True)
RED = dict(l6=12., lane=24., power=3., land=150., arrive=185., turns=1, share=.84, clear=1.3, wave=1.6)
FRAME = np.array([[15.02, 15.02], [281.98, 194.98]])
EASE = .15                                         # M: the fall bends into the horizon's own circle over this depth

_r = np.r_[np.linspace(6, 30, 6001), np.geomspace(30, 398, 4001)[1:]]


class Winding:
    """r of the thread: lanes of `lane` M per turn, opening beyond `far` to a nearly straight arrival; free fall inside 6M."""
    def __init__(self, l6, lane, power, land, arrive, turns, **_):
        self.fr = np.linspace(6, 2, 4001); self.fall = P.plunge(self.fr, P.inflow(l6))
        self.end = np.radians(land); self.phi6 = self.end - self.fall[-1]; total = (self.phi6 - np.radians(arrive)) / TAU % 1 + turns      # turns from the arrival direction to 6M
        near = l6 + (lane - l6) * -np.expm1((6 - _r) / 2.0)
        def back(far): d = 1 / (near * (1 + (_r / far) ** power)); return np.r_[0, np.cumsum((d[1:] + d[:-1]) / 2 * np.diff(_r))]
        self.far = brentq(lambda f: back(f)[-1] - total, 6, 300); self.back = back(self.far); self.start = self.phi6 - TAU * total

    def __call__(self, phi, t=0.0):                # t: the same thread, t turns further out
        x = (self.phi6 - phi) / TAU + t
        y = np.interp(-TAU * x, self.fall, self.fr) - 2 - 1.09 * np.clip(-TAU * x - self.fall[-1], 0, None)       # goes on below 0 past the horizon
        soft = 2 + EASE * np.logaddexp(0, y / EASE) if EASE else 2 + np.maximum(y, 0)
        return np.where(x >= 0, np.interp(x, self.back, _r), np.where(y > 1, 2 + y, np.minimum(soft, 6)))


def cum(y, a): return np.r_[0, np.cumsum((y[1:] + y[:-1]) / 2 * np.diff(a))]


def page(m, a):
    """Sky radius (mm) and sky angle to the page, y down. Seen from below: up and down change places, left stays left."""
    x, y = m * np.sin(a), -m * np.cos(a); c, s = np.cos(ROLL), np.sin(ROLL)
    return np.column_stack([AT[0] + c * x + s * y, AT[1] - s * x + c * y])


def thread(n, kw, name):
    w = Winding(**kw); a0, a1 = P.sky_angle(np.array([w.start + 1e-3, w.end + 6 * EASE]) - n * np.pi, INCL)
    phi = lambda a: P.azimuth(a, INCL) + n * np.pi
    lnb = lambda a, t: np.log(P.b(n, a, w(phi(a), t), INCL) * S)
    slope = lambda a, t: (lnb(a + 2e-3, t) - lnb(a - 2e-3, t)) / 4e-3
    rise = lambda a, t: (lnb(a, t + 2e-3) - lnb(a, t - 2e-3)) / 4e-3
    def drift(a, t): k = slope(a, t); return -k * rise(a, t) / (1 + k * k)          # swing square to the thread
    inside = lambda q: ((q > FRAME[0]) & (q < FRAME[1])).all(1)

    a = np.arange(a0, a1, 1e-3); q = page(np.exp(lnb(a, 0)), a)
    out = np.flatnonzero(~inside(q)); first = out[-1] if len(out) else 0
    ed = np.flatnonzero(np.diff(inside(q).astype(int))); print("mean-line crossings", [(q[i].round().tolist(), round(float(w(phi(a[i:i+1]))[0]))) for i in ed])
    a = a[first:]; m = np.exp(lnb(a, 0)); k = slope(a, 0)
    s = cum(m * np.sqrt(1 + k * k) * 26 / kw["wave"], a); a = np.interp(np.r_[np.arange(0, s[-1]), s[-1]], s, a)
    m = np.exp(lnb(a, 0)); k = slope(a, 0); r = w(phi(a)); along = m * np.sqrt(1 + k * k)
    flux = np.where(r > 6, P.flux(n, a, np.maximum(r, 6.0001), INCL)[0], 0) / PEAK
    tone = flux ** POWER
    gap = [m * np.abs(np.exp(lnb(a, t) - lnb(a, 0)) - 1) / np.sqrt(1 + k * k) for t in (.5, -.5)]   # mm to the lane's two edges
    half = [.5 * kw["share"] * np.clip(1 - .5 * kw["clear"] / np.maximum(g, 1e-6), 0, 1) for g in gap]
    open_ = 1 / (1 + (r / w.far) ** kw["power"])     # the arriving stretch swings no wider than a wound lane: one crest scale per line
    half = [h * open_ for h in half]
    d = cum(along, a); half = [h * np.clip(d / 60, 0, 1) ** 2 for h in half]          # enters still, at the frame
    swing = 2 * sum(h * g for h, g in zip(half, gap)) * tone
    f = np.clip((swing - .15) / .35, 0, 1); f = f * f * (3 - 2 * f)
    p = page(m, a); g1 = np.gradient(p, axis=0); bend = np.abs(np.gradient(np.unwrap(np.arctan2(g1[:, 1], g1[:, 0])), a)) / along
    bend *= np.sign(np.median(np.gradient(np.unwrap(np.arctan2(g1[:, 1], g1[:, 0])), a)))       # > 0: the turn curls round the hole
    up, dn = [2 * h * g * tone for h, g in zip(half, gap)]                            # mm to crest and to trough
    rim = np.maximum(1 + bend * up, 1 - bend * dn)                                    # round a tip the strands fan out: count them on the outer side ...
    lam = kw["wave"] * (1 + LOOSE * np.clip(bend * (up + dn), 0, 1))                  # mm from crest to crest on that side
    x = TAU * cum(along * rim / lam, a)
    c = .42 * np.clip(swing / kw["wave"] - .9, 0, 1.6) / 1.6; th = x.copy()                # tall crests: parallel strands, round caps
    for _ in range(40): th -= (th - c * np.sin(2 * th) - x) / (1 - 2 * c * np.cos(2 * th) + .15)
    # ... and let only every 2nd, then every 4th strand reach the crowded inner side, as an engraver would
    k = np.floor((th - TAU / 4) / TAU).astype(int); reach = np.where(k % 2 == 1, 1., np.where(k % 4 == 2, .5, .25))
    stop = (1 - TIGHT * reach * rim / lam) / np.maximum(bend, 1e-4)            # mm inward at which strands of this rank get too close
    low = np.where(bend > 1e-3, np.clip(stop, -.6 * up, dn), dn) / np.maximum(dn, 1e-9) * half[1]
    v = np.sin(th); goal = (half[0] - (half[0] + low) * (1 - v) / 2) * tone * f
    b, h = a.copy(), goal / 8
    for i in range(8): b += h * drift(b + h / 2 * drift(b, i * h), (i + .5) * h)
    xy = page(np.exp(lnb(b, goal)), b)
    touch = a[np.flatnonzero(r > 2 + .2 / S)[-1]]                                      # from here on the fall and the horizon are one pen width
    e = np.linspace(a[-1], touch + TAU, 1441)[1:]; xy = np.vstack([xy, page(P.b(n, e, np.full_like(e, 2.), INCL) * S, e)])
    print(f"{name}: exits {len(np.flatnonzero(np.diff(inside(q).astype(int))))}, enters {xy[0].round(1)} at r={r[0]:.0f}, turns {(a[-1]-a[0])/TAU:.2f}, "
          f"far {w.far:.1f} tallest {swing.max():.1f} mm, x {xy[:,0].min():.0f}..{xy[:,0].max():.0f} y {xy[:,1].min():.0f}..{xy[:,1].max():.0f}, lands {xy[-1].round(1)}; "
          f"r over the squeezed side {np.round(w(np.pi*(1-n)+n*TAU*0+np.pi*2*n*0+TAU*np.arange(-6,1)+n*0),1)}")
    xy = np.clip(xy, FRAME[0], FRAME[1])
    if kw.get("window"):                                                              # the line first draws the window it then falls into
        (x0, y0), (x1, y1) = FRAME; xy[0, 0] = x1
        xy = np.vstack([[[x1, xy[0, 1]], [x1, y1], [x0, y1], [x0, y0], [x1, y0]], xy])
    return xy * [1, -1]


def piece():
    return {"layers": [("first image", "#111111", [thread(0, BLACK, "black")]), ("second image", "#c8102e", [thread(1, RED, "red")])], "bounds": P.BOUNDS}
