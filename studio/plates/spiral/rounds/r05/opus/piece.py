"""One-line spiral, round 5, opus line (Direction A). Lengths in page mm, M = 1.

One thread is wound over the disk plane, seen at 80 degrees, and shakes with the observed flux.
New here:
 1. the thread is wound as tightly as the disk glows: lane width ~ 1 / (emitted flux)^(1/3), so turns gather where
    the gas is hottest and the lanes open by themselves both outward and towards the dark edge at 6M;
 2. the winding is turned so that the free fall lands on the open flank of the horizon, across the curve;
 3. the ghost is a whole ring: the disk is a wire here, not a sheet, so the light that went under the hole shows too;
 4. tall waves are rounded meanders with parallel strands, and cross the page frame exactly at mid swing."""
import sys; from pathlib import Path
import numpy as np
sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if p.name == "spiral") / "data"))
import physics as P

INCL = np.radians(80)
S, AT = 6.4, (200.0, 104.0)                       # mm per M; the hole's centre on the page
TIGHT, SLACK = 1.93, .5                           # winding law: lane = TIGHT / ((Fe/Fe_max)^(1/3) + SLACK * 6/r), M per turn
LAND = np.radians(261.5)                            # sky angle where the thread meets the horizon (270 = left)
WAVE, CLEAR, LEAN = 1.6, 1.1, .7                 # mm between two crests; paper kept between turns; ray (0) .. normal (1)
RMAX = 130                                        # every turn beyond about 95M misses the page

# ---- winding: r as a function of azimuth ----
_r = np.r_[np.linspace(6, 20, 4001), np.geomspace(20, 400, 4001)[1:]]
_fe = P.flux_observed_vec(_r, 1.0, np.ones_like(_r))
_lane = TIGHT / (np.cbrt(np.maximum(_fe / _fe.max(), 0)) + SLACK * 6 / _r)
_back = np.r_[0, np.cumsum((1 / _lane[1:] + 1 / _lane[:-1]) / 2 * np.diff(_r))]     # turns from 6M out to r
_fr = np.linspace(6, 2, 4001); _fall = P.plunge(_fr, P.inflow(_lane[0]))             # free fall, same slope at 6M
PHI6 = float(P.azimuth(LAND, INCL)) - _fall[-1]


def radius(phi):
    """Radius of the thread: chosen winding outside 6M, free fall inside, 2 at the horizon."""
    back = (PHI6 - phi) / (2 * np.pi)
    return np.where(back >= 0, np.interp(back, _back, _r), np.interp(-2 * np.pi * back, _fall, _fr))


def cum(y, a): return np.r_[0, np.cumsum((y[1:] + y[:-1]) / 2 * np.diff(a))]


def thread_line():
    turns = np.interp(RMAX, _r, _back)
    a0, a1 = P.sky_angle(np.array([PHI6 - 2 * np.pi * turns, PHI6 + _fall[-1] * (1 - 1e-6)]), INCL)

    def lnb(a, t):                                 # log image radius of the thread shifted outward by t turns
        return np.log(P.b(0, a, np.clip(radius(P.azimuth(a, INCL) - 2 * np.pi * t), 2, 400), INCL) * S)
    slope = lambda a, t: (lnb(a + 2e-3, t) - lnb(a - 2e-3, t)) / 4e-3
    rise = lambda a, t: (lnb(a, t + 2e-3) - lnb(a, t - 2e-3)) / 4e-3

    def drift(a, t):                               # d(alpha)/dt along a swing curve
        k = slope(a, t); return -LEAN * k * rise(a, t) / (1 + LEAN * k * k)

    a = np.linspace(a0, a1, int((a1 - a0) / 1e-3)); m = np.exp(lnb(a, 0)); k = slope(a, 0)
    across = m * (1 + LEAN * k * k) / np.sqrt(1 + (LEAN * k) ** 2)      # mm between swing curves, per radian
    n = cum(np.maximum(across * 26 / WAVE, m * np.sqrt(1 + k * k) / .25), a)
    a, across = (np.interp(np.arange(0, n[-1]), n, q) for q in (a, across))
    m = np.exp(lnb(a, 0)); k = slope(a, 0); r = radius(P.azimuth(a, INCL))
    F, z = P.flux(0, a, r, INCL); tone = F / P.flux_peak(INCL)

    gap = [m * np.abs(np.exp(lnb(a, t) - lnb(a, 0)) - 1) / np.sqrt(1 + k * k) for t in (1, -1)]  # mm to each neighbour
    share = [.5 * (1 - np.minimum(CLEAR / np.maximum(g, 1e-6), .4)) for g in gap]                # of a turn, free to fill
    swing = sum(s * g for s, g in zip(share, gap)) * tone                                        # mm, crest to trough
    f = np.clip((swing - .3) / .4, 0, 1); f = f * f * (3 - 2 * f)       # thinner than the pen: drawn straight

    x = 2 * np.pi * cum(across, a) / WAVE          # phase; nudged (under 1%) to a mid-swing at every frame crossing
    px, py = AT[0] + m * np.sin(a), AT[1] + m * np.cos(a)
    on = (px > 15) & (px < 282) & (py > 15) & (py < 195)
    cut = np.flatnonzero(np.diff(on.astype(int)))
    x = x + np.interp(x, x[cut], np.round(x[cut] / np.pi) * np.pi - x[cut])
    c = .42 * np.clip(swing / WAVE - .9, 0, 1.6) / 1.6                  # tall waves: broad crests, parallel strands
    th = x.copy()
    for _ in range(40): th -= (th - c * np.sin(2 * th) - x) / (1 - 2 * c * np.cos(2 * th) + .15)
    w = np.sin(th)
    goal = np.where(w > 0, share[0], share[1]) * tone * f * w
    b, h = a.copy(), goal / 8                      # follow the swing curve: 8 midpoint steps
    for i in range(8):
        b += h * drift(b + h / 2 * drift(b, i * h), (i + .5) * h)
    q = np.exp(lnb(b, goal))
    return dict(xy=np.column_stack([q * np.sin(b), q * np.cos(b)]), a=a, r=r, swing=swing * f, gap=gap[0], on=on)


def ghost_ring(r=9.55):
    """Second image of the circle where the disk emits most, all the way round."""
    a = np.linspace(0, 2 * np.pi, 2881); return P.image(1, a, np.full_like(a, r), INCL) * S * [1, -1]


def piece():
    d = thread_line(); on = d["on"]; out = on & (d["r"] > 6)
    print(f"lanes {_lane.min():.2f}M at {_r[_lane.argmin()]:.1f}M, {_lane[0]:.2f}M at 6M; fall {_fall[-1] / 2 / np.pi:.2f} turns; phi6 {PHI6 % (2 * np.pi):.2f}")
    print(f"on page: gap >= {d['gap'][out].min():.2f} mm, swing <= {d['swing'][on].max():.1f} mm, r <= {d['r'][on].max():.0f}M")
    black = P.to_page(d["xy"], *AT) + P.to_page(P.horizon_line(INCL, S), *AT)
    red = P.to_page(ghost_ring(), *AT)
    print("strokes:", " ".join(f"({q[0][0]:.0f},{-q[0][1]:.0f})-({q[-1][0]:.0f},{-q[-1][1]:.0f}):{np.hypot(*np.diff(q, axis=0).T).sum():.0f}" for q in black + red))
    return {"layers": [("thread", "#111111", black), ("ghost", "#c8102e", red)], "bounds": P.BOUNDS}
