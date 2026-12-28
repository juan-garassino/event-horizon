"""One-line spiral, round 4, opus line (Direction A). Lengths in page mm, M = 1.

One thread is wound over the disk plane, seen at 80 degrees, and shakes with the observed flux.
New here: the wave does not swing along rays from the hole. It swings along one smooth family of
"swing curves" that crosses every turn, leaning from the ray towards the thread's own normal, so
the shoulders carry a proper wave instead of a stair. Distinct swing curves never meet and the swing
is measured in fractions of a turn, so neither neighbouring crests nor neighbouring turns can cross."""
import sys; from pathlib import Path
import numpy as np
sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if p.name == "spiral") / "data"))
import physics as P

INCL = np.radians(80)
S, PITCH, GROWTH, PHI6 = 6.4, 1.5, .15, 5.50       # mm per M; winding (M per turn, its growth); azimuth at 6M
AT = (202.5, 108.0)                               # the hole's centre on the page
POWER, WAVE, CLEAR, LEAN = 1.0, 1.6, .75, .3        # tone = (F/Fmax)^POWER, 1 is linear; wavelength; paper kept between turns; ray (0) .. normal (1)
RMAX = 395


def thread_line():
    v = P.inflow(PITCH); fall = P.plunge(2.0, v)[0]
    turns = np.log1p(GROWTH * (RMAX - 6) / PITCH) / GROWTH
    a0, a1 = P.sky_angle(np.array([PHI6 - 2 * np.pi * turns, PHI6 + fall * (1 - 1e-6)]), INCL)

    def lnb(a, t):                                 # log image radius of the thread shifted outward by t turns
        r = P.thread(P.azimuth(a, INCL) - 2 * np.pi * t, PITCH, GROWTH, PHI6)
        return np.log(P.b(0, a, np.clip(np.nan_to_num(r, nan=2.0), 2, 400), INCL) * S)
    slope = lambda a, t: (lnb(a + 1e-3, t) - lnb(a - 1e-3, t)) / 2e-3
    rise = lambda a, t: (lnb(a, t + 1e-3) - lnb(a, t - 1e-3)) / 2e-3

    def drift(a, t):                               # d(alpha)/dt along a swing curve
        k = slope(a, t); return -LEAN * k * rise(a, t) / (1 + LEAN * k * k)

    a = np.linspace(a0, a1, int((a1 - a0) / 1e-3)); m = np.exp(lnb(a, 0)); k = slope(a, 0)
    across = m * (1 + LEAN * k * k) / np.sqrt(1 + (LEAN * k) ** 2)      # mm between swing curves, per radian
    rate = np.maximum(across * 24 / WAVE, m * np.sqrt(1 + k * k) / .2)
    n = np.r_[0, np.cumsum((rate[1:] + rate[:-1]) / 2 * np.diff(a))]
    a, across = (np.interp(np.arange(0, n[-1]), n, q) for q in (a, across))
    m = np.exp(lnb(a, 0)); k = slope(a, 0); r = P.thread(P.azimuth(a, INCL), PITCH, GROWTH, PHI6)
    F, z = P.flux(0, a, np.nan_to_num(r, nan=2.0), INCL); tone = (F / P.flux_peak(INCL)) ** POWER

    gap = [m * np.abs(np.exp(lnb(a, t) - lnb(a, 0)) - 1) / np.sqrt(1 + k * k) for t in (1, -1)]  # mm to each neighbour
    share = [np.clip(.5 - CLEAR / 2 / np.maximum(g, 1e-6), 0, .5) for g in gap]                  # of a turn, free to fill
    swing = sum(s * g for s, g in zip(share, gap)) * tone                                        # mm, crest to trough
    f = np.clip((swing - .3) / .5, 0, 1); f = f * f * (3 - 2 * f)       # thinner than the pen: drawn straight
    w = np.sin(2 * np.pi * np.r_[0, np.cumsum((across[1:] + across[:-1]) / 2 * np.diff(a))] / WAVE)
    goal = np.where(w > 0, share[0], share[1]) * tone * f * w
    b, h = a.copy(), goal / 8                      # follow the swing curve: 8 midpoint steps
    for i in range(8):
        b += h * drift(b + h / 2 * drift(b, i * h), (i + .5) * h)
    q = np.exp(lnb(b, goal))
    return dict(xy=np.column_stack([q * np.sin(b), q * np.cos(b)]), r=r, swing=swing * f, gap=gap[0])


def piece():
    d = thread_line(); p = d["xy"] + AT
    on = (p[:, 0] > 15) & (p[:, 0] < 282) & (p[:, 1] > 15) & (p[:, 1] < 195)
    out = on & (d["r"] > 6)
    print(f"on page: gap between turns >= {d['gap'][out].min():.2f} mm, swing <= {d['swing'][on].max():.1f} mm, r <= {d['r'][on].max():.0f}M")
    black = P.to_page(d["xy"], *AT) + P.to_page(P.horizon_line(INCL, S), *AT)
    red = P.to_page(P.ghost_line(INCL, S, PITCH, GROWTH, PHI6), *AT)
    ends = np.array([e for q in black + red for e in (q[0], q[-1])]) * [1, -1]
    print("stroke ends:", " ".join(f"({x:.0f},{y:.0f})" for x, y in ends))
    return {"layers": [("thread", "#111111", black), ("ghost", "#c8102e", red)], "bounds": P.BOUNDS}
