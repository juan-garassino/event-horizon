"""One-line spiral, round 6, opus line: ONE LINE, SEEN TWICE. Lengths in page mm, M = 1, seen at 80 degrees.

Black: the thread as we see it directly. Red: the same thread seen a second time, by light that went round the hole.
New here:
 1. the disk is opaque and larger than the page on three sides; only its near edge is on the sheet, so the second
    image of the thread hangs complete below it, instead of being drawn through the disk or left out;
 2. the wave's length is the light's own: the gas glows as a black body, so its observed temperature goes as F^(1/4)
    and its colour (Wien) as F^(-1/4). Bright light is tall AND short-waved, faint light is low and long-waved;
 3. both images obey the same law, on the same scale."""
import sys; from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if p.name == "spiral") / "data"))
import physics as P

INCL, TAU = np.radians(80), 2 * np.pi
S, AT = 7.6, (201.0, 101.6)                        # mm per M; the hole's centre on the page
TIGHT, SLACK = 1.5, .5                           # winding law (r05): lane = TIGHT / ((Fe/Fe_max)^(1/3) + SLACK * 6/r), M per turn
LAND = np.radians(464)                            # sky angle where the thread meets the horizon (450 = right)
WAVE, CLEAR, LEAN = 1.4, .8, 1.0                  # wavelength at F = Fmax; paper kept between turns; swing along ray (0) .. normal (1)
START = 36                                        # the thread enters off the page, at the right, near this radius
PEAK = P.flux_peak(INCL)

# ---- winding: r as a function of azimuth ----
_r = np.r_[np.linspace(6, 20, 4001), np.geomspace(20, 400, 4001)[1:]]
_fe = P.flux_observed_vec(_r, 1.0, np.ones_like(_r))
_lane = TIGHT / (np.cbrt(np.maximum(_fe / _fe.max(), 0)) + SLACK * 6 / _r)
_back = np.r_[0, np.cumsum((1 / _lane[1:] + 1 / _lane[:-1]) / 2 * np.diff(_r))]     # turns from 6M out to r
_fr = np.linspace(6, 2, 4001); _fall = P.plunge(_fr, P.inflow(_lane[0]))             # free fall, same slope at 6M
PHI6 = float(P.azimuth(LAND, INCL)) - _fall[-1]
PHI0 = PHI6 - TAU * np.interp(START, _r, _back); PHI0 = np.round((PHI0 - np.pi / 2) / TAU) * TAU + np.pi / 2
PHI1 = PHI6 + _fall[-1] * (1 - 1e-6)


def radius(phi):
    """Radius of the thread: chosen winding outside 6M, free fall inside, 2 at the horizon."""
    back = (PHI6 - phi) / TAU
    return np.where(back >= 0, np.interp(back, _back, _r), np.interp(-TAU * back, _fall, _fr))


def cum(y, a): return np.r_[0, np.cumsum((y[1:] + y[:-1]) / 2 * np.diff(a))]


def thread(n):
    """The trembling thread in image n (0 direct, 1 ghost), page mm about the hole, y down."""
    a0, a1 = P.sky_angle(np.array([PHI0, PHI1]) - n * np.pi, INCL)
    phi = lambda a: P.azimuth(a, INCL) + n * np.pi

    def lnb(a, t):                                 # log image radius of the thread shifted outward by t turns
        return np.log(P.b(n, a, np.clip(radius(phi(a) - TAU * t), 2, 400), INCL) * S)
    slope = lambda a, t: (lnb(a + 2e-3, t) - lnb(a - 2e-3, t)) / 4e-3
    rise = lambda a, t: (lnb(a, t + 2e-3) - lnb(a, t - 2e-3)) / 4e-3

    def drift(a, t):                               # d(alpha)/dt along a swing curve
        k = slope(a, t); return -LEAN * k * rise(a, t) / (1 + LEAN * k * k)

    a = np.linspace(a0, a1, int((a1 - a0) / 1e-3)); m = np.exp(lnb(a, 0)); k = slope(a, 0)
    across = m * (1 + LEAN * k * k) / np.sqrt(1 + (LEAN * k) ** 2)      # mm between swing curves, per radian
    s = cum(np.maximum(across * 26 / WAVE, m * np.sqrt(1 + k * k) / .2), a)
    a, across = (np.interp(np.arange(0, s[-1]), s, q) for q in (a, across))
    m = np.exp(lnb(a, 0)); k = slope(a, 0); r = radius(phi(a))
    tone = P.flux(n, a, r, INCL)[0] / PEAK
    lam = WAVE * np.maximum(tone, 1e-3) ** -.25    # Wien: wavelength ~ 1 / observed temperature

    gap = [m * np.abs(np.exp(lnb(a, t) - lnb(a, 0)) - 1) / np.sqrt(1 + k * k) for t in (1, -1)]  # mm to each neighbour
    share = [.5 * (1 - np.minimum(CLEAR / np.maximum(g, 1e-6), .34)) for g in gap]                # of a turn, free to fill
    swing = sum(h * g for h, g in zip(share, gap)) * tone                                        # mm, crest to trough
    f = np.clip((swing - .08) / .2, 0, 1); f = f * f * (3 - 2 * f)      # far thinner than the pen: drawn straight

    x = TAU * cum(across / lam, a)                 # phase; nudged to a mid-swing at every frame crossing
    px, py = AT[0] + m * np.sin(a), AT[1] + m * np.cos(a)
    on = (px > 15) & (px < 282) & (py > 15) & (py < 195)
    cut = np.flatnonzero(np.diff(on.astype(int)))
    if len(cut): x = x + np.interp(x, x[cut], np.round(x[cut] / np.pi) * np.pi - x[cut])
    c = .42 * np.clip(swing / lam - .9, 0, 1.6) / 1.6                   # tall waves: broad crests, parallel strands
    th = x.copy()
    for _ in range(40): th -= (th - c * np.sin(2 * th) - x) / (1 - 2 * c * np.cos(2 * th) + .15)
    w = np.sin(th)
    goal = np.where(w > 0, share[0], share[1]) * tone * f * w
    b, h = a.copy(), goal / 8                      # follow the swing curve: 8 midpoint steps
    for i in range(8):
        b += h * drift(b + h / 2 * drift(b, i * h), (i + .5) * h)
    q = np.exp(lnb(b, goal))
    return dict(xy=np.column_stack([q * np.sin(b), q * np.cos(b)]), a=a, r=r, tone=tone, swing=swing * f, gap=gap[0], on=on)


def runs(mask):
    e = np.flatnonzero(np.diff(np.r_[0, mask.astype(int), 0])); return list(zip(e[::2], e[1::2]))


def ghost_below(d, g):
    """The second image of the thread, wherever it shows below the disk's near edge (the outermost drawn turn)."""
    p = d["xy"]; first = (d["a"] > d["a"][0]) & (np.cos(d["a"]) > 0)
    i, j = runs(first)[0]; rim = p[i:j]                             # the first passage in front of the hole
    o = np.argsort(rim[:, 0]); q = g["xy"]
    show = (q[:, 1] > np.interp(q[:, 0], rim[o, 0], rim[o, 1])) & (np.cos(g["a"]) > 0)
    return [q[u:v] for u, v in runs(show)]


def ghost_arch(d, r=9.55):
    """Over the hole every turn's second image falls within one pen width: one curve, ended on the drawn inner edge of the disk."""
    lim = np.interp(1.3, _back, _r); tree = cKDTree(d["xy"][(d["r"] >= 6) & (d["r"] < lim)])
    a = np.linspace(0, TAU, 40001); g = P.image(1, a, np.full_like(a, r), INCL) * S * [1, -1]
    hit = tree.query(g)[0] < .06; top = len(a) // 2
    return g[top - np.argmax(hit[top::-1]):top + np.argmax(hit[top:]) + 1]


def horizon():
    """Horizon curve as one closed pass whose seam sits where the thread lands."""
    h = P.horizon_line(INCL, S)[:-1]; i = int(np.round((LAND % TAU) / TAU * len(h))) % len(h)
    h = np.roll(h, -i, axis=0); return np.vstack([h, h[:1]])


def piece():
    d, g = thread(0), thread(1); on = d["on"]; out = on & (d["r"] > 6)
    below = ghost_below(d, g)
    black = P.to_page(d["xy"], *AT) + P.to_page(horizon(), *AT)
    red = P.to_page(ghost_arch(d), *AT) + [q for b in below for q in P.to_page(b, *AT, shortest=2)]
    print(f"r: start {d['r'][0]:.1f}M, on page up to {d['r'][on].max():.1f}M; phi6 {PHI6 % TAU:.2f}; lanes {_lane.min():.2f}M, {_lane[0]:.2f}M at 6M")
    print(f"gap >= {d['gap'][out].min():.2f} mm, swing <= {d['swing'][on].max():.1f} mm, tone <= {d['tone'][on].max():.2f}; ghost swing <= {g['swing'].max():.1f}")
    for name, qs in (("black", black), ("red", red)):
        print(name, " ".join(f"({q[0][0]:.0f},{-q[0][1]:.0f})-({q[-1][0]:.0f},{-q[-1][1]:.0f}):{np.hypot(*np.diff(q, axis=0).T).sum():.0f}" for q in qs))
    return {"layers": [("thread", "#111111", black), ("ghost", "#c8102e", red)], "bounds": P.BOUNDS}
