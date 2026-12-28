"""SWISS TIME, round 7: one clock falls into the hole, struck once per equal tick of OUR time.

World units are millimetres on the 267 x 180 sheet. The clock falls radially from rest at infinity:
    dr/dt   = -(1 - 2M/r) sqrt(2M/r)     where we place it (centre of each disc)
    dtau/dt = 1 - 2M/r                   what its own hand has counted
    du/dtau = 1 / (1 - sqrt(2M/r))       how far apart its hourly flashes arrive far away
The strikes, the hand and the flashes all tell the same thing: the clock never reaches its own twelve.
"""
import numpy as np
from scipy.integrate import solve_ivp
from lens import *
from forms import *

WW, HH = 267.0, 180.0
M = 30.0                       # mm; the horizon disc is 120 mm wide, two thirds of the sheet height
HOLE = np.array([WW - 2 * M, 2 * M])   # tangent to the right and bottom margins
A = 22.5                       # clock radius, one eighth of the sheet height
START = np.array([A, HH - A])  # first strike: tangent to the left and top margins
GAP = 1.1                      # white cut where one strike hides the last
X0 = WW / 3 + 1.5              # the first flash stands on the sheet's left third
HUB = 3.0                      # every clock's rings start here, clear of the foot of its hand
INK = 0.47                     # ring pitch of a clock whose light is not stretched
CORE, RIM = 0.60, 0.495        # the hole's pitch at its centre and at its edge
HAND_W, HAND_L, TAIL, SLOT = 3.0, 18.0, 1.5, 0.55
REST = 0.4                     # rings stop this far short of an edge that is drawn, so grazing ones do not smear it
FIRST = 7.0                    # the hand starts at seven; its own twelve is the horizon

AX = (START - HOLE) / np.hypot(*(START - HOLE))   # unit vector from the hole back along the fall
R0 = np.hypot(*(START - HOLE)) / M
own = lambda r: np.sqrt(2) / 3 * (R0 ** 1.5 - r ** 1.5)   # the clock's own time to fall from R0 to r, in M
HOUR = own(2.0) / (12 - FIRST)
TICK = own(2.0) / 3            # far time between strikes: a third of the clock's whole fall by its own time


def fall(n):
    """r (units of M) at strikes 0..n."""
    f = lambda t, y: [-(1 - 2 / y[0]) * np.sqrt(2 / y[0])]
    return solve_ivp(f, (0, n * TICK), [R0], t_eval=TICK * np.arange(n + 1), rtol=1e-11, atol=1e-13).y[0]


def arrivals(hours):
    """Far arrival time (units of M, first flash = 0) of a flash sent at each of the clock's own hours."""
    f = lambda tau, y: [-np.sqrt(2 / y[0]), 1 / (1 - np.sqrt(2 / y[0]))]
    tau = (np.asarray(hours) - FIRST) * HOUR
    return solve_ivp(f, (0, tau[-1]), [R0, 0], t_eval=tau, rtol=1e-11, atol=1e-13).y[1]


def circle(c, r, a0=0.0):
    u = a0 + np.linspace(0, 2 * np.pi, max(int(r * 2 * np.pi / 0.2), 24))
    return c + r * np.column_stack([np.cos(u), np.sin(u)])


def visible(p, outside, minlen=1.5):
    """Parts of polyline p where every signed distance in `outside` is > 0; ends solved on the edge."""
    if not outside: return [p]
    d = np.min([f(p) for f in outside], axis=0)
    if (d > 0).all(): return [p]
    if np.allclose(p[0], p[-1]) and d[0] > 0:        # a closed ring: start it where it is hidden, so no seam shows
        k = int(np.argmin(d)); p = np.vstack([p[k:-1], p[:k + 1]]); d = np.r_[d[k:-1], d[:k + 1]]
    out = []
    for i, j in runs(d > 0):
        q = p[i:j]
        if i > 0: q = np.vstack([p[i] + (p[i - 1] - p[i]) * d[i] / (d[i] - d[i - 1]), q])
        if j < len(p): q = np.vstack([q, p[j - 1] + (p[j] - p[j - 1]) * d[j - 1] / (d[j - 1] - d[j])])
        if length([q]) > minlen: out.append(q)
    return out


def off_disc(c, r):
    return lambda p: np.hypot(*(p - c).T) - r


def rings(c, radii, edges, rest, slots=(), minlen=1.0):
    """Rings about c, the largest first. The outer one runs right up to the edges in front of it, so tips close; the
    others stop REST short, and a piece that only grazes an edge is not drawn, nor one shorter than minlen (the slot between the last two hands)."""
    out = []
    for j, r in enumerate(radii):
        for q in visible(circle(c, r, 2.4 * j), list(edges if j == 0 else rest) + list(slots), minlen):
            if j == 0 or not rest or np.min([f(q) for f in rest], axis=0).max() > 0.6: out.append(q)
    return out


def frame(hour):
    b = np.pi / 2 - hour * np.pi / 6                 # an ordinary dial: 12 is up, 9 is left
    e = np.array([np.cos(b), np.sin(b)])
    return e, np.array([e[1], -e[0]])


def off_hand(c, hour):
    e, n = frame(hour)
    def f(p):
        x, y = (p - c) @ e, (p - c) @ n
        return np.maximum(np.maximum(-TAIL - x, x - HAND_L), np.abs(y) - HAND_W / 2) - SLOT
    return f


def bar(c, hour, TAIL=TAIL):
    """A solid hand: an outline and full-length lines 0.5 mm apart."""
    e, n = frame(hour); w = HAND_W / 2
    rim = np.array([c + x * e + y * n for x, y in ((-TAIL, -w), (HAND_L, -w), (HAND_L, w), (-TAIL, w), (-TAIL, -w))])
    ys = np.linspace(-w, w, int(round(HAND_W / 0.5)) + 1)[1:-1]
    return [densify(rim, 0.1)] + [densify(np.array([c - (TAIL - 0.5) * e + y * n, c + (HAND_L - 0.5) * e + y * n])[::1 if i % 2 else -1], 0.1)
                                  for i, y in enumerate(ys)]


def piece():
    r = fall(20); step = -np.diff(r) * M; hours = FIRST + own(r) / HOUR
    last = int(np.argmax(step < HAND_W))             # stop when the next strike is less than a hand's width away
    r, hours = r[:last + 1], hours[:last + 1]
    C = [HOLE + AX * q * M for q in r]
    disc = [off_disc(c, A + GAP) for c in C]
    past = [off_disc(c, A + GAP + REST) for c in C]
    slots = [off_hand(c, h) for c, h in zip(C, hours)]   # every hand lies whole on top of all the clocks
    red, black = [], []
    for k, c in enumerate(C):
        rate = np.sqrt(1 - 2 / r[k]); n = int(round((A - HUB) / (INK / rate)))
        red += rings(c, np.linspace(A, HUB, n + 1), disc[k + 1:], past[k + 1:], slots, 3.2 if k == last else 1.0)
        if k < last:                                 # the crescent closes along the next strike's rim
            red += visible(circle(C[k + 1], A + GAP), [lambda x: A - np.hypot(*(x - c).T)] + slots + disc[k + 2:])
        black += bar(c, hours[k])
        print(f"{k}: r={r[k]:.3f}M step={step[k]:.2f}mm rate={rate:.3f} hour={hours[k]:.2f} pitch={(A-HUB)/n:.2f}")
    rad, R = [], 2 * M
    while R > 0.6: rad.append(R); R -= RIM + (CORE - RIM) * (1 - R / (2 * M))
    black += rings(HOLE, rad, disc, past)
    for k in range(last + 1):                        # the hole closes along the rims of the clocks in front of it
        black += visible(circle(C[k], A + GAP), [lambda x: 2 * M - np.hypot(*(x - HOLE).T)] + [d for i, d in enumerate(disc) if i != k])
    hs = np.arange(FIRST, 11.9, 0.5); u = arrivals(hs)   # flashes at the clock's own 7, 7:30, ... 11:30
    x = X0 + (WW - HAND_W / 2 - X0) * u / u[-1]
    print("arrivals", u, x)
    for q in x: red += bar(np.array([q, HH - HAND_L]), 12.0, A - HAND_L)
    return {"layers": [("hole and hands", BLACK, black), ("clock and its light", RED, red)], "bounds": (0, 0, WW, HH)}
