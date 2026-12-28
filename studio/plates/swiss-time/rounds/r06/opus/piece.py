"""SWISS TIME, round 6: one clock falls into the hole, struck once per equal tick of OUR time.

World units are millimetres on the 267 x 180 sheet. The clock falls radially from rest at infinity:
    dr/dt = -(1 - 2M/r) sqrt(2M/r)      where we see it (centre of each disc)
    dtau/dt = 1 - 2M/r                  what its own hand has counted
Far out the strikes are evenly spaced; near r = 2M the steps and the hand both freeze on the rim.
"""
import numpy as np
from scipy.integrate import solve_ivp
from lens import *
from forms import *

WW, HH = 267.0, 180.0
M = 30.0                       # mm; the horizon disc is 120 mm wide, two thirds of the sheet height
HOLE = np.array([WW - 2 * M, 2 * M])   # tangent to the right and bottom margins
A = 22.5                       # clock radius
START = np.array([A, HH - A])  # first strike: tangent to the left and top margins
GAP, INK = 1.1, 0.5            # white cut where one strike hides the last; darkest pitch
SUB = 24                       # a disc's rings lie as far apart as it falls in 1/SUB hour
HAND_W, HAND_L, TAIL = 3.5, 18.0, 1.75   # hands turn about the disc's centre

AX = (START - HOLE) / np.hypot(*(START - HOLE))   # unit vector from the hole back along the fall
R0 = np.hypot(*(START - HOLE)) / M
own = lambda r: np.sqrt(2) / 3 * (R0 ** 1.5 - r ** 1.5)   # the clock's own time to fall from R0 to r, in M
TICK = own(2.0) / 3            # one hour: the clock starts at 9 and its own noon is the horizon crossing
END = 9 + own(0.0) / TICK      # its own time at the centre


def fall(n):
    """r (units of M) at strikes 0..n, one per hour of far time."""
    f = lambda t, y: [-(1 - 2 / y[0]) * np.sqrt(2 / y[0])]
    return solve_ivp(f, (0, n * TICK), [R0], t_eval=TICK * np.arange(n + 1), rtol=1e-11, atol=1e-13).y[0]


def circle(c, r, n=None, a0=0.0):
    u = a0 + np.linspace(0, 2 * np.pi, n or max(int(r * 2 * np.pi / 0.2), 24))
    return c + r * np.column_stack([np.cos(u), np.sin(u)])


def visible(p, outside, minlen=1.2):
    """Parts of polyline p where every test in `outside` (signed distance, > 0 is seen) holds; ends solved on the edge."""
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


def hand_frame(hour):
    b = np.pi / 2 - hour * np.pi / 6                 # an ordinary dial: 12 is up, 9 is left
    e = np.array([np.cos(b), np.sin(b)])
    return e, np.array([e[1], -e[0]])


def off_hand(c, hour, grow, length_=HAND_L, tail=TAIL, width=HAND_W):
    e, n = hand_frame(hour)
    def f(p):
        x, y = (p - c) @ e, (p - c) @ n
        return np.maximum(np.maximum(-tail - x, x - length_), np.abs(y) - width / 2) - grow
    return f


def box(c, hour, length_, tail, width, grow=0.0):
    e, n = hand_frame(hour); a, b, w = -tail - grow, length_ + grow, width / 2 + grow
    return densify(np.array([c + x * e + y * n for x, y in ((a, -w), (b, -w), (b, w), (a, w), (a, -w))]), 0.1)


def hand(c, hour, length_=HAND_L, tail=TAIL, width=HAND_W):
    """The hand: its outline, then lines running its whole length, 0.5 mm apart."""
    e, n = hand_frame(hour); m = int(round(width / 0.5))
    return [box(c, hour, length_, tail, width)] + [
        densify(np.array([c - (tail - 0.5) * e + y * n, c + (length_ - 0.5) * e + y * n])[::1 if i % 2 else -1], 0.1)
        for i, y in enumerate(np.linspace(-width / 2, width / 2, m + 1)[1:-1])]


def piece():
    r = fall(30); hours = 9 + own(r) / TICK; step = -np.diff(r) * M
    last = int(np.argmax(step < GAP + 0.6))          # past this the next strike is less than a pen line away
    C = [HOLE + AX * q * M for q in r[:last + 1]]
    disc = [off_disc(c, A + GAP) for c in C]
    red, black = [], []
    for k, c in enumerate(C):
        cover = disc[k + 1:]
        m = int(round(A / (max(step[k] / SUB, INK) if k < last else INK)))
        h = [q for line in hand(c, hours[k]) for q in visible(line, cover)]
        show = length(h) > 0.5 * length(hand(c, hours[k]))      # a hand mostly hidden by the next strike is left out
        slot = [off_hand(c, hours[k], 0.2)] if show else []
        for j in range(1, m + 1): red += visible(circle(c, A * j / m, a0=2.4 * j), cover + slot)
        if k < last:                                 # the crescent's inner edge, along the next strike's rim
            red += visible(circle(C[k + 1], A + GAP), [lambda x: A - np.hypot(*(x - c).T)] + slot + disc[k + 2:])
        if show: black += h
        if show and k < last:                        # where the next strike hides part of the hand, the hand ends on its rim
            black += visible(circle(C[k + 1], A + GAP), [lambda x: -off_hand(c, hours[k], 0)(x)] + disc[k + 2:], 0.6)
        print(f"{k}: r={r[k]:.3f}M step={step[k]:.2f}mm rate={1-2/r[k]:.3f} hour={hours[k]:.2f} hand={bool(show)} pitch={A/m:.2f}")
    print(f"TICK={TICK:.3f}M own time at centre={END:.3f}")
    big = dict(length_=HAND_L * 2 * M / A, tail=TAIL * 2 * M / A, width=HAND_W * 2 * M / A)
    slot = off_hand(HOLE, END, 1.0, **big); n = int(round(2 * M / 0.51))
    for j in range(1, n + 1): black += visible(circle(HOLE, 2 * M * j / n, a0=2.4 * j), disc + [slot])
    for k in range(len(C)):                          # the hole's edge along the discs that lie on it
        black += visible(circle(C[k], A + GAP), [lambda x: 2 * M - np.hypot(*(x - HOLE).T)] + [d for i, d in enumerate(disc) if i != k])
    red += hand(HOLE, END, **big); black.append(box(HOLE, END, grow=1.0, **big))
    return {"layers": [("hole and hands", BLACK, black), ("clock", RED, red)], "bounds": (0, 0, WW, HH)}
