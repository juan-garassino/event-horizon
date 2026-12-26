"""BAUHAUS RADII: 2, 3, 6 and 3 sqrt 3, round 2: light enters, bends and leaves; one scale (10 mm = 1 M). See NOTES.md for the sheet plan."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from lens import *
from forms import *
from eventHorizon.physics.fast_geodesics import flux_observed_vec

XM, YM = 26.7, 18.0                    # sheet, in M
HOLE = np.array([17.15, 7.4])          # the hole; the flux peak at 9.55M then touches the right frame
DISC = np.array([3.6, 7.4])            # what a distant eye sees, on the same axis
R_H, R_PH, R_ISCO = 2.0, 3.0, 6.0
BAR = 0.55                             # half width of the bar
F = 0.055                              # solid fill, 0.55 mm
R_PEAK = 9.55                          # Novikov-Thorne flux maximum: rim of the disk quadrant
PALE = BC / 45                          # open pitch of the shadow disc: 45 even rings, 1.15 mm


def turn(b):
    """Total angle swept by a photon of impact parameter b > 3 sqrt 3, from far away to far away."""
    end = lambda t, y: y[0]
    end.terminal, end.direction = True, -1
    return solve_ivp(lambda t, y: [y[1], 3 * y[0] ** 2 - y[0]], (0, 30), [0, 1 / b], rtol=1e-11, atol=1e-13, events=end).t_events[0][0]


B_BACK = brentq(lambda b: turn(b) - 2 * np.pi, BC + 0.02, BC + 1)   # the ray sent straight back: 5.357M
RAY = B_BACK - BC                      # beam spacing, so that this ray is the first above the critical one


def clip(p, keep):
    """Parts of polyline p where keep(points) holds; every end is bisected onto the exact edge."""
    p = np.asarray(p, float); k = keep(p); out, cur = [], []
    def edge(a, b):                    # a kept, b not
        for _ in range(40):
            m = (a + b) / 2
            if keep(m[None])[0]: a = m
            else: b = m
        return a
    for i in range(len(p)):
        if k[i]:
            if i and not k[i - 1]: cur = [edge(p[i], p[i - 1])]
            cur.append(p[i])
        elif cur:
            cur.append(edge(p[i - 1], p[i])); out.append(np.array(cur)); cur = []
    if len(cur) > 1: out.append(np.array(cur))
    return out


def page(p): return (p[:, 0] >= 0) & (p[:, 0] <= XM) & (p[:, 1] >= 0) & (p[:, 1] <= YM)
def rad(p, c=HOLE): return np.hypot(*(p - c).T)
def circle(c, r, a0=0.0, a1=360.0):
    a = np.radians(np.linspace(a0, a1, max(int(abs(a1 - a0) * r / 3), 40)))
    return c + r * np.column_stack([np.cos(a), np.sin(a)])
def in_bar(p): return (np.abs(p[:, 0] - HOLE[0]) < BAR) & (rad(p) > R_PH)


def spiral(c, r, pitch=F):
    """A solid disc in one stroke, closed by its exact rim."""
    n = r / pitch; t = np.linspace(0, 1, int(n * 140)); a = 2 * np.pi * n * t
    s = c + (r * t)[:, None] * np.column_stack([np.cos(a), np.sin(a)])
    a = a[-1] + np.linspace(0, 2 * np.pi, 400)
    return np.vstack([s, c + r * np.column_stack([np.cos(a), np.sin(a)])])


def ray(b):
    """Photon from the far left with impact parameter b, u'' = 3u^2 - u, followed until it has left again."""
    out = lambda t, y: y[0] - 1 / 45
    out.terminal, out.direction = True, -1
    s = solve_ivp(lambda t, y: [y[1], 3 * y[0] ** 2 - y[0]], (0, 12), [0, 1 / b], rtol=1e-11, atol=1e-13, dense_output=True, events=out)
    e = s.t[-1]; t = np.r_[np.geomspace(0.05, 0.6, 500), np.linspace(0.6, e - 0.6, 1500)[1:], e + 0.02 - np.geomspace(0.62, 0.02, 700)[1:]]
    r = 1 / s.sol(t)[0]
    return HOLE + r[:, None] * np.column_stack([-np.cos(t), np.sin(t)])


def critical(phi_max):
    """b = 3 sqrt 3 exactly, closed form: it winds onto r = 3M and never arrives."""
    t = np.r_[np.geomspace(0.05, 0.6, 500), np.linspace(0.6, phi_max, 1500)[1:]]
    r = 1 / (-1 / 6 + 0.5 * np.tanh((t + 2 * np.arctanh(1 / np.sqrt(3))) / 2) ** 2)
    return HOLE + r[:, None] * np.column_stack([-np.cos(t), np.sin(t)])


def plunge(theta, r0, sense=-1):
    """Fall from the last stable orbit, exact: 1/r = 1/6 + 2/phi^2. From r0 at angle theta to r = 2M."""
    f = lambda r: np.sqrt(2 / (1 / r - 1 / 6))
    ph = np.linspace(f(r0), f(R_H), 1600); r = 1 / (1 / 6 + 2 / ph ** 2); a = np.radians(theta) + sense * (ph[0] - ph)
    return HOLE + r[:, None] * np.column_stack([np.cos(a), np.sin(a)])


def flux_rings(tight, widest):
    """Radii of circular orbits spaced as 1 / (light emitted per unit area): none at 6M, tightest at 9.55M."""
    g = np.linspace(6.0005, 16, 8000); f = flux_observed_vec(g, 1.0, np.ones_like(g)); f = np.nan_to_num(f) / np.nanmax(f)
    dens = np.maximum(f / tight, 1 / widest); c = np.r_[0, np.cumsum((dens[1:] + dens[:-1]) / 2 * np.diff(g))]
    return np.interp(np.arange(1, c[-1]), c, g)


def rect(x0, y0, x1, y1, n):
    """Solid horizontal bar: n separate rows with exact square ends."""
    return [np.array([[x0, y], [x1, y]][:: 1 if k % 2 == 0 else -1]) for k, y in enumerate(np.linspace(y0, y1, n))]


def in_field(p): return (p[:, 1] < HOLE[1]) & (p[:, 0] > HOLE[0]) & (rad(p) > R_ISCO) & (rad(p) < R_PEAK)


def piece():
    free = lambda p: page(p) & ~in_bar(p)
    q = ray(BC + LIT * RAY); body = q[np.flatnonzero(in_field(q))[0]]      # the body sits where this ray arrives at 6M
    body = HOLE + (body - HOLE) * R_ISCO / np.hypot(*(body - HOLE))
    sat = HOLE + FALL_R * np.array([np.cos(np.radians(FALL)), np.sin(np.radians(FALL))])
    clear = lambda p: free(p) & (rad(p, body) > DOT) & (rad(p, sat) > DOT_F)
    # light: in from the left, behind the mast, out to the frame or onto the edge of the disk quadrant
    blue = []
    for k, b in enumerate(np.arange(BC + RAY, 15, RAY)):
        q = ray(b); hit = np.flatnonzero(in_field(q))
        parts = clip(q if not len(hit) else q[:hit[0] + 1], lambda p: clear(p) & ~in_field(p)); blue += [a[::-1] for a in parts[::-1]] if k % 2 else parts
    blue += clip(critical(7.4), free)          # here it is 0.03 mm from r = 3M: the circle takes over
    blue.append(circle(HOLE, R_PH))
    # matter: one quadrant of the disk, 6M to the flux peak
    red = []
    quad = lambda p: page(p) & (p[:, 0] >= HOLE[0] + BAR) & (p[:, 1] <= HOLE[1]) & (rad(p, body) > DOT)
    g = flux_rings(TIGHT, WIDE); g = np.r_[g[(g > R_ISCO + 0.1) & (g < R_PEAK - 0.05)], R_PEAK]
    for k, r in enumerate(g):
        arcs = clip(circle(HOLE, r, -90, 0), quad); red += [a[::-1] for a in arcs[::-1]] if k % 2 else arcs
    red.append(np.array([HOLE + [R_ISCO, 0], HOLE + [R_PEAK, 0]]))
    red += clip(circle(HOLE, R_ISCO), clear)
    red += clip(plunge(FALL, FALL_R), clear)
    # geometry
    black = []
    for k in range(45):
        arcs = clip(circle(DISC, BC - k * PALE, -180, 180), page); black += [a[::-1] for a in arcs] if k % 2 else arcs
    black.append(spiral(HOLE, R_H))
    xs = np.linspace(-BAR, BAR, int(round(2 * BAR / F)) + 1)
    for k, x in enumerate(xs):
        c = np.sqrt(R_PH ** 2 - x ** 2)
        for s in ([[HOLE[0] + x, HOLE[1] + c], [HOLE[0] + x, YM]], [[HOLE[0] + x, HOLE[1] - c], [HOLE[0] + x, 0]]):
            black.append(np.array(s[:: 1 if k % 2 else -1]))
    black += [spiral(body, DOT), spiral(sat, DOT_F)]
    # the four radii as flags on the mast, measured from its axis: each tip is plumb below its own circle
    for (L, pen), y in zip([(R_H, black), (R_PH, blue), (BC, black), (R_ISCO, red)], (1.08, 0.72, 0.36, 0.0)):
        pen.extend(rect(HOLE[0] - L, y, HOLE[0] - BAR, y + 0.22, 5))
    return {"layers": [("light", BLUE, blue), ("matter", RED, red), ("geometry", BLACK, black)], "bounds": (0, 0, XM, YM)}


WIDE = 0.24                       # loosest red spacing, at 6M
FALL, FALL_R, DOT_F = 238.0, 4.335, 0.27   # the falling body: angle, radius, size
TIGHT = 0.065                     # closest red spacing, at the flux peak
LIT, DOT = 5, 0.44                # the body on its last stable orbit: lit by the fifth ray, radius
