"""BAUHAUS RADII: 2, 3, 6 and 3 sqrt 3, round 3: one dark shadow, one falling band of light, matter that ends on light; one scale (10 mm = 1 M). See NOTES.md for the sheet plan."""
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


def outgoing(q):
    """Radius (rising) and polar angle in degrees of a ray after its closest approach."""
    d = q - HOLE; r = np.hypot(*d.T); i = r.argmin()
    return r[i:], np.degrees(np.unwrap(np.arctan2(d[i:, 1], d[i:, 0])))


def leave(q, r):
    """Angle at which a ray crosses radius r on its way out."""
    rr, a = outgoing(q); return np.interp(r, rr, a)


def at(r, deg): return HOLE + r * np.array([np.cos(np.radians(deg)), np.sin(np.radians(deg))])


def landing(q):
    """The ray up to the inner edge of the disk, where it lands."""
    r = rad(q); i = r.argmin(); j = i + np.flatnonzero(r[i:] > R_ISCO)[0]
    return np.vstack([q[:j], at(R_ISCO, leave(q, R_ISCO))])


def flip(strokes, k): return [a[::-1] for a in strokes[::-1]] if k % 2 else strokes


def piece():
    free = lambda p: page(p) & ~in_bar(p)
    beam = [ray(BC + k * RAY) for k in range(1, N_RAYS + 1)]
    body = at(R_ISCO, leave(beam[LIT - 1], R_ISCO)); sat = at(FALL_R, FALL)
    clear = lambda p: free(p) & (rad(p, body) > DOT) & (rad(p, sat) > DOT_F)
    # light: one band. Ray 1 is sent back, rays 2..EDGE-1 land on the disk, ray EDGE is the disk's upper boundary
    blue = []
    for k, q in enumerate(beam, 1):
        blue += flip(clip(landing(q) if 1 < k < EDGE else q, clear), k)
    blue += clip(critical(7.4), free)          # here it is 0.03 mm from r = 3M: the circle takes over
    blue.append(circle(HOLE, R_PH))
    blue += clip(circle(DISC, B_BACK, -180, 180), page)      # everything sent straight back arrives on this ring
    # matter: from the mast up to the light. Each orbit is generated between its two real ends
    red = []
    g = flux_rings(TIGHT, WIDE); g = np.r_[g[(g > R_ISCO + 0.1) & (g < R_PEAK - 0.05)], R_PEAK]
    for k, r in enumerate(g):
        a0 = -np.degrees(np.arccos(BAR / r)) if r < HOLE[1] else -np.degrees(np.arcsin(min(HOLE[1] / r, 1)))
        a0 = max(a0, -np.degrees(np.arccos(BAR / r)))
        red += flip(clip(circle(HOLE, r, a0, leave(beam[EDGE - 1], r)), lambda p: page(p + [0, 1e-9]) & (rad(p, body) > DOT)), k)
    red += clip(circle(HOLE, R_ISCO), clear)
    red += clip(plunge(FALL, FALL_R), clear)
    # geometry: the shadow, even rings, with one ring left out where the hole itself would end (2M)
    black = []
    for k in range(RINGS):
        r = BC - k * BC / RINGS
        if k != SKIP: black += flip(clip(circle(DISC, r, -180, 180), page), k)
    black += [spiral(HOLE, R_H, 0.05), spiral(body, DOT), spiral(sat, DOT_F)]
    xs = np.linspace(-BAR, BAR, int(round(2 * BAR / F)) + 1)
    for k, x in enumerate(xs):
        c = np.sqrt(R_PH ** 2 - x ** 2); foot = 0.0 if x > 1e-9 else STEP_TOP
        black.append(np.array([[HOLE[0] + x, HOLE[1] + c], [HOLE[0] + x, YM]][:: 1 if k % 2 else -1]))
        black.append(np.array([[HOLE[0] + x, HOLE[1] - c], [HOLE[0] + x, foot]][:: 1 if k % 2 else -1]))
    # the four radii as steps let into the foot of the mast: full true lengths from the hole's axis, tips plumb below the circles
    for (L, pen), y in zip([(R_H, black), (R_PH, blue), (BC, black), (R_ISCO, red)], (1.08, 0.72, 0.36, 0.0)):
        pen.extend(rect(HOLE[0] - L, y, HOLE[0], y + 0.22, 5))
    return {"layers": [("light", BLUE, blue), ("matter", RED, red), ("geometry", BLACK, black)], "bounds": (0, 0, XM, YM)}


N_RAYS = 19                       # the band: top edge at b = 8.25M
EDGE = 12                         # the ray that bounds the disk from above
RINGS = 86                        # shadow rings, 0.60 mm apart
SKIP = 53                         # the ring nearest r = 2M
STEP_TOP = 1.40                   # the left half of the mast ends level with the bottom of the 6M circle
WIDE = 0.24                       # loosest red spacing, at 6M
FALL, FALL_R, DOT_F = 238.0, 4.335, 0.27   # the falling body: angle, radius, size
TIGHT = 0.065                     # closest red spacing, at the flux peak
LIT, DOT = 5, 0.44                # the body on its last stable orbit: lit by the fifth ray, radius
