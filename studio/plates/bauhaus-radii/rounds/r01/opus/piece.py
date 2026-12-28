"""BAUHAUS RADII: 2, 3, 6 and 3 sqrt 3, one scale (10 mm = 1 M). See NOTES.md for the sheet plan."""
import numpy as np
from scipy.integrate import solve_ivp
from lens import *
from forms import *
from eventHorizon.physics.fast_geodesics import flux_observed_vec

XM, YM = 26.7, 18.0                    # sheet, in M
HOLE = np.array([17.0, 7.4])           # the hole
DISC = np.array([3.6, 7.4])            # what a distant eye sees, on the same axis
R_H, R_PH, R_ISCO = 2.0, 3.0, 6.0
BAR = 0.55                             # half width of the bar
F = 0.055                              # solid fill, 0.55 mm
RAY = 0.17                             # spacing of the incoming beam in impact parameter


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


def spiral(c, r):
    """A solid disc in one stroke, closed by its exact rim."""
    n = r / F; t = np.linspace(0, 1, int(n * 140)); a = 2 * np.pi * n * t
    s = c + (r * t)[:, None] * np.column_stack([np.cos(a), np.sin(a)])
    a = a[-1] + np.linspace(0, 2 * np.pi, 400)
    return np.vstack([s, c + r * np.column_stack([np.cos(a), np.sin(a)])])


def ray(b, phi_max):
    """Photon from the far left with impact parameter b: u'' = 3u^2 - u, u(0) = 0, u'(0) = 1/b."""
    s = solve_ivp(lambda t, y: [y[1], 3 * y[0] ** 2 - y[0]], (0, phi_max), [0, 1 / b], rtol=1e-11, atol=1e-13, dense_output=True)
    t = np.r_[np.geomspace(0.05, 0.6, 500), np.linspace(0.6, phi_max, 1200)[1:]]; r = 1 / s.sol(t)[0]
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


def piece():
    left = lambda p: page(p) & (p[:, 0] <= HOLE[0] - BAR)
    free = lambda p: page(p) & ~in_bar(p)
    # light
    blue = []
    for b in np.arange(BC + RAY, 14, RAY): blue += clip(ray(b, 1.9), left)
    blue += clip(critical(7.4), free)          # here it is 0.03 mm from r = 3M: the circle takes over
    blue.append(circle(HOLE, R_PH))
    # matter
    red = []
    right = lambda p: page(p) & (p[:, 0] >= HOLE[0] + BAR)
    for k, r in enumerate(flux_rings(0.075, 0.6)):
        arcs = clip(circle(HOLE, r, -90, 90), right); red += [a[::-1] for a in arcs] if k % 2 else arcs
    body = HOLE + R_ISCO * np.array([np.cos(np.radians(BODY)), np.sin(np.radians(BODY))])
    red += clip(plunge(BODY, 5.56), lambda p: free(p) & (rad(p, body) > DOT))
    # geometry
    black = clip(spiral(DISC, BC), page)
    black.append(spiral(HOLE, R_H))
    xs = np.linspace(-BAR, BAR, int(round(2 * BAR / F)) + 1)
    for k, x in enumerate(xs):
        g = np.sqrt(R_PH ** 2 - x ** 2)
        for s in ([[HOLE[0] + x, HOLE[1] + g], [HOLE[0] + x, YM]], [[HOLE[0] + x, HOLE[1] - g], [HOLE[0] + x, 0]]):
            black.append(np.array(s[:: 1 if k % 2 else -1]))
    black += clip(circle(HOLE, R_ISCO), lambda p: free(p) & (rad(p, body) > DOT))
    black.append(spiral(body, DOT))
    # the four lengths, to scale, at the foot of the sheet
    for (L, pen), y in zip([(R_H, black), (R_PH, blue), (BC, black), (R_ISCO, red)], (1.29, 0.86, 0.43, 0.0)):
        pen.extend(rect(0, y, L, y + 0.22, 5))
    return {"layers": [("light", BLUE, blue), ("matter", RED, red), ("geometry", BLACK, black)], "bounds": (0, 0, XM, YM)}


BODY, DOT = -38.0, 0.44           # the falling body: angle on the 6M circle, radius
