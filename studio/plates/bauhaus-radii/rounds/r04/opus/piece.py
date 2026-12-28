"""BAUHAUS RADII: 2, 3, 6 and 3 sqrt 3, round 4: the hole and its shadow are one black disc drawn twice; the light aimed at the shadow pours into the hole. One scale, 10 mm = 1 M. Sheet plan in NOTES.md."""
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq
from lens import *
from forms import *

XM, YM = 26.7, 18.0                    # sheet, in M
HOLE = np.array([18.7, 8.0])           # the disk's rim (8M) touches the right and bottom frame
R_H, R_PH, R_ISCO, R_RIM = 2.0, 3.0, 6.0, 8.0
BAR = 0.5                              # half width of the mast: it is exactly 1 M wide
P = 0.05                               # pitch of a solid, 0.5 mm
GAP = R_PH + 0.10                      # the mast opens here: 1 mm outside the photon sphere, which passes whole
STEP_TOP = HOLE[1] - R_ISCO            # the steps fill the space under the 6M circle
STEPS, SEAM = 0.35, 0.20               # height of one step, and the seam between blocks

BAND, EDGE, LIT = range(4, 20), 12, 6  # beam rays kept above the pair; the ray that bounds the disk; the ray that meets the body
CAUGHT = 6                             # captured rays, at b = 3 sqrt 3 k / 6
TIGHT = 0.052                          # ring spacing at 6M; it grows as r^1.5 (tighter = faster orbit)
DOT, HALO = 0.42, 0.05
SWEEP = np.radians(270)                # angle the body sweeps from 6M to the horizon


def photon(b, phi_end=14.0):
    """Exact null geodesic from the far left, u'' = 3u^2 - u; until it is far again, or has reached the horizon."""
    far = lambda t, y: y[0] - 1 / 45
    far.terminal, far.direction = True, -1
    hor = lambda t, y: y[0] - 1 / R_H
    hor.terminal = True
    s = solve_ivp(lambda t, y: [y[1], 3 * y[0] ** 2 - y[0]], (0, phi_end), [0, 1 / b], rtol=1e-11, atol=1e-13, dense_output=True, events=(far, hor))
    e = s.t[-1]; t = np.r_[np.geomspace(1e-3, 0.6, 900), np.linspace(0.6, e, 2600)[1:]] if e > 0.7 else np.geomspace(1e-3, e, 2500)
    return polar(1 / s.sol(t)[0], np.pi - t)


def turn(b):
    end = lambda t, y: y[0]
    end.terminal, end.direction = True, -1
    return solve_ivp(lambda t, y: [y[1], 3 * y[0] ** 2 - y[0]], (0, 30), [0, 1 / b], rtol=1e-11, atol=1e-13, events=end).t_events[0][0]


B_BACK = brentq(lambda b: turn(b) - 2 * np.pi, BC + 0.02, BC + 1)   # the ray sent straight back: 5.357M
RAY = B_BACK - BC                      # beam spacing
DISC = np.array([B_BACK, HOLE[1]])     # the shadow, whole on the sheet: its ring touches the left frame


def critical():
    """b = 3 sqrt 3, closed form. It arrives, winds, and its last full turn IS the photon sphere."""
    t = np.r_[np.geomspace(0.05, 0.6, 500), np.linspace(0.6, 4 * np.pi, 4500)[1:]]
    return polar(1 / (-1 / 6 + 0.5 * np.tanh((t + 2 * np.arctanh(1 / np.sqrt(3))) / 2) ** 2), np.pi - t)


def plunge(theta):
    """Fall from the last stable orbit (L^2 = 12) after a small inward push e: (du/dphi)^2 = 2 (u - 1/6)^3 + e^2.
    The push is solved so that the fall sweeps SWEEP, starting on 6M at angle theta (radians), clockwise."""
    sweep = lambda e: quad(lambda s: 3 * s * s / np.sqrt(2 * s ** 9 + e * e), 0, (1 / 3) ** (1 / 3), limit=400)[0]
    e = brentq(lambda q: sweep(q) - SWEEP, 1e-5, 0.3)
    s = solve_ivp(lambda t, y: [np.sqrt(2 * max(y[0], 0) ** 3 + e * e)], (0, SWEEP), [0], rtol=1e-11, atol=1e-13, dense_output=True)
    t = np.linspace(0, SWEEP, 2500)
    return polar(1 / (1 / 6 + s.sol(t)[0]), theta - t)


def polar(r, a, c=HOLE): return c + np.asarray(r)[..., None] * np.column_stack([np.cos(a), np.sin(a)])
def rad(p, c=HOLE): return np.hypot(*(p - c).T)
def page(p): return (p[:, 0] >= 0) & (p[:, 0] <= XM) & (p[:, 1] >= 0) & (p[:, 1] <= YM)
def in_bar(p): return (np.abs(p[:, 0] - HOLE[0]) < BAR) & (rad(p) > GAP)
def circle(c, r, a0=0.0, a1=2 * np.pi):
    a = np.linspace(a0, a1, max(int(abs(a1 - a0) * r * 25), 60)); return polar(np.full_like(a, r), a, c)
def rings(c, r0, r1, n): return [circle(c, r, 2.4 * k, 2.4 * k + 2 * np.pi) for k, r in enumerate(np.linspace(r0, r1, n))]
def flip(strokes, k): return [a[::-1] for a in strokes[::-1]] if k % 2 else strokes


def clip(p, keep):
    """Parts of p where keep holds; every end is bisected onto the exact edge."""
    k = keep(p); out, cur = [], []
    def edge(a, b):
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


def leave(q, r):
    """Polar angle at which a ray crosses radius r on its way out."""
    d = q - HOLE; rr = np.hypot(*d.T); i = rr.argmin()
    return np.interp(r, rr[i:], np.unwrap(np.arctan2(d[i:, 1], d[i:, 0])))


def landing(q):
    """The ray up to the disk's inner edge."""
    r = rad(q); i = r.argmin(); j = i + np.flatnonzero(r[i:] > R_ISCO)[0]
    return np.vstack([q[:j], polar(R_ISCO, np.array([leave(q, R_ISCO)]))])


def orbits():
    """Radii from 6M to 8M with spacing proportional to the orbital period, r^1.5."""
    n = round((2 / np.sqrt(R_ISCO) - 2 / np.sqrt(R_RIM)) * R_ISCO ** 1.5 / TIGHT)
    return np.linspace(R_ISCO ** -0.5, R_RIM ** -0.5, n + 1) ** -2


def bar(x0, y0, x1, y1):
    """Solid bar: closed rectangles nested inside its own outline, down to its spine. Sides are multiples of 0.5 mm."""
    n = int(round(min(x1 - x0, y1 - y0) / (2 * P)))
    return [np.array([[x0 + d, y0 + d], [x1 - d, y0 + d], [x1 - d, y1 - d], [x0 + d, y1 - d], [x0 + d, y0 + d]]) for d in P * np.arange(n + 1) if min(x1 - x0, y1 - y0) - 2 * d > 0.01]


def pillar(y_flat, sign):
    """Solid mast block: loops nested in its outline. One end is flat (y_flat), the other is an arc round the photon sphere."""
    out = []
    for d in np.arange(10) / 19:             # 20 even verticals across 1 M
        w = BAR - d; s = np.linspace(w, -w, 60); arc = np.column_stack([HOLE[0] + s, HOLE[1] + sign * np.sqrt((GAP + d) ** 2 - s * s)])
        y = y_flat - sign * d
        out += [np.array([[HOLE[0] - w, y], [HOLE[0] + w, y]]), np.array([[HOLE[0] + w, y], arc[0]]), arc, np.array([arc[-1], [HOLE[0] - w, y]])]
    return out


def piece():
    beam = {k: photon(BC + k * RAY) for k in (1, *BAND)}
    spot = leave(beam[LIT], R_ISCO); body = polar(R_ISCO, np.array([spot]))[0]
    free = lambda p: page(p) & ~in_bar(p) & (rad(p, body) > DOT + HALO)
    behind = lambda p: free(p) & (rad(p, DISC) > B_BACK)
    # light
    blue = []
    for k, q in beam.items(): blue += flip(clip(landing(q) if 1 < k < EDGE else q, free), k)
    blue += clip(critical(), free)
    for k in range(CAUGHT):
        b = BC * k / CAUGHT
        q = photon(b) if k else np.array([[-1.0, HOLE[1]], [HOLE[0] - R_H, HOLE[1]]])
        q = densify(q, 0.02) if not k else q
        blue += flip([s for s in clip(q, behind) if length([s]) > 1.0], k)      # hidden behind the shadow disc
    blue.append(circle(DISC, B_BACK - 1e-6))
    # matter
    red = []
    for k, r in enumerate(orbits()):
        red += flip(clip(circle(HOLE, r, -np.arccos(BAR / r), leave(beam[EDGE], r)), lambda p: rad(p, body) > DOT + HALO), k)
    red += clip(circle(HOLE, R_ISCO, leave(beam[EDGE], R_ISCO), 1.5 * np.pi), free)
    red += clip(plunge(spot), free)
    # geometry
    black = rings(HOLE, R_H, 0.024, 39) + rings(DISC, R_H, 0.024, 39) + rings(DISC, BC, 2.16, 42) + rings(body, DOT, 0.03, 9)
    black += pillar(YM, 1) + pillar(STEP_TOP, -1) + bar(HOLE[0] + 0.15, 0, HOLE[0] + BAR, STEP_TOP - SEAM)
    y = np.linspace(STEP_TOP - SEAM - STEPS, 0, 4)
    for L, pen, yy in zip((R_H, R_PH, BC, R_ISCO), (black, blue, black, red), y): pen.extend(bar(HOLE[0] - round(2 * L, 1) / 2, yy, HOLE[0], yy + STEPS))
    return {"layers": [("light", BLUE, blue), ("matter", RED, red), ("geometry", BLACK, black)], "bounds": (0, 0, XM, YM)}
