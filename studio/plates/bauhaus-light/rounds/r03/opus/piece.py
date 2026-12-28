"""BAUHAUS LIGHT r03: a solid slab of light, a black screen with openings, one hole, one blue blade that ends on
its own wavefront. M = 1, 10 mm per M, hole at the origin. Canon: BAUHAUS."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.spatial import cKDTree
from lens import *
from forms import *

BC = 3 * np.sqrt(3)
MM = 0.1                                       # one paper millimetre in units of M
X0, X1 = -16.2, 10.5                           # 267 mm; the hole stands at 0.607 of the width
Y0 = -BC - 4.0; Y1 = Y0 + 18.0                 # 180 mm
FILL = 0.55 * MM                               # solids: the hole, the bodies, the quarter disc
OPEN = 2.0 / 18                                # 1.11 mm: the screen, one line per arc of its foot
N = 48; PITCH = BC / N                         # incoming light: one ray every 1.08 mm, everywhere the same
RED_K = range(-42, 43, 6)                      # rays let through the red slits: every BC / 8
BLUE_K = range(50, 77)                         # rays let through the blue window: all of them
BAR = (-9.5, -7.5)                             # 2M wide
P = (BAR[1], -BC - 2.0)                        # pivot of the quarter discs, 2M under the capture limit
SLIT = 0.75 * MM                               # half height of a red slit
K = 0.60 * MM                                  # strand pitch of the critical band
KS = (-2, -1, 0, 1, 2)
BODY_A, BODY_R = np.radians(-13.0), 1.0        # body on the 6M orbit, in the blue light
PHOTON_R = 0.50
FAR = -300.0                                   # the plane where all rays start together
T_END = 323.2                                  # coordinate time of the drawn wavefront since that plane


# ---------------------------------------------------------------- physics
def ray(b, turns=2.5):
    """Null geodesic u'' + u = 3u^2 from infinity on the left: u(0) = 0, u'(0) = 1/|b|; stops at u = 1/2 (r = 2M)."""
    s, b = np.sign(b), abs(b)
    out, fall = (lambda p, y: y[0] - 1e-9), (lambda p, y: y[0] - 0.5)
    out.terminal = fall.terminal = True; out.direction = -1
    sol = solve_ivp(lambda p, y: [y[1], 3 * y[0] ** 2 - y[0]], (0, 2 * np.pi * turns), [0, 1 / b],
                    method="DOP853", rtol=1e-11, atol=1e-13, events=[out, fall], dense_output=True)
    end = sol.t[-1]
    head = b / np.linspace(60, 8, 200)
    head = head[head < 0.5 * end]
    p = np.r_[head, np.linspace(head[-1], end - (0.02 if len(sol.t_events[0]) else 0), 2500)[1:]]
    u = np.maximum(sol.sol(p)[0], 1e-6)
    return np.column_stack([-np.cos(p) / u, s * np.sin(p) / u])


def escape(b, T=T_END):
    """An escaping ray from the plane x = FAR, cut where coordinate time reaches T: dt/dphi = r^2 / (b (1 - 2/r))."""
    out = lambda p, y: y[0] - 1e-9
    out.terminal = True; out.direction = -1
    f = lambda p, y: [y[1], 3 * y[0] ** 2 - y[0], 1 / (b * y[0] ** 2 * (1 - 2 * y[0]))]
    u0 = brentq(lambda p: -np.cos(p) * b / np.sin(p) - FAR, 1e-4, 1.0)      # flat start, 300M away
    y0 = [np.sin(u0) / b, np.cos(u0) / b, 0.0]
    hit = lambda p, y: y[2] - T
    hit.terminal = True
    sol = solve_ivp(f, (u0, 7), y0, method="DOP853", rtol=1e-11, atol=1e-13, events=[out, hit], dense_output=True)
    p = np.r_[b / np.linspace(60, 8, 200), np.linspace(b / 8, sol.t[-1], 2500)[1:]]
    u = sol.sol(p)[0]
    return np.column_stack([-np.cos(p) / u, np.sin(p) / u])


def r_crit(p):
    """Closed form of the b = 3 sqrt 3 ray: u = -1/6 + tanh^2(phi/2 + phi0)/2, tanh^2 phi0 = 1/3."""
    return 1 / (-1 / 6 + 0.5 * np.tanh(p / 2 + np.arctanh(1 / np.sqrt(3))) ** 2)


def critical_band():
    """Five parallel strokes, one continuous winding. The second turn lies inside the first; all strands
    end together on the one radius where the band's inner turn has closed up to exactly one strand pitch."""
    meet = brentq(lambda p: (r_crit(p) - 2 * K) - (r_crit(p + 2 * np.pi) + 2 * K) - K, 1.5, 4.0)
    p = np.r_[BC / np.linspace(60, 8, 1500), np.linspace(BC / 8, 2 * np.pi + meet, 8000)[1:]]
    r = r_crit(p); mid = np.column_stack([-np.cos(p) * r, np.sin(p) * r])
    t = np.gradient(mid, axis=0); t /= np.hypot(*t.T)[:, None]
    nrm = np.column_stack([-t[:, 1], t[:, 0]])
    return meet, mid, [mid + nrm * k * K for k in KS]


# ---------------------------------------------------------------- exact masks: f > 0 outside
def disc(cx, cy, r): return lambda q: np.hypot(q[:, 0] - cx, q[:, 1] - cy) - r
def rect(x0, y0, x1, y1):
    return lambda q: np.max([x0 - q[:, 0], q[:, 0] - x1, y0 - q[:, 1], q[:, 1] - y1], axis=0)


def clip(strokes, *masks):
    """Keep what is outside every mask; each cut point is bisected onto the mask's edge."""
    for f in masks:
        res = []
        for q in strokes:
            q = densify(q, 0.04); v = f(q); cur = []
            for i in range(len(q)):
                if i and (v[i] > 0) != (v[i - 1] > 0):
                    a, c = (q[i - 1], q[i]) if v[i - 1] > 0 else (q[i], q[i - 1])
                    for _ in range(30):
                        m = (a + c) / 2
                        if f(m[None])[0] > 0: a = m
                        else: c = m
                    cur.append(a)
                    if v[i] <= 0: res.append(np.array(cur)); cur = []
                if v[i] > 0: cur.append(q[i])
            if len(cur) > 1: res.append(np.array(cur))
        strokes = [q for q in res if len(q) > 1]
    return strokes


# ---------------------------------------------------------------- furniture
def arc(cx, cy, r, a0=0.0, a1=360.0):
    t = np.radians(np.linspace(a0, a1, max(int(abs(a1 - a0) * 2), 24)))
    return np.column_stack([cx + r * np.cos(t), cy + r * np.sin(t)])


def solid(cx, cy, r):
    """Solid disc: concentric circles at the fill pitch, the outermost exactly at r."""
    rs = np.linspace(r, 0, int(round(r / FILL)), endpoint=False)
    return [arc(cx, cy, q)[:: 1 if i % 2 else -1] for i, q in enumerate(rs)]


def quarter(cx, cy, r, a0):
    rs = np.linspace(r, 0, int(round(r / FILL)), endpoint=False)
    return [arc(cx, cy, q, a0, a0 + 90)[:: 1 if i % 2 else -1] for i, q in enumerate(rs)]


def screen(slits):
    """The bar: 19 verticals, each flowing into its own arc of the foot, open where light is let through.
    slits: (lower curve, upper curve) pairs, y as functions of x; every line stops exactly on them."""
    res = []
    for i, x in enumerate(np.linspace(*BAR, 19)):
        r = BAR[1] - x
        foot = arc(*P, r, 270, 180) if r > 1e-9 else np.empty((0, 2))
        cuts = sorted((lo(x), hi(x)) for lo, hi in slits)
        edges = [P[1]] + [y for c in cuts for y in c] + [Y1]
        segs = [np.array([[x, a], [x, b]]) for a, b in zip(edges[::2], edges[1::2])]
        segs[0] = np.vstack([foot, segs[0]])
        res += segs if i % 2 == 0 else [q[::-1] for q in segs[::-1]]
    return res


def y_of(q):
    """A ray as y(x) inside the screen."""
    q = densify(q, 0.05)
    m = (q[:, 0] > BAR[0] - 1) & (q[:, 0] < BAR[1] + 1)
    return lambda x: np.interp(x, q[m, 0], q[m, 1])


def piece():
    meet, mid, band = critical_band()
    tree = cKDTree(densify(mid, 0.01))
    under = lambda q: tree.query(q)[0] - 2 * K - 0.3 * MM
    joint = 0.5 * (r_crit(meet) + r_crit(meet + 2 * np.pi))          # middle of the ten strands
    ph = joint * np.array([-np.cos(meet), np.sin(meet)]); photon = disc(*ph, PHOTON_R)
    body = 6 * np.array([np.cos(BODY_A), np.sin(BODY_A)]); on_body = disc(*body, BODY_R)

    # incoming light: the whole lattice, stopped by the screen's left edge unless an opening lets it through
    left = lambda q: np.max([X0 - q[:, 0], q[:, 0] - BAR[0]], axis=0) * -1
    axis = np.array([[-60, 0], [-2, 0.0]])
    rays = {k: ray(k * PITCH) if k else axis for k in range(-N + 1, N - 1)}
    red = clip([q for k, q in rays.items() if k not in RED_K], left)
    red += clip([rays[k] for k in RED_K], under, photon)
    beam = {k: escape(k * PITCH) for k in range(N + 2, 82)}
    blue = clip([q for k, q in beam.items() if k not in BLUE_K], left)
    lit = []
    for k in BLUE_K:                                                  # both bodies are opaque: no light behind them
        q = clip([beam[k]], on_body, photon)
        blue.append(q[0]); lit.append(len(q) == 1)
    front = np.array([escape(b)[-1] for b in np.linspace(BLUE_K[0], BLUE_K[-1], 10 * (len(BLUE_K) - 1) + 1) * PITCH])
    for a, b in runs(np.array(lit)):
        blue.append(front[a * 10:(b - 1) * 10 + 1])

    ys = {k: y_of(rays[k]) for k in RED_K}; yb = y_of(mid)
    slits = [((lambda x, f=f: f(x) - SLIT), (lambda x, f=f: f(x) + SLIT)) for f in ys.values()]
    slits += [(lambda x: yb(x) - 2 * K - 0.09, y_of(escape((BLUE_K[-1] + 1) * PITCH)))]

    # the last opening reaches from the critical band to the top of the blue window
    black = solid(0, 0, 2.0) + clip(band, photon) + solid(*ph, PHOTON_R) + screen(slits)
    black += quarter(*P, 2.0, 0)
    black += [arc(*P, 3.0, 0, 90), np.array([[P[0] + 2, P[1]], [P[0] + 3, P[1]]])]
    black += solid(*body, BODY_R) + clip([arc(0, 0, 6.0)], on_body, under)
    frame = lambda q: -rect(X0, Y0 - 1e-3, X1, Y1 + 1e-3)(q)
    red, blue, black = (clip(s, frame) for s in (red, blue, black))
    e = 0.005                                                          # 0.05 mm of air keeps edge strokes whole
    return {"layers": [("falls in", RED, red), ("gets away", BLUE, blue), ("exact geometry", BLACK, black)],
            "bounds": (X0 - e * 1.483, Y0 - e, X1 + e * 1.483, Y1 + e)}
