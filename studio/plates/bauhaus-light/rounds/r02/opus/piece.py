"""BAUHAUS LIGHT r02: one finite beam, one open bar in front of it, one hole. M = 1, 10 mm per M, hole at the origin."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.spatial import cKDTree
from lens import *
from forms import *

BC = 3 * np.sqrt(3)
MM = 0.1                                       # one paper millimetre in units of M
Y0 = -BC - 4.0; Y1 = Y0 + 18.0                 # 180 mm
X0, X1 = -16.0, 10.7                           # 267 mm
FILL = 0.55 * MM                               # solids
OPEN = 1.10 * MM                               # the bar: half the tone of the hole
N, TOP = 16, 24                                # beam pitch = BC / N; outermost ray b = TOP / N * BC
BAR = (-9.5, -7.5)                             # 2M wide
P = (BAR[1], -BC - 2.0)                        # pivot of the quarter discs, 2M under the capture limit
K = 0.60 * MM                                  # strand pitch of the critical band
KS = (-2, -1, 0, 1, 2)
DOT_A, DOT_R = np.radians(-38.0), 1.0        # body on the 6M orbit
PHOTON_R = 0.50                                # photon on the 3M orbit; covers the joint of the winding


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


def piece():
    meet, mid, band = critical_band()
    tree = cKDTree(densify(mid, 0.01))
    under = lambda q: tree.query(q)[0] - 2 * K
    bar = rect(BAR[0], Y0 - 1, BAR[1], Y1 + 1)
    dot = 6 * np.array([np.cos(DOT_A), np.sin(DOT_A)])
    ph = 3 * np.array([-np.cos(meet), np.sin(meet)]); photon = disc(*ph, PHOTON_R)
    masks = [bar, disc(*dot, DOT_R)]
    pitch = BC / N

    red = clip([ray(k * pitch) for k in range(-N + 1, N) if k] + [np.array([[-60, 0], [-2, 0.0]])], bar, photon)
    blue = clip([ray(k * pitch) for k in range(N + 1, TOP + 1)], *masks)

    xs = np.linspace(*BAR, int(round((BAR[1] - BAR[0]) / OPEN)) + 1)
    column = [np.array([[x, P[1]], [x, Y1]][:: 1 if i % 2 else -1]) for i, x in enumerate(xs)]
    black = solid(0, 0, 2.0) + clip(band, bar, photon) + solid(*ph, PHOTON_R) + column
    black += quarter(*P, 2.0, 0) + quarter(*P, 2.0, 180)
    black += [arc(*P, 3.0, 0, 90), np.array([[P[0] + 2, P[1]], [P[0] + 3, P[1]]])]
    black += solid(*dot, DOT_R) + clip([arc(0, 0, 6.0)], masks[1], under)
    e = 1e-3; frame = lambda q: -rect(X0 + e, Y0 + e, X1 - e, Y1 - e)(q)
    red, blue, black = (clip(s, frame) for s in (red, blue, black))
    return {"layers": [("falls in", RED, red), ("gets away", BLUE, blue), ("exact geometry", BLACK, black)],
            "bounds": (X0, Y0, X1, Y1)}
