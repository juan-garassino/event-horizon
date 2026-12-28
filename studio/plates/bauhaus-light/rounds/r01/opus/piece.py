"""BAUHAUS LIGHT: one even beam, one shutter, one hole. M = 1, 8 mm per M, hole at the origin."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.spatial import cKDTree
from lens import *
from forms import *

BC = 3 * np.sqrt(3)
MM = 1 / 8.0                                   # one paper millimetre in units of M
X0, X1 = -20.0, 13.375                         # 267 mm
Y0 = -2 * BC - 2; Y1 = Y0 + 22.5               # 180 mm; the 2M half disc rests on the bottom edge
FILL = 0.55 * MM
N = 14                                         # beam pitch = BC / N, so ray N is the critical ray
BAR = (-15.0, -13.0)                           # shutter
HALF = 2 * FILL + 0.15 * MM                    # half width of the critical band (five strokes)
DOT_A, DOT_R = np.radians(-38.0), 1.0         # body on the 6M orbit


# ---------------------------------------------------------------- physics
def ray(b, turns=2.5):
    """Null geodesic u'' + u = 3u^2 arriving from infinity on the left: u(0) = 0, u'(0) = 1/|b|."""
    s, b = np.sign(b), abs(b)
    out, fall = (lambda p, y: y[0] - 1e-9), (lambda p, y: y[0] - 0.5)
    out.terminal = fall.terminal = True; out.direction = -1
    sol = solve_ivp(lambda p, y: [y[1], 3 * y[0] ** 2 - y[0]], (0, 2 * np.pi * turns), [0, 1 / b],
                    method="DOP853", rtol=1e-11, atol=1e-13, events=[out, fall], dense_output=True)
    end = sol.t[-1]
    head = b / np.linspace(60, 8, 200)         # small angles: equal steps along the incoming line
    head = head[head < 0.5 * end]
    p = np.r_[head, np.linspace(head[-1], end - (0.02 if len(sol.t_events[0]) else 0), 2500)[1:]]
    u = np.maximum(sol.sol(p)[0], 1e-6)
    return np.column_stack([-np.cos(p) / u, s * np.sin(p) / u])


def critical(end):
    """Closed form of the b = 3 sqrt 3 ray: u = -1/6 + tanh^2(phi/2 + phi0)/2, tanh^2 phi0 = 1/3."""
    p = np.r_[BC / np.linspace(60, 8, 1500), np.linspace(BC / 8, end, 6000)[1:]]
    r = 1 / (-1 / 6 + 0.5 * np.tanh(p / 2 + np.arctanh(1 / np.sqrt(3))) ** 2)
    return np.column_stack([-np.cos(p) * r, np.sin(p) * r])


# ---------------------------------------------------------------- exact masks: f > 0 outside
def disc(cx, cy, r): return lambda q: np.hypot(q[:, 0] - cx, q[:, 1] - cy) - r
def rect(x0, y0, x1, y1):
    return lambda q: np.max([x0 - q[:, 0], q[:, 0] - x1, y0 - q[:, 1], q[:, 1] - y1], axis=0)


def clip(strokes, *masks):
    """Keep what is outside every mask; each cut point is bisected onto the mask's edge."""
    for f in masks:
        res = []
        for q in strokes:
            q = densify(q, 0.05); v = f(q); cur = []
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


def solid(cx, cy, r, a0=0.0, a1=360.0):
    """Solid disc or sector: concentric strokes at the fill pitch, the outermost exactly at r."""
    rs = np.linspace(r, 0, int(round(r / FILL)), endpoint=False)
    return [arc(cx, cy, q, a0, a1)[:: 1 if i % 2 else -1] for i, q in enumerate(rs)]


def bar(x0, y0, x1, y1):
    xs = np.linspace(x0, x1, int(round((x1 - x0) / FILL)) + 1)
    return [np.array([[x, y0], [x, y1]][:: 1 if i % 2 else -1]) for i, x in enumerate(xs)]


def piece():
    # the critical band: five strokes, parallel, wound once onto r = 3M
    mid = critical(3 * np.pi)
    t = np.gradient(mid, axis=0); t /= np.hypot(*t.T)[:, None]
    nrm = np.column_stack([-t[:, 1], t[:, 0]])
    band = [mid + nrm * k * FILL for k in (-2, -1, 0, 1, 2)]
    tree = cKDTree(densify(mid, 0.01))
    ring = 3 + 2 * FILL                        # outer edge of the 3M ring; the band runs into it and stops there
    band = clip(band, disc(0, 0, ring + 0.8 * FILL)) + [arc(0, 0, 3 + k * FILL) for k in (-2, -1, 0, 1, 2)]
    under = lambda q: tree.query(q)[0] - HALF - 0.45 * MM

    shut = (BAR[0], Y0, BAR[1], -BC)    # its top edge is the capture limit b = -3 sqrt 3 M
    dot = 6 * np.array([np.cos(DOT_A), np.sin(DOT_A)])
    masks = [rect(*shut), disc(*dot, DOT_R + 0.06)]
    beam = lambda q: np.where((q[:, 0] > BAR[0]) & (q[:, 1] < 0), -1, 1)

    pitch = BC / N
    red = [ray(k * pitch) for k in range(-N + 1, N) if k] + [np.array([[-60, 0], [-2, 0.0]])]
    red = clip(red, disc(0, 0, ring + 0.45 * MM), under)
    blue = clip([ray(k * pitch) for k in range(N + 1, 48)], *masks)
    for k in range(-34, -N + 1):               # the part of the same beam that the shutter stops
        q = ray(k * pitch) if k < -N else critical(1.0) * [1, -1]
        blue += [np.vstack([p, ]) for p in clip([q[q[:, 0] < -10]], lambda p: BAR[0] - p[:, 0])]

    black = solid(0, 0, 2.0) + band + bar(*shut) + solid(*dot, DOT_R)
    qx, qy = BAR[1], -2 * BC                   # so the 3 sqrt 3 M arc tops out level with the shutter
    black += solid(qx, qy, 2.0, -90, 90) + [arc(qx, qy, 3.0, 0, 90), arc(qx, qy, BC, 0, 90)]
    black += clip([arc(0, 0, 6.0)], disc(*dot, DOT_R), under)
    black.append(np.array([[qx + 2, qy], [qx + BC, qy]]))
    e = 1e-3; frame = lambda q: -rect(X0 + e, Y0 + e, X1 - e, Y1 - e)(q)
    red, blue, black = (clip(s, frame) for s in (red, blue, black))
    return {"layers": [("falls in", RED, red), ("gets away", BLUE, blue), ("exact geometry", BLACK, black)],
            "bounds": (X0, Y0, X1, Y1)}
