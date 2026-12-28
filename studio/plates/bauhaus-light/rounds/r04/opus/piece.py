"""BAUHAUS LIGHT r04: one uninterrupted slab of light through one window; the hole takes the red all the way round its
rim, exactly once; the blue is thrown onto a round screen, solid black where it lands, solid blue where it
would have landed without the hole. M = 1, 10 mm per M."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.spatial import cKDTree
from lens import *
from forms import *

BC = 3 * np.sqrt(3)
MM = 0.1                                       # one paper millimetre in units of M
X0, X1, Y0, Y1 = -17.7, 9.0, -9.0, 9.0         # hole at 0.663 of the width, on the middle of the height
FILL = 0.55 * MM                               # the hole
OPEN = 1.0 / 12                                # 0.83 mm: both screens, lighter than the hole
N = 48; PITCH = BC / N                         # incoming light: one ray every 1.08 mm, everywhere the same
RED_K = range(-28, 47)                         # -28 and 46 land 4 degrees apart: the rim is lit once all round
BLUE_K = range(50, 73)                         # escaping rays through the window
BAR = (-10.0, -8.0)                            # 2M wide; its right edge is tangent to the round screen's circle
P = (-8.0, -7.0)                               # centre of the rounded foot
SKY, THICK = 8.0, 1.0                          # round screen: inner radius (4 x 2M) and thickness
K = 0.60 * MM                                  # strand pitch of the critical band
KS = (-2, -1, 0, 1, 2)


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
    return [arc(cx, cy, q, 137.5 * i, 137.5 * i + 360) for i, q in enumerate(rs)]


def closed(*parts):
    """One nested loop, returned as its sides, so that every corner is drawn exactly."""
    q = np.vstack(parts); q = np.vstack([q, q[:1]])
    d = np.diff(q, axis=0); q = q[np.r_[True, np.hypot(*d.T) > 1e-9]]; a = np.unwrap(np.arctan2(*np.diff(q, axis=0).T[::-1]))
    cut = np.r_[0, 1 + np.flatnonzero(np.abs(np.diff(a)) > 0.35), len(q) - 1]
    return [q[i:j + 1] for i, j in zip(cut[:-1], cut[1:])]


def sector(a0, a1):
    """Round screen: its outline and exact inward offsets of it, down to the middle line."""
    out = []
    for i in range(6):
        d = i * OPEN; ri, ro = SKY + d, SKY + THICK - d
        ti, to = np.degrees(np.arcsin(d / ri)), np.degrees(np.arcsin(d / ro))
        out.extend(closed(arc(0, 0, ri, a0 + ti, a1 - ti), arc(0, 0, ro, a1 - to, a0 + to)))
    d = THICK / 2; t = np.degrees(np.arcsin(d / (SKY + d)))
    return out + [arc(0, 0, SKY + d, a0 + t, a1 - t)]


def foot(top):
    """Lower half of the window screen: exact inward offsets of a bar whose one bottom corner is a 2M quarter circle."""
    out = []
    for i in range(12):
        d = i * OPEN; r = 2.0 - d
        a = np.degrees(np.arccos(-d / r))
        xs = np.linspace(BAR[0] + d, BAR[1] - d, 12)
        out.extend(closed(np.column_stack([xs, top(xs) - d]), arc(*P, r, 360 - a, 180)))
    return out


def head(low):
    """Upper half of the window screen, same rule."""
    out = []
    for i in range(12):
        d = i * OPEN; xs = np.linspace(BAR[0] + d, BAR[1] - d, 12); ys = low(xs) + d
        if Y1 - d - ys.max() < 0.6 * OPEN: break
        out.extend(closed(np.column_stack([xs, ys]), [[xs[-1], Y1 - d], [xs[0], Y1 - d]]))
    return out


def ribbon(mid, nrm):
    """The critical band as a ribbon: nested hairpins round its inner end, so no strand has a loose end."""
    out = []
    t = np.array([nrm[-1, 1], -nrm[-1, 0]])
    for k in (2, 1):
        a = np.linspace(np.pi / 2, -np.pi / 2, 24)[1:-1]
        cap = mid[-1] + k * K * (np.outer(np.sin(a), nrm[-1]) + np.outer(np.cos(a), t))
        out.append(np.vstack([mid + nrm * k * K, cap, (mid - nrm * k * K)[::-1]]))
    return out + [mid]


def landing(q):
    """Cut an escaping ray exactly on the round screen; returns the ray and its landing angle in degrees."""
    r = np.hypot(*q.T); i = np.argmin(r); j = i + np.argmax(r[i:] > SKY)
    f = (SKY - r[j - 1]) / (r[j] - r[j - 1]); e = q[j - 1] + f * (q[j] - q[j - 1])
    return np.vstack([q[:j], e]), np.degrees(np.arctan2(e[1], e[0]))


def piece():
    meet, mid, _ = critical_band()
    t = np.gradient(mid, axis=0); t /= np.hypot(*t.T)[:, None]
    nrm = np.column_stack([-t[:, 1], t[:, 0]])
    tree = cKDTree(densify(mid, 0.01))
    under = lambda q: tree.query(q)[0] - 2 * K - 0.3 * MM
    frame = lambda q: -rect(X0, Y0 - 1e-3, X1 + 1e-3, Y1 + 1e-3)(q)
    left = lambda q: np.minimum(q[:, 0] - X0, BAR[0] - q[:, 0])

    axis = np.array([[-60, 0], [-2, 0.0]])
    rays = {k: ray(k * PITCH) if k else axis for k in range(-N + 1, 83)}
    red = clip([rays[k] for k in RED_K], under)
    red += clip([rays[k] for k in range(-N + 1, RED_K[0])], left)
    lands = [landing(rays[k]) for k in BLUE_K]
    blue = [q for q, _ in lands] + clip([rays[k] for k in range(BLUE_K[-1] + 1, 83)], left)
    a0, a1 = lands[0][1], lands[-1][1]                               # the first and the last ray end the round screen

    lo = rays[RED_K[0]]; hi = rays[BLUE_K[-1]]
    def y_at(q, x):
        m = q[:, 0] < -6
        return np.interp(x, q[m, 0], q[m, 1])
    # where the same rays would have landed without the hole: straight on at y = b, so sin(angle) = b / SKY
    s0, s1 = np.degrees(np.arcsin(np.array([BLUE_K[0], BLUE_K[-1]]) * PITCH / SKY))
    blue += sector(s0, s1)

    black = solid(0, 0, 2.0) + ribbon(mid, nrm) + sector(a0, a1)
    black += foot(lambda x: y_at(lo, x) - PITCH / 2) + head(lambda x: y_at(hi, x) + PITCH / 2)
    black += [arc(0, 0, SKY, a1, s0)] + clip([arc(0, 0, SKY, s1, a0 + 360)], under)
    print("lands", round(a0, 1), round(a1, 1), "straight", round(s0, 1), round(s1, 1))
    red, blue, black = (clip(s, frame) for s in (red, blue, black))
    e = 0.005                                                          # 0.05 mm of air keeps edge strokes whole
    return {"layers": [("falls in", RED, red), ("gets away", BLUE, blue), ("screens, hole, critical ray", BLACK, black)],
            "bounds": (X0 - e * 1.483, Y0 - e, X1 + e * 1.483, Y1 + e)}
