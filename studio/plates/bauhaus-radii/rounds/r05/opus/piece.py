"""BAUHAUS RADII: 2, 3, 6 and 3 sqrt 3, round 5. One belt of light joins the shadow to the photon sphere;
one pulse of light passes over; one red lune of thrown matter rests on 6M. One scale, 10 mm = 1 M. Plan in NOTES.md."""
import numpy as np
from scipy.integrate import solve_ivp, quad, cumulative_trapezoid
from scipy.optimize import brentq
from lens import *
from forms import *

XM, YM = 26.7, 18.0                    # sheet, in M
HOLE = np.array([18.7, 8.0])
DISC = np.array([BC, 8.0])             # the shadow, whole; its left edge is the left margin
R_H, R_PH, R_ISCO = 2.0, 3.0, 6.0
BAR, GAP = 0.5, 3.12                   # half width of the mast (1 M wide); it opens just outside the photon sphere
STEP_TOP = HOLE[1] - R_ISCO
STEPS, SEAM = 0.35, 0.18

LUNE_DIR, LUNE_HALF, LUNE_TOP, LUNE_N = np.radians(-29), np.radians(57), 8.48, 38
DOT, HALO = 0.40, 0.09
R_PASS = 6.15                          # closest approach of the lowest ray: it clears the last stable orbit by 1.5 mm
B_GRAZE = R_PASS / np.sqrt(1 - 2 / R_PASS)
B_TOP, RAYS = 10.03, 14
PULSE, T_END = 0.5, 25.6               # length of the pulse, and how long after the first exposure the second is taken


def polar(r, a, c=HOLE): return c + np.asarray(r)[..., None] * np.column_stack([np.cos(a), np.sin(a)])
def rad(p, c=HOLE): return np.hypot(*(p - c).T)
def circle(c, r, a0=0.0, a1=2 * np.pi):
    a = np.linspace(a0, a1, max(int(abs(a1 - a0) * r * 25), 60)); return polar(np.full_like(a, r), a, c)
def in_bar(p): return (np.abs(p[:, 0] - HOLE[0]) < BAR) & (rad(p) > GAP)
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


# ---- light -------------------------------------------------------------------------------------------
class Ray:
    """Exact null geodesic from the far left, u'' = 3u^2 - u, with coordinate time dt = dphi / (b u^2 (1 - 2u)).
    Time is zero on the vertical line x = PULSE, where the pulse is flat."""

    def __init__(self, b):
        far = lambda t, y: y[0] - 1 / 60
        far.terminal, far.direction = True, -1
        s = solve_ivp(lambda t, y: [y[1], 3 * y[0] ** 2 - y[0]], (0, 14), [0, 1 / b], rtol=1e-11, atol=1e-13, dense_output=True, events=far)
        f = np.geomspace(0.12, s.t[-1], 9000); u = s.sol(f)[0]
        self.xy = polar(1 / u, np.pi - f)
        t = cumulative_trapezoid(1 / (b * u * u * (1 - 2 * u)), f, initial=0)
        self.t = t - np.interp(PULSE, self.xy[:4000, 0], t[:4000])

    def at(self, t): return np.column_stack([np.interp(t, self.t, self.xy[:, k]) for k in (0, 1)])


def deflection(b):
    """Total bending angle of a ray that escapes."""
    r0 = 2 * b / np.sqrt(3) * np.cos(np.arccos(-3 * np.sqrt(3) / b) / 3); u0 = 1 / r0
    f = lambda s: 2 * s / np.sqrt(abs(1 / b ** 2 - (u0 - s * s) ** 2 * (1 - 2 * (u0 - s * s)))) if s else 2 / np.sqrt(2 * u0 - 6 * u0 ** 2)
    return 2 * quad(f, 0, np.sqrt(u0), limit=200)[0] - np.pi


def beam():
    """Impact parameters from the grazing ray to B_TOP in equal steps of bending angle: the rays leave as an even fan."""
    a = np.linspace(deflection(B_GRAZE), deflection(B_TOP), RAYS)
    return [brentq(lambda b: deflection(b) - x, 6, 12) for x in a]


def pulse_after():
    """The pulse at its second exposure: loops nested in its outline (front, side ray, back, side ray)."""
    bs = np.linspace(B_GRAZE, B_TOP, 90); rays = [Ray(b) for b in bs]
    mid = np.vstack([r.at([T_END - PULSE / 2]) for r in rays]); s = np.r_[0, np.cumsum(np.hypot(*np.diff(mid, axis=0).T))]
    out = []
    for d in np.arange(5) * PULSE / 8:
        q = np.linspace(d, s[-1] - d, 140); times = (T_END - d, T_END - PULSE + d)
        F, K = (np.column_stack([np.interp(q, s, np.vstack([r.at([t]) for r in rays])[:, k]) for k in (0, 1)]) for t in times)
        out += [F, np.array([F[-1], K[-1]]), K[::-1], np.array([K[0], F[0]])] if d < PULSE / 2 - 1e-9 else [F]
    return out


def belt():
    """b = 3 sqrt 3, closed form, above and below: from the shadow's rim onto the photon sphere, which is drawn once."""
    t = np.r_[np.geomspace(0.05, 0.6, 800), np.linspace(0.6, 3 * np.pi, 4500)[1:]]
    r = 1 / (-1 / 6 + 0.5 * np.tanh((t + 2 * np.arctanh(1 / np.sqrt(3))) / 2) ** 2)
    q = polar(r, np.pi - t); q = q[(q[:, 0] >= DISC[0]) & (r > R_PH + 0.012)]
    q = clip(q, lambda p: rad(p, DISC) > BC)[0]
    a = np.arctan2(*(q[0] - DISC)[::-1])                  # where the ray leaves the rim; the rim carries on from there
    return circle(DISC, BC, a, 2 * np.pi - a), q, np.column_stack([q[:, 0], 2 * HOLE[1] - q[:, 1]])


# ---- the shadow --------------------------------------------------------------------------------------
def horizon_angle(b): return quad(lambda u: 1 / np.sqrt(1 / b ** 2 - u * u * (1 - 2 * u)), 0, 0.5, points=[1 / 3], limit=300)[0]


def shadow(step_deg, pitch):
    """The horizon as it is seen: its circles of latitude every step_deg, at the b whose ray lands there. They crowd
    toward the rim without end; once the next one is closer than pitch, the rest is an even solid out to the rim."""
    bs, k = [], 1
    while True:
        b = brentq(lambda x: horizon_angle(x) - np.radians(step_deg * k), 1e-4, BC - 1e-7)
        if bs and b - bs[-1] < pitch: break
        bs.append(b); k += 1
    edge = BC - 0.075; n = int(np.ceil((edge - bs[-1]) / pitch))
    return bs + list(np.linspace(bs[-1], edge, n + 1)[1:])


# ---- matter ------------------------------------------------------------------------------------------
def fall(L2, r_top, u_end):
    """Orbit through its highest point r_top with angular momentum^2 = L2: u'' = 1/L2 - u + 3u^2, down to u_end."""
    end = lambda t, y: y[0] - u_end
    end.terminal = True
    return solve_ivp(lambda t, y: [y[1], 1 / L2 - y[0] + 3 * y[0] ** 2], (0, 12), [1 / r_top, 0], rtol=1e-11, atol=1e-13, dense_output=True, events=end)


def lune():
    """Matter thrown up from 6M, each arch a little harder than the last: free orbits that rise and return to 6M.
    Reach grows as the square root of height, as for any thrown stone; L of each arch is solved for that reach.
    The body on the outermost arch falls on, to the horizon."""
    def spin(r_top, half):
        f = lambda L2: fall(L2, r_top, 1 / R_ISCO).t[-1] - half
        grid = np.geomspace(0.05, 40, 50); h = [f(g) for g in grid]
        i = next(j for j in range(49) if h[j] < 0 <= h[j + 1])
        return brentq(f, grid[i], grid[i + 1])
    arcs = []
    for k in range(1, LUNE_N + 1):
        r, half = R_ISCO + (LUNE_TOP - R_ISCO) * k / LUNE_N, LUNE_HALF * np.sqrt(k / LUNE_N)
        L2 = spin(r, half); s = fall(L2, r, 1 / R_ISCO); t = np.linspace(-half, half, 900)
        arcs.append(polar(1 / s.sol(np.abs(t))[0], LUNE_DIR + t))
        if k in (1, LUNE_N): print("arch", k, "L^2", round(L2, 3))
    s = fall(L2, LUNE_TOP, 1 / R_H); t = np.linspace(LUNE_HALF, s.t[-1], 2500)
    print("fall sweeps", round(np.degrees(t[-1] - t[0]), 1))
    return arcs, polar(1 / s.sol(t)[0], LUNE_DIR + t)


# ---- solids ------------------------------------------------------------------------------------------
def rings(c, radii): return [circle(c, r, 2.4 * k, 2.4 * k + 2 * np.pi) for k, r in enumerate(radii)]


def bar(x0, y0, x1, y1, n):
    """Closed rectangles nested inside the outline, down to a single spine line. One stroke per side keeps corners exact."""
    out, h = [], min(x1 - x0, y1 - y0) / 2
    for e in np.linspace(0, h, n)[:-1]:
        c = np.array([[x0 + e, y0 + e], [x1 - e, y0 + e], [x1 - e, y1 - e], [x0 + e, y1 - e], [x0 + e, y0 + e]])
        out += [c[i:i + 2] for i in range(4)]
    return out + [np.array([[x0 + h, y0 + h], [x1 - h, y1 - h]])]


def pillar(y_flat, sign, n=10):
    """Mast block: loops nested in its outline, down to its spine. One end is flat, the other an arc round the photon sphere."""
    out = []
    for d in np.linspace(0, BAR, n):
        w, y = BAR - d, y_flat - sign * d
        s = np.linspace(w, -w, 60); arc = np.column_stack([HOLE[0] + s, HOLE[1] + sign * np.sqrt((GAP + d) ** 2 - s * s)])
        out.append(np.array([[HOLE[0] + w, y], arc[0]]))
        if w > 1e-9: out += [arc, np.array([arc[-1], [HOLE[0] - w, y]]), np.array([[HOLE[0] - w, y], [HOLE[0] + w, y]])]
    return out


def piece():
    arcs, plunge = lune(); body = plunge[0]
    free = lambda p: ~in_bar(p) & (rad(p, body) > DOT + HALO)
    # light
    blue = bar(0, Ray(B_GRAZE).at([0])[0, 1], PULSE, Ray(B_TOP).at([0])[0, 1], 5)
    for k, b in enumerate(beam()[1:-1]):
        blue += flip(clip(Ray(b).at(np.linspace(0, T_END - PULSE, 2500)), free), k)
    for b in (B_GRAZE, B_TOP): blue += clip(Ray(b).at(np.linspace(0, T_END - PULSE, 2500)), free)
    blue += pulse_after()
    rim, up, down = belt()
    blue += clip(up, free) + [rim] + clip(down, free) + [circle(HOLE, R_PH)]
    # matter
    red = []
    for k, a in enumerate(arcs): red += flip(clip(a, free), k)
    red += clip(circle(HOLE, R_ISCO, 0.5 * np.pi, 2.5 * np.pi), free) + clip(plunge, free)
    # geometry
    black = rings(HOLE, np.linspace(R_H, 0.024, 43)) + rings(DISC, shadow(4.0, 0.066)) + rings(body, np.linspace(DOT, 0.03, 8))
    black += pillar(YM, 1) + pillar(STEP_TOP, -1)
    for L, pen, y in zip((R_H, R_PH, BC, R_ISCO), (black, blue, black, red), np.linspace(STEP_TOP - SEAM - STEPS, 0, 4)):
        pen.extend(bar(HOLE[0] - L, y, HOLE[0], y + STEPS, 4))
    return {"layers": [("light", BLUE, blue), ("matter", RED, red), ("geometry", BLACK, black)], "bounds": (0, 0, XM, YM)}
