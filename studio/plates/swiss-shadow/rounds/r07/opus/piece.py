"""3 ROOT 3, round 7 - Swiss plate, built on rounds 5 and 6. World unit = 1 mm on a 267 x 180 frame.

Thirty-three lines of sight cross in one point. On the right they bend and fall into the horizon (2M); on the left the same
lines, not bent, run on straight and land on what is seen: a black disc of radius 3 sqrt 3 M. The outermost is the
critical one, b = 3 sqrt 3 M: it bounds both cones and winds onto the photon sphere (3M), the heavy red circle."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from lens import *
from forms import *

W0, H0 = 267.0, 180.0
M = 12.0                                    # 1 M in mm, one scale for both bodies
RS = BC * M                                 # the shadow, 62.4 mm
CORE = 0.475                                # the horizon's pitch: the tightest texture on the sheet
N = 16                                      # line k of -N..N; k = +-N is the critical one
SPREAD = .24                                # slices of the view widen a little toward the critical line
A = np.array([RS + .1] * 2)                 # shadow tangent to the left and foot margins


def sinpsi(b, r0):
    """Sine of the angle between a light path of impact parameter b and the axis at radius r0, on the (r, phi) plane."""
    u = 1 / r0
    return u / np.sqrt(1 / b**2 + 2 * u**3)


def crit_r(t, r0):
    """b = 3 sqrt 3 M in closed form, starting at r0: u = -1/6 + 1/2 tanh^2(phi/2 + phi0). Settles on r = 3M."""
    return 1 / (-1 / 6 + .5 * np.tanh(t / 2 + np.arctanh(np.sqrt(2 * (1 / r0 + 1 / 6))))**2)


class Place:
    """The axis from the shadow's centre A to the hole's centre H, and the eye P on it, placed so that the disc of
    radius 3 sqrt 3 M exactly fills the cone of captured lines."""

    def __init__(s, H):
        s.H = H; ax = H - A; D = np.hypot(*ax); s.e1 = ax / D; s.e2 = np.array([-s.e1[1], s.e1[0]])
        s.r0 = brentq(lambda r: r + BC / sinpsi(BC, r) - D / M, 5.3, 60)
        s.P = H - s.r0 * M * s.e1; s.da = D - s.r0 * M

    def frame(s, c, x, y): return c + np.outer(x, s.e1) + np.outer(y, s.e2)
    def polar(s, phi, r, side): return s.frame(s.H, -M * r * np.cos(phi), side * M * r * np.sin(phi))
    def critical(s, side, end):
        t = np.linspace(0, end, 2000); return s.polar(t, crit_r(t, s.r0), side)


def place():
    """Move the hole until its critical line touches the top and right margins."""
    H = np.array([225.0, 138.0])
    for _ in range(60):
        g = Place(H); q = np.vstack([g.critical(1, np.pi), g.critical(-1, np.pi)])
        H = H + .7 * (np.array([W0, H0]) - .1 - q.max(0))
    return Place(H)


G = place()
EDGE = M * (crit_r(np.pi, G.r0) - 3)        # behind the hole the two critical lines meet, this far outside r = 3M
BAND = EDGE * np.array([0, .5, 1])           # the photon circle: inner line exactly r = 3M, outer line through that meeting


def captured(b, side):
    """u'' = -u + 3u^2 from the eye down to the horizon u = 1/2."""
    hit = lambda t, y: y[0] - .5
    hit.terminal = True
    u = 1 / G.r0
    s = solve_ivp(lambda t, y: [y[1], -y[0] + 3 * y[0]**2], (0, 30), [u, np.sqrt(1 / b**2 - u * u + 2 * u**3)],
                  events=hit, rtol=1e-10, atol=1e-12, dense_output=True)
    t = np.linspace(0, s.t_events[0][0], 1200)
    return G.polar(t, 1 / s.sol(t)[0], side)


def ring(c, r, k):
    a = 2.39996 * k + np.linspace(0, 2 * np.pi, max(24, int(r * 14)))
    return c + r * np.column_stack([np.cos(a), np.sin(a)])


def solid(c, r, pitch):
    n = round(r / pitch); return [ring(c, r * k / n, k) for k in range(n, 0, -1)]


def shadow_rings():
    """The shadow's tone: whole circles whose pitch narrows smoothly from the centre to the edge at 3 sqrt 3 M."""
    pitch = lambda r: .80 - .21 * (r / RS)**2
    r = [.5]
    while r[-1] < RS: r.append(r[-1] + pitch(r[-1]))
    r = np.array(r); q = np.arange(len(r)) * np.interp(RS, r, np.arange(len(r))) / (len(r) - 1)
    return np.interp(q, np.arange(len(r)), r)


HALF = np.arcsin(sinpsi(BC, G.r0))


def psi(k):
    """Angle between line of sight k and the axis, at P."""
    q = abs(k) / N; return np.sign(k) * HALF * ((1 - SPREAD) * q + SPREAD * q * q)


def stop(k):
    """Distance from P at which line k ends, unbent, for want of room; 0 = it runs through P. Every fourth line runs
    through, the critical ones among them. The others stop in four steps, never two neighbours at the same distance."""
    a = abs(k); return 0.0 if a % 4 == 0 else {1: 15.0, 3: 11.5, 2: 7.5, 6: 5.8}[a % 8 if a % 2 == 0 else a % 4]


def beyond(p, d):
    """Path p from distance d outward (p starts at P)."""
    r = np.hypot(*(p - G.P).T); i = int(np.argmax(r > d)); f = (d - r[i - 1]) / (r[i] - r[i - 1])
    return np.vstack([p[i - 1] + f * (p[i] - p[i - 1]), p[i:]])


def to_image(k):
    """Line k carried on straight through P until it lands on the edge of the image disc."""
    a = abs(psi(k)); d = G.da; s = d * np.cos(a) - np.sqrt(max(RS**2 - (d * np.sin(a))**2, 0))
    u = -np.cos(a) * G.e1 - np.sign(k) * np.sin(a) * G.e2
    return G.P + np.outer(np.linspace(0, s, 200), u)


def to_hole(k):
    """Line k from P down to the horizon; k = +-N is critical and winds onto the photon sphere."""
    if k == 0: return G.P + np.outer(np.linspace(0, 1, 400), G.H - 2 * M * G.e1 - G.P)
    if abs(k) == N: return G.critical(np.sign(k), np.pi)   # ends on the photon circle's outer line, where the two meet
    return captured(1 / np.sqrt((1 / G.r0 / np.sin(abs(psi(k))))**2 - 2 / G.r0**3), np.sign(k))


def sight(k):
    """One line of sight, from the image through P to the hole."""
    l, r = to_image(k), to_hole(k); d = stop(k)
    return [np.vstack([l[::-1], r[1:]])] if d == 0 else [beyond(l, d)[::-1], beyond(r, d)]


def three(x, y, R, d):
    """A 3 built like the plate, from concentric arcs. (x, y) = foot of the axis, R = middle radius, d = offsets."""
    out = []; w = d.max(); lo = y + R + w; hi = lo + 2 * R; mid = lo + R; beg = np.radians(158); stub = 0.45 * R; tips = []
    for k in d:
        r = R + k; a = np.linspace(beg, -np.arcsin(min(R / r, 1.0)), 120)
        up = np.column_stack([x + r * np.cos(a), hi + r * np.sin(a)]); tips.append(up[0])
        if k < 1e-6: up = np.vstack([up, [x - stub, up[-1, 1]]])
        dn = np.column_stack([up[:, 0], 2 * mid - up[:, 1]])[::-1]
        if abs(k) <= 1e-6: out += [up, dn[1:]]
        else: out += [up, dn]
    tips = np.array(tips)                   # the strokes' own ends, drawn
    return out + [tips, np.column_stack([tips[:, 0], 2 * mid - tips[:, 1]]), np.array([[x - stub, mid - w], [x - stub, mid + w]])]


def bent(points, d):
    """A thick stroke along a polyline: lines beside its centre line, mitred corners, square drawn ends like the 3s."""
    p = np.asarray(points, float); t = np.diff(p, axis=0); t /= np.hypot(*t.T)[:, None]
    n = np.column_stack([-t[:, 1], t[:, 0]]); m = [n[0]]
    for a, b in zip(n[:-1], n[1:]): m.append((a + b) / (1 + a @ b))
    m = np.array(m + [n[-1]]); lines = [p + k * m for k in d]
    return [q[i:i + 2] for q in lines for i in range(len(p) - 1)] + [np.array([q[i] for q in lines]) for i in (0, -1)]


NUM = .57                                   # lighter than the hole


def numeral():
    """3 root 3, flush with the right and foot margins and exactly 3 sqrt 3 M wide: as wide as the shadow's radius."""
    d = NUM * np.arange(-3.5, 4); w = d.max(); R = 6.9; y = .1; h = 4 * R + 2 * w
    lip = R * np.cos(np.radians(158)) + w * np.cos(np.radians(158))
    x1 = W0 - .1 - RS - lip; x3 = W0 - .1 - w - R; top = y + h + 2.6 + 1.5
    root = [[x1 + 10.7, y + .47 * h], [x1 + 14.6, y + .47 * h], [x1 + 20.4, y + 4.6], [x1 + 28.6, top], [x3 + R + w, top]]
    return three(x1, y, R, d) + bent(root, d[1:-1]) + three(x3, y, R, d)


def piece():
    fan = [q for k in range(-N, N + 1) for q in sight(k)]
    black = [ring(A, r, k) for k, r in enumerate(shadow_rings())] + solid(G.H, 2 * M, CORE)
    fan += [ring(G.H, 3 * M + o, 0) for o in BAND]
    print("EDGE", EDGE, "H", G.H.round(2), "P", G.P.round(2), "A", A.round(2), "r0/M", G.r0, "half", np.degrees(HALF), "PA/M", G.da / M)
    return {"layers": [("lines of sight", RED, fan), ("the hole, its image, the number", BLACK, black + numeral())],
            "bounds": (0, 0, W0, H0)}
