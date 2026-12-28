"""3 ROOT 3, round 5 - Swiss plate, new composition. World unit = 1 mm on a 267 x 180 frame.

An eye between a black hole and what it records. Every red line is a line of sight through the eye. On the right the
lines bend and fall into the horizon (2M); on the left the same outermost line runs on dead straight and encloses the
image: a black disc of radius 3 sqrt 3 M. One closed red belt round both is the critical line of sight."""
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
from lens import *
from forms import *

W0, H0 = 267.0, 180.0
M = 12.0                                    # 1 M in mm, one scale for both bodies
RS = BC * M                                 # the shadow, 62.4 mm
BOLD = 0.55                                 # second pass of the critical line
CORE = 0.485                                # the horizon's pitch: the tightest texture on the sheet
EYE = 5.0                                   # pupil: the solid dot every line of sight aims at
CLEAR = 10.0                                # iris: the drawn circle on which the lines start
SLICES = 19                                 # lines of sight per side
SQUEEZE = .08                               # slices of the view narrow a little toward the critical line
A = np.array([RS + BOLD + .1] * 2)          # shadow tangent to the left and foot margins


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
    """Move the hole until its belt touches the top and right margins."""
    H = np.array([225.0, 138.0])
    for _ in range(60):
        g = Place(H); q = np.vstack([g.critical(1, np.pi), g.critical(-1, np.pi)])
        H = H + .7 * (np.array([W0, H0]) - .1 - BOLD - q.max(0))
    return Place(H)


G = place()


def landing(b):
    """Angle swept between the eye and the horizon by a captured line of sight."""
    return quad(lambda u: 1 / np.sqrt(1 / b**2 - u * u + 2 * u**3), 1 / G.r0, .5, points=[1 / 3], limit=400)[0]


def captured(b, side):
    """u'' = -u + 3u^2 from the eye down to the horizon u = 1/2."""
    hit = lambda t, y: y[0] - .5
    hit.terminal = True
    u = 1 / G.r0
    s = solve_ivp(lambda t, y: [y[1], -y[0] + 3 * y[0]**2], (0, 30), [u, np.sqrt(1 / b**2 - u * u + 2 * u**3)],
                  events=hit, rtol=1e-10, atol=1e-12, dense_output=True)
    t = np.linspace(0, s.t_events[0][0], 1200)
    return from_eye(G.polar(t, 1 / s.sol(t)[0], side))


def from_eye(p):
    """Start exactly on the circle round the eye."""
    d = np.hypot(*(p - G.P).T); i = np.flatnonzero(d > CLEAR)[0]; f = (CLEAR - d[i - 1]) / (d[i] - d[i - 1])
    return np.vstack([p[i - 1] + f * (p[i] - p[i - 1]), p[i:]])


def ring(c, r, k):
    a = 2.39996 * k + np.linspace(0, 2 * np.pi, max(24, int(r * 14)))
    return c + r * np.column_stack([np.cos(a), np.sin(a)])


def solid(c, r, pitch):
    n = round(r / pitch); return [ring(c, r * k / n, k) for k in range(n, 0, -1)]


def shadow_rings(deg, floor):
    """The horizon as recorded: one ring for every deg of landing angle, so they crowd to the rim; never closer than floor mm."""
    g = np.linspace(1e-3, BC - 1e-4, 1200); L = np.degrees([landing(b) for b in g]); y = G.da * sinpsi(g, G.r0); out = [0.0]
    while out[-1] < RS:
        b = np.interp(out[-1], y, g)
        out.append(max(np.interp(np.interp(b, g, L) + deg, L, y), out[-1] + floor))
    r = np.array(out[1:-1]); return r * (RS - 1.2) / r[-1]


def shift(p, d):
    t = np.gradient(p, axis=0); t /= np.hypot(*t.T)[:, None]
    return p + d * np.column_stack([-t[:, 1], t[:, 0]])


def belt():
    """Left loop: straight from the eye, tangent to the shadow, round it, straight back. Right loop: both critical lines of
    sight, crossing behind the hole and closing together on the photon sphere. Second pass outside."""
    half = np.arcsin(sinpsi(BC, G.r0)); a = np.linspace(np.pi / 2 - half, 2 * np.pi - np.pi / 2 + half, 1800)
    out = []
    for d in (0, BOLD):
        w = G.frame(A, (RS + d) * np.cos(a), (RS + d) * np.sin(a)); t = np.linspace(0, 1, 600)[:, None]
        ends = [G.P + d * n for n in ((w[0] - A) / (RS + d), (w[-1] - A) / (RS + d))]
        out.append(np.vstack([from_eye(ends[0] + t * (w[0] - ends[0]))[:-1], w, from_eye(ends[1] + t * (w[-1] - ends[1]))[::-1][1:]]))
    up, lo = G.critical(1, 2 * np.pi), G.critical(-1, 2 * np.pi)
    out.append(np.vstack([from_eye(up), from_eye(lo)[::-1][1:]]))
    t = np.linspace(0, 1.05 * np.pi, 4000)  # second pass, outside: the two halves meet on the axis behind the hole
    for s in (1, -1):
        q = shift(G.polar(t, crit_r(t, G.r0), s), s * BOLD)
        k = np.flatnonzero(s * ((q - G.H) @ G.e2)[2000:] <= 0)[0] + 2000
        out.append(from_eye(q[:k + 1]))
    return out


def three(x, y, R, d):
    """A 3 built like the plate, from concentric arcs. (x, y) = foot of the axis, R = middle radius, d = offsets."""
    out = []; w = d.max(); lo = y + R + w; hi = lo + 2 * R; mid = lo + R; beg = np.radians(158); stub = 0.45 * R; tips = []
    for k in d:
        r = R + k; a = np.linspace(beg, -np.arcsin(min(R / r, 1.0)), 120)
        up = np.column_stack([x + r * np.cos(a), hi + r * np.sin(a)]); tips.append(up[0])
        if k < 1e-6: up = np.vstack([up, [x - stub, up[-1, 1]]])
        dn = np.column_stack([up[:, 0], 2 * mid - up[:, 1]])[::-1]
        if abs(k) <= 1e-6: out += [up, dn[1:]]
        elif k > 0: out.append(np.vstack([up, dn]))
        else: out += [up, dn]
    tips = np.array(tips)                   # the strokes' own ends, drawn
    return out + [tips, np.column_stack([tips[:, 0], 2 * mid - tips[:, 1]]), np.array([[x - stub, mid - w], [x - stub, mid + w]])]


def bent(points, d):
    """A thick stroke along a polyline: nested loops round its centre line, mitred corners, closed ends."""
    p = np.asarray(points, float); t = np.diff(p, axis=0); t /= np.hypot(*t.T)[:, None]
    n = np.column_stack([-t[:, 1], t[:, 0]]); m = [n[0]]
    for a, b in zip(n[:-1], n[1:]): m.append((a + b) / (1 + a @ b))
    m = np.array(m + [n[-1]]); t0 = np.zeros_like(p); w = d.max(); out = []
    for k in d[d > 1e-6]:
        q0 = p + k * m; q1 = p - k * m; in0, in1 = (w - k) * t[0], (w - k) * t[-1]
        q0[0] += in0; q1[0] += in0; q0[-1] -= in1; q1[-1] -= in1
        out.append(np.vstack([q0, q1[::-1], q0[:1]]))
    c = p.copy(); c[0] += w * t[0]; c[-1] -= w * t[-1]
    return out + [c]


def numeral():
    """3 root 3, flush with the right and foot margins and exactly 3 sqrt 3 M wide: as wide as the shadow's radius."""
    d = .5 * np.arange(-4, 5); w = d.max(); R = 6.9; y = .1; h = 4 * R + 2 * w
    lip = R * np.cos(np.radians(158)) + w * np.cos(np.radians(158))
    x1 = W0 - .1 - RS - lip; x3 = W0 - .1 - w - R; top = y + h + 2.6 + 1.5
    root = [[x1 + 10.7, y + .47 * h], [x1 + 14.6, y + .47 * h], [x1 + 20.4, y + 4.6], [x1 + 28.6, top], [x3 + R + w, top]]
    return three(x1, y, R, d) + bent(root, d[1:-1]) + three(x3, y, R, d)


def piece():
    half = np.arcsin(sinpsi(BC, G.r0))
    inv = lambda s: 1 / np.sqrt((1 / G.r0 / s)**2 - 2 / G.r0**3)     # sin psi -> impact parameter
    fan = []
    for k in range(1, SLICES + 1):
        for s in (1, -1):
            q = captured(inv(np.sin(half * ((1 + SQUEEZE) * k / (SLICES + 1) - SQUEEZE * (k / (SLICES + 1))**2))), s); fan.append(q[::-1] if (k + (s > 0)) % 2 else q)
    fan.append(np.array([G.P + CLEAR * G.e1, G.H - 2 * M * G.e1]))
    rr = shadow_rings(2.6, .74)
    black = [ring(A, r, k) for k, r in enumerate(rr)] + solid(G.P, EYE, .5) + solid(G.H, 2 * M, CORE)
    print("H", G.H.round(2), "P", G.P.round(2), "A", A.round(2), "r0/M", G.r0, "half angle", np.degrees(half), "PA/M", G.da / M)
    print("rings", len(rr), rr[:3].round(2), np.diff(rr)[-3:].round(3))
    return {"layers": [("lines of sight", RED, belt() + fan), ("the hole, its image, the eye, the number", BLACK, black + numeral() + [ring(G.P, CLEAR, 0)])],
            "bounds": (0, 0, W0, H0)}
