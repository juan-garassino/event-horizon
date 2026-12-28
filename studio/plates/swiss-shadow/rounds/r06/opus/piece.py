"""3 ROOT 3, round 6 - Swiss plate, built on round 5. World unit = 1 mm on a 267 x 180 frame.

Forty-one lines of sight cross in one point. On the right they bend and fall into the horizon (2M); on the left the same
lines, not bent, run on straight and land on what is seen: a black disc of radius 3 sqrt 3 M. The outermost is the
critical one, b = 3 sqrt 3 M: it bounds both cones and winds onto the photon sphere."""
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
from lens import *
from forms import *

W0, H0 = 267.0, 180.0
M = 12.0                                    # 1 M in mm, one scale for both bodies
RS = BC * M                                 # the shadow, 62.4 mm
CORE = 0.485                                # the horizon's pitch: the tightest texture on the sheet
N = 20                                      # line k of -N..N; k = +-N is the critical one
SQUEEZE = .08                               # slices of the view narrow a little toward the critical line
A = np.array([RS + .1] * 2)          # shadow tangent to the left and foot margins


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
    return G.polar(t, 1 / s.sol(t)[0], side)


def ring(c, r, k):
    a = 2.39996 * k + np.linspace(0, 2 * np.pi, max(24, int(r * 14)))
    return c + r * np.column_stack([np.cos(a), np.sin(a)])


def solid(c, r, pitch):
    n = round(r / pitch); return [ring(c, r * k / n, k) for k in range(n, 0, -1)]


def shadow_rings():
    """The image of the horizon. Inside the dark rim: the whole horizon, front and back, one ring for equal steps of
    landing angle (so they close up outward), out to the ring where light lands exactly behind the hole (180 deg).
    The dark rim: the same horizon seen again, by lines that go further round; it ends at 3 sqrt 3 M."""
    g = np.linspace(1e-3, BC - 1e-6, 4000); L = np.degrees([landing(b) for b in g]); y = G.da * sinpsi(g, G.r0)
    back = np.interp(180, L, y); out = [0.0]
    while out[-1] < back:
        out.append(max(np.interp(np.interp(out[-1], y, L) + 2.6, L, y), out[-1] + .78))
    r = np.array(out[1:-1]) * back / out[-2]; n = round((RS - back) / .5)
    print("back of the hole at mm", back, "inner rings", len(r), np.diff(r)[[0, -1]], "rim", n, (RS - back) / n)
    return np.r_[r, np.linspace(back, RS, n + 1)[1:]]


HALF = np.arcsin(sinpsi(BC, G.r0))


def psi(k):
    """Angle between line of sight k and the axis, at P."""
    q = abs(k) / N; return np.sign(k) * HALF * ((1 + SQUEEZE) * q - SQUEEZE * q * q)


def joins(k):
    """Toward P the lines close up, so they join like tracks: odd lines join the nearest multiple of 4, then 2 mod 4 the
    nearest multiple of 8, then 4 mod 8. Only 0, +-8, +-16 and the critical +-20 run through P."""
    a = abs(k); s = 1 if k > 0 else -1
    if a % 8 == 0 or a == N: return None
    if a % 2: return s * 4 * round(a / 4)
    if a % 4: return s * 8 * round(a / 8)
    return s * (a - 4 if a == 4 else a + 4)


PART, TRACK = .53, 3.0                      # mm: gap at which a line leaves its true path, length of the bend


def at_dist(p, r):
    d = np.hypot(*(p - G.P).T); i = max(int(np.argmax(d > r.max() + 1)), 2)
    return np.column_stack([np.interp(r, d[:i + 1], p[:i + 1, 0]), np.interp(r, d[:i + 1], p[:i + 1, 1])])


def joined(p, q, delta):
    """Path p from the point where it leaves its neighbour q: the true path beyond d, an easing curve onto q before it."""
    d = PART / delta; r = np.linspace(d - min(TRACK, .6 * d), d, 60); u = (r - r[0]) / (r[-1] - r[0]); h = (1 - (1 - u)**2)[:, None]
    far = np.hypot(*(p - G.P).T) > d; i = int(np.argmax(far))
    return np.vstack([h * at_dist(p, r) + (1 - h) * at_dist(q, r), p[i:]])


def to_image(k):
    """Line k carried on straight through P until it lands on the edge of the image disc."""
    a = abs(psi(k)); d = G.da; s = d * np.cos(a) - np.sqrt(max(RS**2 - (d * np.sin(a))**2, 0))
    u = -np.cos(a) * G.e1 - np.sign(k) * np.sin(a) * G.e2
    return G.P + np.outer(np.linspace(0, s, 200), u)


def to_hole(k):
    """Line k from P down to the horizon; k = +-N is critical and winds onto the photon sphere."""
    if k == 0: return G.P + np.outer(np.linspace(0, 1, 400), G.H - 2 * M * G.e1 - G.P)
    if abs(k) == N: return G.critical(np.sign(k), 2 * np.pi)
    return captured(1 / np.sqrt((1 / G.r0 / np.sin(abs(psi(k))))**2 - 2 / G.r0**3), np.sign(k))


def sight(k):
    """One line of sight, from the image through P to the hole; two strokes where it joins a neighbour on the way."""
    l, r = to_image(k), to_hole(k); n = joins(k)
    if n is None: return [np.vstack([l[::-1], r[1:]])]
    e = abs(psi(k) - psi(n))
    l, r = joined(l, to_image(n), e), joined(r, to_hole(n), e)
    return [l[::-1], r] if k % 2 else [r[::-1], l]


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
    fan = [q for k in range(-N, N + 1) for q in sight(k)]
    black = [ring(A, r, k) for k, r in enumerate(shadow_rings())] + solid(G.H, 2 * M, CORE)
    print("H", G.H.round(2), "P", G.P.round(2), "A", A.round(2), "r0/M", G.r0, "half", np.degrees(HALF), "PA/M", G.da / M)
    return {"layers": [("lines of sight", RED, fan), ("the hole, its image, the number", BLACK, black + numeral())],
            "bounds": (0, 0, W0, H0)}
