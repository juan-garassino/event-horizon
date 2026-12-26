"""3 ROOT 3, round 3 - Swiss plate. World unit = 1 mm; grid 12 x 8 modules of U = 22.25 mm.

The shadow (radius 3 sqrt 3 M = 4 modules) stands whole on the sheet, tangent to three margins. Its screen is not a
filler: each black chord is the straight aim of one ray, at height b, on the very pitch of the red beam. The red
rays are the same lines, bent: they leave their aim and fall into the horizon (2M), a black disc of whole rings."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.spatial import cKDTree
import contourpy
from lens import *
from forms import *

U = 22.25                       # module
CX, CY = 8 * U, 4 * U           # centre of the hole: two thirds across, tangent to top, right and bottom margins
RS = 4 * U                      # shadow radius, 4 modules
M = RS / BC                     # so 1 M = 17.13 mm
RH, RP, RB = 2 * M, 3 * M, 6 * M    # horizon, photon sphere, last stable orbit
N = 30                          # beam: 31 rays over one module
PITCH = U / N                   # 0.742 mm: spacing of the rays AND of the shadow's chords (one list of b)
DENSE = U / 44                  # 0.506 mm: the blacks (numeral)
BLACKEST = 0.485                # the horizon and the body: the tightest texture on the sheet, wound in rings
GAP = 1.1                       # white between black and red
BODY = U / 4                    # radius of the orbiting body
BODY_ANGLE = np.radians(210)    # 6M cos 30 = 3 sqrt 3 M: the body stands exactly under the shadow's left edge, x = 4U
C = np.array([CX, CY])


def place(th, u):
    """Swept angle th from the incoming direction (from the left), u = M/r."""
    r = M / u
    return C + np.column_stack([-r * np.cos(th), r * np.sin(th)])


def critical():
    """Closed form of the b = 3 sqrt 3 M orbit: u = -1/6 + 1/2 tanh^2(phi/2 + phi0); winds onto r = 3M."""
    p0 = np.arctanh(np.sqrt(1 / 3))
    th = np.linspace(0.02, 3 * np.pi, 9000)
    return place(th, -1 / 6 + 0.5 * np.tanh(th / 2 + p0) ** 2)


def captured(b):
    """Photon orbit u'' = -u + 3u^2 from infinity, u' = 1/b, down to the horizon u = 1/2."""
    hit = lambda t, y: y[0] - 0.5
    hit.terminal = True
    s = solve_ivp(lambda t, y: [y[1], -y[0] + 3 * y[0] ** 2], (0, 30), [0, 1 / b], events=hit,
                  rtol=1e-10, atol=1e-12, dense_output=True)
    th = np.linspace(0.02, s.t_events[0][0], 3000)
    return place(th, s.sol(th)[0])


def from_frame(p):
    """Start the ray exactly on the left frame edge x = 0."""
    i = np.flatnonzero(p[:, 0] > 0)[0]; f = -p[i - 1, 0] / (p[i, 0] - p[i - 1, 0])
    return np.vstack([[1e-3, p[i - 1, 1] + f * (p[i, 1] - p[i - 1, 1])], p[i:]])


def disc(c, r, pitch):
    """A solid built of whole concentric rings, the last one being the edge; start points turn by the golden angle, no seam."""
    n = round(r / pitch); out = []
    for k in range(n, 0, -1):
        a = 2.39996 * k + np.linspace(0, 2 * np.pi, max(24, int(16 * r * k / n)))
        out.append(np.asarray(c) + r * k / n * np.column_stack([np.cos(a), np.sin(a)]))
    return out


def solid(polys):
    """Lettering as a mass: outline plus dense horizontal screen, ends exactly on the outline (even-odd)."""
    out = [np.vstack([p, p[:1]]) for p in polys]
    E = [(p, np.roll(p, -1, 0)) for p in polys]
    y0, y1 = min(p[:, 1].min() for p in polys), max(p[:, 1].max() for p in polys)
    m = max(int(round((y1 - y0) / DENSE)), 1)
    for k in range(1, m):
        y = y0 + (y1 - y0) * k / m + 1e-7; xs = []
        for a, b in E:
            hit = (a[:, 1] > y) != (b[:, 1] > y); a, b = a[hit], b[hit]
            xs += list(a[:, 0] + (y - a[:, 1]) / (b[:, 1] - a[:, 1]) * (b[:, 0] - a[:, 0]))
        xs = sorted(xs)
        for lo, hi in zip(xs[::2], xs[1::2]):
            if hi - lo > .8: out.append(np.array([[lo + .15, y], [hi - .15, y]][::1 if k % 2 else -1]))
    return out


def numeral(width):
    """3 root 3, flush left at x = 0 on the bottom frame, scaled to an exact number of modules wide."""
    h = 1.0; t = .17; g = .12
    three = max(text("3", 0, 0, h, font="Helvetica Neue"), key=len)
    three = (three - three.min(0)) / np.ptp(three[:, 1]); w = three[:, 0].max()
    x = w + g; top = 1.241; x3 = x + .93
    root = np.array([[x, .52], [x + .22, .52], [x + .43, .25], [x + .70, top], [x3 + w, top],
                     [x3 + w, top - t], [x + .84, top - t], [x + .52, 0], [x + .37, 0], [x, .35]])
    k = width / (x3 + w)
    sign = [np.array([a, b]) * k for a, b in zip(root, np.roll(root, -1, 0))]     # edge by edge: sharp corners
    return solid([three * k]) + sign + solid([root * k])[1:] + solid([(three + [x3, 0]) * k])


def piece():
    rad = lambda p: np.hypot(*(p - C).T)
    ang = lambda p: np.unwrap(np.arctan2(p[:, 1] - CY, -(p[:, 0] - CX)))
    red = [from_frame(critical())] + [from_frame(captured((RS - PITCH * k) / M)) for k in range(1, N + 1)]
    c, low = red[0], red[-1]
    tc, rc = ang(c), rad(c)

    # the critical ray winds on until it meets the underside of its own beam
    under = rc - np.interp(tc - 2 * np.pi, ang(low), rad(low), right=0)
    end = np.flatnonzero((tc[1:] > 2.2 * np.pi) & (np.sign(under[1:]) != np.sign(under[:-1])))[0] + 1
    red[0] = c[:end + 1]
    print("orbit meets beam at", c[end], "turns", tc[end] / 2 / np.pi, "beam at frame", c[0], low[0])

    # the shadow's own shape: the disc of radius 3 sqrt 3 M, opened by the light that fell in
    lo_out = low[rad(low) >= RP]
    tree = cKDTree(np.vstack([densify(c[tc < 2.45 * np.pi], 0.05), densify(lo_out, 0.05)]))
    first = tc < np.pi
    tab = [(rad(q)[::-1], ang(q)[::-1]) for q in (c[first], lo_out)]

    def field(p):
        """Signed distance to the shape's edge, positive inside."""
        r = rad(p); t = np.arctan2(p[:, 1] - CY, -(p[:, 0] - CX)); d = tree.query(p)[0]
        d = np.where((t < np.interp(r, *tab[0])) & (t > np.interp(r, *tab[1])), -d, d)
        full = np.mod(t, 2 * np.pi)
        d = np.where((full > np.pi / 2) & (r < np.interp(full, tc, rc)), -1.0, d)
        return np.minimum(np.minimum(RS - r, r - RP - GAP), d - GAP)

    g = np.arange(-RS - 1, RS + 1, 0.12)
    G = np.stack(np.meshgrid(g + CX, g + CY), -1).reshape(-1, 2)
    outline = contourpy.contour_generator(g + CX, g + CY, field(G).reshape(len(g), len(g))).lines(0.0)
    outline = [q for q in outline if length([q]) > 3]

    # one chord per value of b, on the beam's own list b = 3 sqrt 3 M - k PITCH, continued to the bottom of the disc
    chords = []; xs = np.arange(CX - RS, CX + RS, 0.02)
    for k in range(1, 8 * N):
        q = np.column_stack([xs, np.full_like(xs, CY + RS - k * PITCH)])
        s = [q[[a, b - 1]] for a, b in runs(field(q) > 0.18) if (b - a) * 0.02 > 1.2]
        chords += [p[::-1] for p in s[::-1]] if k % 2 else s

    # a body on the last stable orbit, 6M; the path behind it runs back up to the light that passes in front
    body = C + RB * np.array([np.cos(BODY_ANGLE), np.sin(BODY_ANGLE)])
    a = np.linspace(np.pi / 2, BODY_ANGLE, 40000)
    path = C + RB * np.column_stack([np.cos(a), np.sin(a)])
    ylow = np.interp(path[:, 0], low[:2000, 0][np.argsort(low[:2000, 0])], low[:2000, 1][np.argsort(low[:2000, 0])])
    orbit = split(path, (path[:, 1] > body[1]) & (path[:, 1] < ylow - GAP) & (np.hypot(*(path - body).T) > BODY))
    print("body", body, "orbit ends", [(q[0].round(1), q[-1].round(1)) for q in orbit])

    return {"layers": [("red light", RED, red),
                       ("black shadow, horizon, matter", BLACK,
                        outline + chords + disc(C, RH, BLACKEST) + orbit + disc(body, BODY, BLACKEST) + numeral(3 * U))],
            "bounds": (0, -1, 267, 179)}
