"""3 ROOT 3, round 2 - Swiss plate. World unit = 1 mm on paper; grid 12 x 8 modules of U = 22.25 mm.

The shadow (radius 3 sqrt 3 M = 4 modules) is a grey; the horizon (2M) and the numeral are the blacks, the
same vertical screen set tighter. One red beam, one module deep, falls in; its top ray, b = 3 sqrt 3 M,
closes into the photon orbit across the front of the beam."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.spatial import cKDTree
import contourpy
from lens import *
from forms import *

U = 22.25                       # module
CX, CY = 9 * U, 3 * U           # centre of the hole on a grid crossing
RS = 4 * U                      # shadow radius, 4 modules
M = RS / BC                     # so 1 M = 17.13 mm
RH, RP = 2 * M, 3 * M           # horizon, photon sphere
DENSE = U / 44                  # 0.506 mm: the black (horizon, numeral)
TONE = U / 30                   # 0.742 mm: the grey (shadow), same direction, about 1.5 times as open
GAP = 1.1                       # white between black mass and red light
KNOCK = 1.0                     # white each side of the photon orbit where it enters the beam, closing to 0 at the right
W_, H_ = 12 * U, 8 * U
C = np.array([CX, CY])
N = 30                          # beam: 31 rays over one module


def circle(r, n=1440):
    a = np.linspace(0, 2 * np.pi, n + 1)
    return C + r * np.column_stack([np.cos(a), np.sin(a)])


def place(th, u):
    """Swept angle th from the incoming direction (from the left), u = M/r."""
    r = M / u
    return C + np.column_stack([-r * np.cos(th), r * np.sin(th)])


def critical():
    """Closed form of the b = 3 sqrt 3 M orbit: u = -1/6 + 1/2 tanh^2(phi/2 + phi0); winds onto r = 3M."""
    p0 = np.arctanh(np.sqrt(1 / 3))
    th = np.linspace(0.02, 4.6 * np.pi, 11000)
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


def solid(polys):
    """Lettering as a mass: outline plus the dense vertical screen, ends exactly on the outline (even-odd)."""
    out = [np.vstack([p, p[:1]]) for p in polys]
    E = [(p, np.roll(p, -1, 0)) for p in polys]
    x0, x1 = min(p[:, 0].min() for p in polys), max(p[:, 0].max() for p in polys)
    n = 0
    for k in range(int(np.ceil((x0 + .3) / DENSE)), int((x1 - .3) / DENSE) + 1):
        x = k * DENSE + 1e-7; ys = []
        for a, b in E:
            hit = (a[:, 0] > x) != (b[:, 0] > x); a, b = a[hit], b[hit]
            ys += list(a[:, 1] + (x - a[:, 0]) / (b[:, 0] - a[:, 0]) * (b[:, 1] - a[:, 1]))
        ys = sorted(ys)
        for lo, hi in zip(ys[::2], ys[1::2]):
            if hi - lo > 1: out.append(np.array([[x, lo], [x, hi]] if n % 2 else [[x, hi], [x, lo]])); n += 1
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
    print("digit height", round(k, 1), "numeral height", round(k * top, 1))
    sign = [np.array([a, b]) * k for a, b in zip(root, np.roll(root, -1, 0))]     # edge by edge: sharp corners
    return solid([three * k]) + sign + solid([root * k])[1:] + solid([(three + [x3, 0]) * k])


def piece():
    rays = [critical()] + [captured((RS - U * k / N) / M) for k in range(1, N + 1)]
    rays = [from_frame(p) for p in rays]
    rad = lambda p: np.hypot(*(p - C).T)
    ang = lambda p: np.unwrap(np.arctan2(p[:, 1] - CY, -(p[:, 0] - CX)))
    c, low = rays[0], rays[-1]
    tc, rc = ang(c), rad(c)

    # the critical ray winds on across the front of the beam and, on the right, runs tangentially into the
    # captured ray it meets first after one and a half turns; from there it would lie among the last rays at 3M
    ends = []
    for q in rays[1:12]:
        side = rc - np.interp(tc - 2 * np.pi, ang(q), rad(q), right=RH)
        hit = np.flatnonzero((tc[1:] > 2.98 * np.pi) & (side[1:] > 0) & (side[:-1] <= 0))
        ends += list(hit[:1] + 1)
    end = min(ends)
    rays[0] = c[:end]
    print("orbit joins the beam at", c[end], "turns", tc[end] / 2 / np.pi)
    lap = (tc > 1.9 * np.pi) & (np.arange(len(tc)) < end)
    orbit = cKDTree(c[lap]); knock = KNOCK * np.clip((3.0 * np.pi - tc[lap]) / (0.22 * np.pi), 0, 1)
    for k in range(1, N + 1):
        p = densify(rays[k], 0.05)
        d, near = orbit.query(p)
        rays[k] = [q for q in split(p, d >= knock[near]) if length([q]) > 2]
    red = [rays[0]] + [q for r in rays[1:] for q in r]

    # half-tone: shadow disc minus the photon orbit, minus the slot of the beam
    first = tc < np.pi
    hi_out = c[tc < 2.3 * np.pi]; lo_out = low[rad(low) >= RP]
    tree = cKDTree(np.vstack([densify(hi_out, 0.05), densify(lo_out, 0.05)]))
    tab = [(rad(q)[::-1], ang(q)[::-1]) for q in (c[first], lo_out)]

    def field(p):
        r = rad(p); t = np.arctan2(p[:, 1] - CY, -(p[:, 0] - CX)); d = tree.query(p)[0]
        d = np.where((t < np.interp(r, *tab[0])) & (t > np.interp(r, *tab[1])), -d, d)
        full = np.mod(t, 2 * np.pi)
        d = np.where((full > np.pi / 2) & (r < np.interp(full, tc, rc)), -1.0, d)
        return np.minimum(np.minimum(RS - r, r - RP - GAP), d - GAP)

    gx, gy = np.arange(CX - RS - 1, W_ + 3, 0.2), np.arange(-3, CY + RS + 1, 0.2)
    G = np.stack(np.meshgrid(gx, gy), -1).reshape(-1, 2)
    outline = contourpy.contour_generator(gx, gy, field(G).reshape(len(gy), len(gx))).lines(0.0)
    outline = [q for q in outline if length([q]) > 3]
    tone = []; ys = np.arange(0, CY + RS, 0.02)
    for n, k in enumerate(range(-120, 91)):
        x = min(CX + k * TONE, W_ - 0.01)
        q = np.column_stack([np.full_like(ys, x), ys])
        # ends stop one pen radius short of the outline (0.28 mm along the line): the two inks touch, never stack
        s = [q[[a + 14, b - 15]] for a, b in runs(field(q) > 0) if (b - a) * 0.02 > 1.5]
        tone += [p[::-1] for p in s[::-1]] if n % 2 else s
    foot = CX - np.sqrt(RS ** 2 - CY ** 2)
    tone.append(np.array([[foot, 0.01], [CX + np.sqrt(RS ** 2 - CY ** 2), 0.01]]))      # the crop, a ruled edge

    core = [circle(RH)]
    for k in range(-67, 68):
        x = k * DENSE; h = np.sqrt(RH ** 2 - x ** 2)
        core.append(C + ([[x, -h], [x, h]] if k % 2 else [[x, h], [x, -h]]))

    clip = lambda ss: [r for s in ss for r in split(densify(s, 0.03),
                       None) for r in split(r, (r[:, 0] <= W_) & (r[:, 1] >= 0))]
    return {"layers": [("red light", RED, red),
                       ("black shadow and horizon", BLACK, clip(outline) + tone + core + numeral(3 * U))],
            "bounds": (0, -1, 267, 179)}
