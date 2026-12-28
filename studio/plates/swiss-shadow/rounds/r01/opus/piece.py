"""3 ROOT 3 - Swiss plate. World unit = 1 mm on paper; grid 12 x 8 modules of U = 22.25 mm.

One huge disc: the shadow, radius 3 sqrt 3 M = 4 modules exactly. One red beam, one module deep, whose top
ray is the critical ray (b = 3 sqrt 3 M). Two pens. Every edge sits on the grid or on an exact curve."""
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
PITCH = U / 40                  # 0.556 mm line screen, 40 lines per module
GAP = 1.1                       # white between black mass and red light, 2 pitches
W_, H_ = 12 * U, 8 * U
C = np.array([CX, CY])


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
    th = np.linspace(0.02, 3.85 * np.pi, 9000)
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


def title(h):
    """3 root 3, flush left on the bottom frame; the root sign is drawn, its bar closes over the last 3."""
    t = 0.18 * h; g = 0.14 * h
    three = lambda x: list(text("3", x, 0.02 * h, 0.93 * h, font="Helvetica Neue"))
    a = three(0); a = [p - [p[:, 0].min(), 0] for p in a]; wa_ = a[0][:, 0].max()
    x = wa_ + g; H = 1.3 * h
    b = three(0); b = [p - [b[0][:, 0].min(), 0] for p in b]
    x3 = x + 0.98 * h
    root = np.array([[x, .52 * h], [x + .22 * h, .52 * h], [x + .44 * h, .27 * h], [x + .74 * h, H], [x3 + wa_, H],
                     [x3 + wa_, H - t], [x + .9 * h, H - t], [x + .53 * h, 0], [x + .37 * h, 0], [x, .34 * h]])
    return solid(a) + solid([root]) + solid([p + [x3, 0] for p in b])


def solid(polys):
    """Lettering as a mass: outline plus vertical line screen, even-odd so counters stay open."""
    out = [np.vstack([p, p[:1]]) for p in polys]
    allp = np.vstack(polys)
    ys = np.arange(allp[:, 1].min(), allp[:, 1].max(), 0.02)
    for x_ in np.arange(allp[:, 0].min() + PITCH, allp[:, 0].max(), PITCH):
        q = np.column_stack([np.full_like(ys, x_), ys])
        inside = sum(MPath(p).contains_points(q).astype(int) for p in polys) % 2 == 1
        out += [q[[a + 15, b - 16]] for a, b in runs(inside) if b - a > 60]
    return out


N = 30                          # beam: 31 rays over one module


def piece():
    rays = [critical()] + [captured((RS - U * k / N) / M) for k in range(1, N + 1)]
    rays = [from_frame(p) for p in rays]
    fr = lambda p: p

    # the beam is opaque: the second winding of the critical ray ends exactly on the beam's lowest ray
    c, low = rays[0], rays[-1]
    th = lambda p: np.unwrap(np.arctan2(p[:, 1] - CY, -(p[:, 0] - CX)))
    rr = lambda p: np.hypot(*(p - C).T)
    tc = th(c) - 2 * np.pi; ok = tc > 0.3
    diff = rr(c) - np.interp(tc, th(low), rr(low), right=RH)
    j = np.flatnonzero(ok & (diff > 0))[0]
    f = diff[j - 1] / (diff[j - 1] - diff[j])
    rays[0] = np.vstack([c[:j], c[j - 1] + f * (c[j] - c[j - 1])])
    print("critical ray slips behind the beam at", rays[0][-1])

    # black mass: shadow disc minus (photon sphere + gap) minus the slot of the beam
    hi, lo = fr(rays[0]), fr(rays[-1])
    hi_out = hi[np.hypot(*(hi - C).T) >= RP]
    lo_out = lo[np.hypot(*(lo - C).T) >= RP]
    slot_edge = np.vstack([densify(hi_out, 0.05), densify(lo_out, 0.05)])
    # slot = swept angle between the two edge rays at the same radius (rays of a beam never cross)
    rad = lambda p: np.hypot(*(p - C).T)
    ang = lambda p: np.unwrap(np.arctan2(p[:, 1] - CY, -(p[:, 0] - CX)))
    first = ang(hi_out) < np.pi
    tab = [(rad(q)[::-1], ang(q)[::-1]) for q in (hi_out[first], lo_out)]
    tree = cKDTree(slot_edge)
    wa, wr = ang(hi), rad(hi)

    def field(p):
        r = rad(p); t = np.arctan2(p[:, 1] - CY, -(p[:, 0] - CX))
        d = tree.query(p)[0]
        t_hi = np.interp(r, *tab[0]); t_lo = np.interp(r, *tab[1])
        d = np.where((t < t_hi) & (t > t_lo), -d, d)
        # nothing black between the first and the second winding of the critical ray
        full = np.mod(t, 2 * np.pi)
        d = np.where((full > np.pi / 2) & (r < np.interp(full, wa, wr)), -1.0, d)
        return np.minimum(np.minimum(RS - r, r - RP - GAP), d - GAP)

    gx, gy = np.arange(CX - RS - 1, W_ + 3, 0.2), np.arange(-3, CY + RS + 1, 0.2)
    G = np.stack(np.meshgrid(gx, gy), -1).reshape(-1, 2)
    outline = contourpy.contour_generator(gx, gy, field(G).reshape(len(gy), len(gx))).lines(0.0)
    outline = [q for q in outline if length([q]) > 3]
    screen = []
    ys = np.arange(0, CY + RS, 0.025)
    for k, x in enumerate(np.arange(5 * U + PITCH, W_ + 1e-6, PITCH)):
        q = np.column_stack([np.full_like(ys, x), ys])
        s = [q[[a, b - 1]] for a, b in runs(field(q) > 0.2) if (b - a) * 0.025 > 1]
        screen += [p[::-1] for p in s[::-1]] if k % 2 else s

    # the horizon, solid, same screen in register with the big disc
    core = [circle(RH)]
    for k in range(-61, 62):
        x = k * PITCH; h = np.sqrt(max(RH ** 2 - x ** 2, 0)) - 0.3
        if h > 0.5: core.append(C + [[x, -h], [x, h]] if k % 2 else C + [[x, h], [x, -h]])

    clip = lambda ss: [r for s in ss for r in split(densify(s, 0.03), None)
                       for r in split(r, (r[:, 0] >= -0.01) & (r[:, 0] <= W_ + .01) & (r[:, 1] >= -0.01) & (r[:, 1] <= H_ + .01))]
    return {"layers": [("red light", RED, rays),
                       ("black shadow", BLACK, clip(outline) + screen + core + title(U / 2))],
            "bounds": (0, -1, 267, 179)}
