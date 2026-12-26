"""HORIZON, science poster, round 9: the light pours into the hole. World units are sheet mm (0..267, 0..180).

ONE FIELD, NO CUTS. F(x) counts flashes: F = 0 on the oldest flash of the orbiting body, 1 on the next, and so on. Every
coloured line, and every ring of the hole, is a level line of this one function, so nothing stops against anything else.
Outside the orbit F is exact: light paths of the Schwarzschild metric from a body on the last stable orbit (r = 6M), joined at
equal age. Inside r = 2M the level lines are evenly spaced circles, drawn, not computed. Between the two F is the smoothest
function (least bending) that joins them, pulled towards the exact light: there the lines lean further round the hole than real
light of that age, and the six oldest close behind it early. So the outer rings of the hole ARE the oldest flashes: each leaves
the rim at a shallow angle and opens into light.
Black = inside r = 2M, the body and its orbit. Crimson = light aimed closer than the critical ray. Orange = light that gets away."""
from contourpy import contour_generator
from matplotlib.path import Path as Region
from scipy.integrate import cumulative_trapezoid
from scipy.interpolate import LinearNDInterpolator, PchipInterpolator, RegularGridInterpolator
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from lens import *
from field import *

CRIMSON, ORANGE = "#b5122f", "#ee7a10"
M, C = 10.0, np.array([61.6, 98.6])       # mm per M; the hole
RS, OMEGA = 6.0, 6.0 ** -1.5               # last stable orbit and its exact rate
AC = np.arcsin(BC * np.sqrt(1 - 2 / RS) / RS)              # half-angle of the cone the hole captures
AGE, IN, OUT, UNDER = 14.67, 18, 44, 4.3   # age of the oldest flash (M); flashes that reach into the hole, that pass it, still under the body
TICK = AGE / (IN + OUT + UNDER)
A_BODY = np.radians(38.0)                  # the body is drawn where it was when the youngest flash shown left it;
A_NOW = A_BODY + OMEGA * UNDER * TICK      # by now it has moved on by this much, and the light is drawn as it is now
INK, OPEN, CORE = 0.48, 0.52, 0.72         # line spacing (mm): inside the rim, just outside it, at the centre of the hole
AXIS = np.radians(12.0)                    # the side from which the light pours in
CELL = 0.25                                # grid
BEND = (24, 62, 60, 2.0)                    # pull towards the exact light: loose at 24 mm from the hole's centre, tight from 62 mm on
BODY = (7.8, 6.4)                          # half-axes of the body, towards the hole and along the orbit


# ---------------------------------------------------------------- the exact light
def clock():
    """A time that ticks like the falling light needs: h(r) is added to Schwarzschild t. It is regular at r = 2M, so flashes cross the
    rim, and radially falling light covers one line spacing per tick: OPEN at the rim, about 1 mm at the body. Every slice is spacelike."""
    grow = (33.0 - OPEN * OUT) / OUT**2
    near = lambda r: np.sqrt(OPEN**2 + 4 * grow * np.maximum((r - 2) * M, 0)) / (TICK * M) * (1 + 0.4 * np.clip(r - 5, 0, 1) ** 2)
    far = PchipInterpolator([6, 7, 8, 10, 13, 20], np.log([near(6.0), 1.5, 5, 15, 30, 50]))
    x = np.linspace(-14, 4.2, 60001); r = 2 + np.exp(x)
    speed = np.where(r < 6, near(r), np.exp(far(np.clip(r, 6, 20))))
    assert (speed > (1 - 2 / r) / 2).all()                  # both light directions move forward in this time
    h = cumulative_trapezoid((r / (r - 2) - 1 / speed) * np.exp(x), x, initial=0); h -= np.interp(np.log(4), x, h)
    return lambda q: np.interp(q, x, h)


def light(tmax=22.0, n=2200):
    """Null geodesics from (6M, 0) in every direction, RK4 in Schwarzschild t with x = ln(r - 2). Returns angle, time, x, phi."""
    e = np.geomspace(1e-8, 1, 700)
    al = np.unique(np.r_[0, AC * (1 - e), AC, AC + (np.pi - AC) * e, np.linspace(0, AC, 500), np.linspace(AC, np.pi, 900)])
    b = RS * np.sin(al) / np.sqrt(1 - 2 / RS); y = np.array([np.full_like(al, np.log(RS - 2)), -np.cos(al), np.zeros_like(al)])
    def g(y):
        r = 2 + np.exp(y[0]); f = 1 - 2 / r
        return np.array([y[1] / r, f * b**2 * (1 / r**3 - 3 / r**4), f * b / r**2])
    h = tmax / n; X, P = [y[0]], [y[2]]
    for _ in range(n):
        k1 = g(y); k2 = g(y + h / 2 * k1); k3 = g(y + h / 2 * k2); k4 = g(y + h * k3); y = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        X.append(y[0]); P.append(y[2])
    print("null check", np.abs(y[1]**2 + b**2 * (1 - 2 / (2 + np.exp(y[0]))) / (2 + np.exp(y[0]))**2 - 1).max())
    return al, np.linspace(0, tmax, n + 1), np.array(X), np.array(P)


def at(r, phi, age):
    """Sheet position of light sent out `age` ago, when the body stood further back on its orbit."""
    a = A_NOW - OMEGA * age + phi; return C + M * np.column_stack([r * np.cos(a), r * np.sin(a)])


def exact(X, Y):
    """F from the exact light, on the grid, and the two critical rays (up to the oldest flash)."""
    al, t, Xr, P = light(); T = t[:, None] + clock()(Xr); pts, val = [], []; j = np.arange(len(al))
    for age in np.arange(0.6, AGE + 3.5, TICK / 5):
        i = np.maximum(np.argmax(T >= age, 0), 1); w = (age - T[i - 1, j]) / (T[i, j] - T[i - 1, j]); there = T[-1] > age
        r = np.where(there, 2 + np.exp(Xr[i - 1, j] + w * (Xr[i, j] - Xr[i - 1, j])), 2.0); p = np.where(there, P[i - 1, j] + w * (P[i, j] - P[i - 1, j]), P[-1])
        s = np.r_[0, np.cumsum(M * np.hypot(np.diff(r), r[1:] * np.diff(p)))]; u = np.linspace(0, s[-1], max(int(s[-1] / 0.4), 40))
        r, p = np.interp(u, s, r), np.interp(u, s, p); ok = (r > 2.03) & (p <= np.pi)
        for side in (1, -1): pts.append(at(r[ok], side * p[ok], age)); val.append(np.full(ok.sum(), age))
    F = (AGE - LinearNDInterpolator(np.vstack(pts), np.concatenate(val))(X, Y)) / TICK
    k = int(np.searchsorted(al, AC)); age = np.linspace(0, AGE, 1200); r, p = 2 + np.exp(np.interp(age, T[:, k], Xr[:, k])), np.interp(age, T[:, k], P[:, k])
    return np.where(np.isfinite(F), F, -25.0), [at(r, s * p, age) for s in (1, -1)]


# ---------------------------------------------------------------- one smooth function
def smoothest(F, fixed, loose):
    """The function that bends least (minimal |Laplacian|^2), equal to F where fixed and drawn to F elsewhere: `loose` is the distance
    (mm) over which it may differ. Value and slope run on across every border, so no level line gets a corner."""
    free = ~fixed; idx = -np.ones(F.shape, int); idx[free] = np.arange(free.sum()); r, c = np.nonzero(free); k = idx[r, c]
    pull = (CELL / loose[free]) ** 4; rhs = pull * F[free]; rows, cols, vals = [k], [k], [pull]
    for a, b, v in [(0, 0, 20)] + [(a, b, -8) for a, b in ((1, 0), (-1, 0), (0, 1), (0, -1))] + [(a, b, 2) for a in (1, -1) for b in (1, -1)] + \
                   [(2, 0, 1), (-2, 0, 1), (0, 2, 1), (0, -2, 1)]:
        j = idx[r + a, c + b]; m = j >= 0; rows.append(k[m]); cols.append(j[m]); vals.append(np.full(m.sum(), float(v))); rhs[~m] -= v * F[(r + a)[~m], (c + b)[~m]]
    A = coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(len(k), len(k)))
    out = F.copy(); out[free] = spsolve(A.tocsc(), rhs); return out


def ramp(d, d0, d1, l0, l1):
    return l0 * (l1 / l0) ** np.clip((d - d0) / (d1 - d0), 0, 1)


def ring_radii():
    """Rings that lie wholly inside the hole: INK apart over the outer 60 % of the radius, opening to CORE at the centre."""
    R = 2 * M - IN * INK / 2; rad = [R]
    while rad[-1] > 1.5: rad.append(rad[-1] - INK - (CORE - INK) * np.clip(1 - rad[-1] / (0.4 * R), 0, 1))
    return np.array(rad)


def field_():
    X, Y = np.meshgrid(np.arange(-3.0, 192, CELL), np.arange(-3.0, 183, CELL)); F, crit = exact(X, Y)
    r = np.hypot(X - C[0], Y - C[1]); rad = ring_radii(); u = np.array([np.cos(AXIS), np.sin(AXIS)]); c = C - u * (2 * M - rad[0])
    rho = np.hypot(X - c[0], Y - c[1]); inside = np.where(rho >= rad[0], (rho - rad[0]) / INK, np.interp(rho, rad[::-1], -np.arange(len(rad))[::-1])) - 1
    G = np.where(r < 2 * M, inside, np.maximum(F, -9.0)); G = smoothest(G, (r < 2 * M) | (r > BEND[1]), ramp(r, *BEND))
    # the body: its outline is the flash that is leaving it now
    k = IN + OUT + 0.4; s, o = body_frame(X, Y); q = np.hypot(o / (BODY[0] + 0.25), s / (BODY[1] + 0.25)); d = np.hypot(s, o)
    slope = 1 / (1.75 - 0.8 * s / np.maximum(d, 1e-9) + 0.5 * o / np.maximum(d, 1e-9))       # lines closer ahead of the body, wider behind it
    G2 = np.where(q < 1, k + (1 - q) * 7 * slope, G); G2 = smoothest(G2, (q < 1) | (d > 26), ramp(d, 9, 26, 14, 1.0))
    return X, Y, G2, crit, [(c, R) for R in rad]


def body_frame(X, Y):
    """Coordinates about the body: s along the orbit (mm, ahead positive), o outwards."""
    r = np.hypot(X - C[0], Y - C[1]); a = np.arctan2(Y - C[1], X - C[0]) - A_BODY; return a * RS * M, r - RS * M


# ---------------------------------------------------------------- lines and pens
def pen_change(ray, F, X, Y, older):
    """The critical ray, on which crimson turns to orange. Among the oldest flashes it would run along the lines, so from flash number
    `older` it goes on square to them."""
    g = np.gradient(F, CELL); f, gy, gx = (RegularGridInterpolator((Y[:, 0], X[0]), z, bounds_error=False, fill_value=0) for z in (F, *g))
    at_ = lambda h, p: float(h((p[1], p[0]))); i = int(np.argmax(np.array([at_(f, p) < older and k > 100 for k, p in enumerate(ray)])))
    p, t = ray[i].copy(), ray[i] - ray[i - 3]; t /= np.hypot(*t); out = list(ray[:i + 1])
    for n in range(400):
        d = -np.array([at_(gx, p), at_(gy, p)]); d /= max(np.hypot(*d), 1e-9); t = t + (d - t) * 0.02; t /= np.hypot(*t); p = p + 0.15 * t; out.append(p)
        if at_(f, p) < -1: break
    return np.array(out)


def crossing(q, c):
    """Index along q where it crosses the curve c (first crossing), or None."""
    d, j = cKDTree(c).query(q); t = np.gradient(c, axis=0); side = np.sign(t[j, 0] * (q - c[j])[:, 1] - t[j, 1] * (q - c[j])[:, 0])
    i = np.flatnonzero((side[1:] != side[:-1]) & (d[1:] < 0.4)); return int(i[0]) + 1 if len(i) else None


def coloured(F, X, Y, crit):
    """Level lines 0, 1, 2, ... of F, each split by pen. A line that goes round the body only changes pen where it meets the two critical rays
    and at the rim; one that goes round body and hole is all orange; one that goes round the hole only is crimson, black inside the rim."""
    up, low = (pen_change(c, F, X, Y, 20) for c in crit); star = C + RS * M * np.array([np.cos(A_BODY), np.sin(A_BODY)]); red, orange, black = [], [], []
    for k in range(IN + OUT + 1):
        for q in level_lines(F, X, Y, [k], minlen=6):
            q = densify(q, 0.1)
            if np.hypot(*(q[0] - q[-1])) > 0.3: print("open line", k, q[0], q[-1]); orange.append(q); continue
            q = q[:-1]; loop = Region(q); hole, body = loop.contains_point(C), loop.contains_point(star)
            if hole and body: orange.append(np.vstack([q, q[:1]])); continue
            if body:
                i, j = crossing(q, up), crossing(q, low)
                if i is None or j is None: print("no pen change", k, i, j); orange.append(np.vstack([q, q[:1]])); continue
                q = np.roll(q, -i, 0); j = (j - i) % len(q); a, b = q[:j + 1], np.vstack([q[j:], q[:1]])
                near = [np.hypot(*(z - C).T).min() for z in (a, b)]; fall, free = (a, b) if near[0] < near[1] else (b, a); orange.append(free)
            else: fall = np.vstack([q, q[:1]])
            dark = np.hypot(*(fall - C).T) < 2 * M
            if not body and dark.any() and not dark.all(): i = int(np.argmax(dark & ~np.roll(dark, 1))); fall = np.roll(fall[:-1], -i, 0); fall = np.vstack([fall, fall[:1]]); dark = np.hypot(*(fall - C).T) < 2 * M
            cut = np.r_[0, np.flatnonzero(dark[1:] != dark[:-1]) + 1, len(fall) - 1]
            for a, b in zip(cut, cut[1:]):
                if b - a > 5: (black if dark[(a + b) // 2] else red).append(fall[a:b + 1])
    return orange, red, black


def circle(c, r, a0=0.0):
    a = a0 + np.linspace(0, 2 * np.pi, max(int(2 * np.pi * r / 0.2), 48)); return np.asarray(c) + r * np.column_stack([np.cos(a), np.sin(a)])


def orbit_and_body():
    """The orbit, five lines about r = 6M, and the body on it: one form. The band parts round the body, three lines outside and two inside,
    and they are the body's outer rings. The oval's long axis points at the hole, as tides stretch it."""
    a0, b0 = BODY; soft, pitch = 1.0, 0.5; s = np.linspace(-np.pi, np.pi, 12001) * RS * M
    place = lambda s, o: C + (RS * M + o)[:, None] * np.column_stack([np.cos(A_BODY + s / RS / M), np.sin(A_BODY + s / RS / M)])
    def path(side, half, level):                              # level line of the soft union of band and oval, by bisection outwards
        lo, hi = np.zeros_like(s), np.full_like(s, 12.0)
        for _ in range(50):
            o = (lo + hi) / 2; e = (np.hypot(o / a0, s / b0) - 1) * b0; b = o + side * 0.25 - half
            low = -soft * np.logaddexp(-e / soft, -b / soft) < level; lo, hi = np.where(low, o, lo), np.where(low, hi, o)
        return place(s, side * o)
    out = [path(1, 1.25, -pitch * j) for j in range(3)] + [path(-1, 0.75, -pitch * j) for j in range(2)]
    t = np.linspace(0, 2 * np.pi, 400); b = b0 - 2.8 * pitch
    while b > 0.6:                                           # closed rings, half a line nearer the hole because the band gives one line more outside
        out.append(place(b * np.sin(t), b * a0 / b0 * np.cos(t) - 0.4 * b / b0)); b -= pitch + 0.1 * (1 - b / b0)
    return out


# ---------------------------------------------------------------- lettering (unchanged from round 8)
def title(x1, y, H, track, w=0.72, core=0.24):
    """Capitals drawn as two nested closed loops per letter: level lines of the distance to the letter's skeleton."""
    k = H / 5; V = 3.8; out = []; L = lambda *p: np.array(p, float) * k
    ring = lambda cx, cy, rad, a0, a1: np.column_stack([cx + rad * np.cos(np.linspace(a0, a1, 160)), cy + rad * np.sin(np.linspace(a0, a1, 160))]) * k
    Oh = ring(2.5, 2.5, 2.5, 0, 2 * np.pi); bowl = ring(2.4, 3.65, 1.35, np.pi / 2, -np.pi / 2)
    # per letter: width, straight strokes (from, to, how far the ink runs past the ends), curves
    G = [(V, [(0, 0, 0, 5, w), (V, 0, V, 5, w)], [L((0, 2.5), (V, 2.5))]), (5, [], [Oh]),
         (V, [(0, 0, 0, 5, w)], [np.vstack([L((0, 5)), bowl, L((0, 2.3))]), L((2.0, 2.3), (V + 0.8, -0.9))]),
         (0, [(0, 0, 0, 5, w)], []), (V, [(0, 5, V, 5, w), (0, 0, V, 0, w), (0, 0, V, 5, 2 * w)], []), (5, [], [Oh]),
         (V, [(0, 0, 0, 5, w), (V, 0, V, 5, w), (0, 5, V, 0, 2 * w)], [])]
    x = x1 - w - sum(g[0] for g in G) * k - 6 * track; y += w
    for wd, bars, curves in G:
        gx, gy = np.arange(-1.4, wd * k + 1.4, 0.03), np.arange(-1.4, H + 1.4, 0.03); X, Y = np.meshgrid(gx, gy); D = np.full(X.shape, 9.0)
        for ax, ay, bx, by, past in bars:
            u = np.array([bx - ax, by - ay]) * k; n = np.hypot(*u); u /= n; dx, dy = X - ax * k, Y - ay * k; s = dx * u[0] + dy * u[1]
            D = np.minimum(D, np.maximum(np.abs(dy * u[0] - dx * u[1]), np.maximum(-s, s - n) - past + w))
        for c in curves: D = np.minimum(D, cKDTree(densify(c, 0.02)).query(np.column_stack([X.ravel(), Y.ravel()]))[0].reshape(X.shape))
        D = np.maximum(D, np.maximum(np.abs(Y - H / 2) - H / 2, np.abs(X - wd * k / 2) - wd * k / 2))    # flush edges
        for lv in (w, core):
            out += [on_grid(q) + [x, y] for q in contour_generator(gx, gy, D).lines(lv) if length([q]) > 1]
        x += wd * k + track
    return out


def on_grid(q):
    """A closed outline as chords of at most 0.5 mm that hit every corner. The renderer keeps every second point of a 0.25 mm walk;
    the detour point between two vertices is the one it drops, so what gets drawn is this outline, corners included."""
    q = densify(q, 0.05)[:-1]; m = len(q); f, b = np.roll(q, -4, 0) - q, q - np.roll(q, 4, 0)
    turn = np.abs(np.arctan2(b[:, 0] * f[:, 1] - b[:, 1] * f[:, 0], (b * f).sum(1)))
    c = [i for i in range(m) if turn[i] > 0.6 and turn[i] >= np.take(turn, range(i - 6, i + 7), mode="wrap").max() - 1e-12]
    c = [i for j, i in enumerate(c) if j == 0 or i - c[j - 1] > 6] or [0]
    q = np.roll(q, -c[0], 0); q = np.vstack([q, q[:1]]); at = [i - c[0] for i in c] + [m]
    v = np.vstack([q[np.linspace(a, e, max(int(np.ceil((e - a) * 0.05 / 0.48)), 1) + 1).round().astype(int)][:-1] for a, e in zip(at, at[1:])] + [q[:1]])
    p, d = v[:-1], np.diff(v, axis=0); L = np.hypot(*d.T); h = np.sqrt(np.maximum(0.0625 - L * L / 4, 0))[:, None]
    out = np.empty((2 * len(v) - 1, 2)); out[::2] = v; out[1::2] = p + d / 2 + np.column_stack([-d[:, 1], d[:, 0]]) / L[:, None] * h
    return out


def piece():
    X, Y, F, crit, rings = field_(); orange, red, black = coloured(F, X, Y, crit)
    black += [circle(c, R, 2.4 * i) for i, (c, R) in enumerate(rings)] + orbit_and_body() + title(266.7, 0.3, 6.5, 6.2)
    return {"layers": [("light that gets away", ORANGE, orange), ("light that falls", CRIMSON, red), ("hole, body and orbit", BLACK, black)], "bounds": (0, 0, 267, 180)}
