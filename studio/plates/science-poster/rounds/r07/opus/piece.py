"""HORIZON, science poster, round 7: light folds round the hole. World units are sheet mm (0..267, 0..180).
A body on the last stable orbit (r = 6M) shines steadily and flashes at equal ticks. Everything is where the light is
NOW, in horizon-penetrating (ingoing Eddington-Finkelstein) time T = t + 2M ln(r/2M - 1).
Orange = flash fronts of the light that escapes. Crimson = the light the hole captures, drawn as its streams: each line
joins all the light sent out at one angle. The outermost stream is the critical one, b = 3 sqrt 3 M, so the colour
changes on a drawn, true curve. Black = the hole, the body and its orbit."""
from contourpy import contour_generator
from lens import *
from forms import *

CRIMSON, ORANGE = "#b5122f", "#ee7a10"
AGE, N = 12.6, 76                          # age of the oldest flash (M), number of flashes at equal ticks
M = 9.92
C = np.array([61.0, 100.0])                # the hole
RS, A_NOW, OMEGA = 6.0, np.radians(38.0), 6.0 ** -1.5    # last stable orbit, where the body is now, its exact rate
BR = 7.0                                   # body's drawn radius
STREAMS = 13                               # crimson streams on each side of the central one
BAND, STEP = 5, 0.5                        # lines in the orbit band and their pitch
SUB = 12                                   # integration samples kept per tick, for smooth streams
AC = np.arcsin(BC * np.sqrt(1 - 2 / RS) / RS)     # half-angle of the cone the hole captures (45 degrees at 6M)


def polar(r, phi):
    return C + M * np.column_stack([r * np.cos(phi), r * np.sin(phi)])


def circle(c, r, a0=0.0, a1=2 * np.pi):
    a = np.linspace(a0, a1, max(int(abs(a1 - a0) * r / 0.2), 48))
    return np.asarray(c) + r * np.column_stack([np.cos(a), np.sin(a)])


def light():
    """Exact null geodesics from (RS, 0) in every direction, RK4 in ingoing Eddington-Finkelstein time.
    p = dr/dl, p^2 = 1 - b^2 (1 - 2/r) / r^2, dT/dl = (1 + 2/r + 4 b^2 / r^4) / (1 - 2 p / r): regular at r = 2."""
    e = np.geomspace(1e-7, 1, 700); s = np.arange(STREAMS + 1) / STREAMS
    s = AC * s * (1.18 - 0.18 * s)    # a little closer near the critical angle, where streams part most
    al = np.unique(np.r_[s, AC * (1 - e[:-1]), AC + (np.pi - AC) * e, np.linspace(0, AC, 500)[1:-1], np.linspace(AC, np.pi, 900)[1:]])
    b = RS * np.sin(al) / np.sqrt(1 - 2 / RS); y = np.array([np.full_like(al, RS), -np.cos(al), np.zeros_like(al)])
    alive = np.ones(len(al), bool)
    def g(y, b):
        r, p, _ = y; td = (1 + 2 / r + 4 * b**2 / r**4) / (1 - 2 * p / r)
        return np.array([p, b**2 * (1 / r**3 - 3 / r**4), b / r**2]) / td
    ages = np.linspace(0, AGE, N * SUB + 1); R = np.full((len(ages), len(al)), np.nan); F = R.copy(); R[0], F[0] = RS, 0
    h = ages[1] / 4
    for k in range(1, len(ages)):
        for _ in range(4):
            z, q = y[:, alive], b[alive]
            k1 = g(z, q); k2 = g(z + h / 2 * k1, q); k3 = g(z + h / 2 * k2, q); k4 = g(z + h * k3, q)
            y[:, alive] = z + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        alive &= y[0] > 1.0; R[k, alive], F[k, alive] = y[0, alive], y[2, alive]
    r, p, _ = y[:, alive]; q = b[alive]
    print("null check", np.abs(p**2 + q**2 * (1 - 2 / r) / r**2 - 1).max())
    return al, np.searchsorted(al, s - 1e-12), ages, R, F


def until(q, rho):
    """Follow a curve until it first meets the circle |q - C| = rho, ending exactly on it."""
    d = np.hypot(*(q - C).T) - rho; i = np.flatnonzero(d <= 0)
    if not len(i): return q
    i = i[0]; return np.vstack([q[:i], q[i - 1] + (q[i] - q[i - 1]) * d[i - 1] / (d[i - 1] - d[i])])


def open_under(q, keep):
    q = densify(q, 0.05); return [w for w in split(q, keep(q)) if length([w]) > 1]


def title(x1, y, H, track, w=0.5):
    """Capitals with real weight: each stroke is its centre line plus an outline w mm outside it, with square ends."""
    k = H / 5; V = 3.8; L = lambda *p: np.array(p, float) * k
    ring = lambda cx, cy, rad, a0, a1: np.column_stack([cx + rad * np.cos(np.linspace(a0, a1, 160)), cy + rad * np.sin(np.linspace(a0, a1, 160))]) * k
    Oh = ring(2.5, 2.5, 2.5, 0, 2 * np.pi); bowl = ring(2.4, 3.65, 1.35, np.pi / 2, -np.pi / 2)
    # per letter: width, straight strokes (from, to, how far the ink runs past the ends), curves, centre lines
    G = [(V, [(0, 0, 0, 5, w), (V, 0, V, 5, w), (0, 2.5, V, 2.5, 0)], [], [L((0, 0), (0, 5)), L((V, 0), (V, 5)), L((0, 2.5), (V, 2.5))]),
         (5, [], [Oh], [Oh]),
         (V, [(0, 0, 0, 5, w), (0, 5, 2.4, 5, 0), (0, 2.3, 2.4, 2.3, 0), (2.0, 2.3, V + 0.4, -0.45, 0)], [bowl],
          [L((0, 0), (0, 5)), np.vstack([L((0, 5)), bowl, L((0, 2.3))]), L((2.0, 2.3), (V, 0))]),
         (0, [(0, 0, 0, 5, w)], [], [L((0, 0), (0, 5))]),
         (V, [(0, 5, V, 5, w), (0, 0, V, 0, w), (0, 0, V, 5, 2 * w)], [], [L((0, 5), (V, 5)), L((V, 5), (0, 0)), L((0, 0), (V, 0))]),
         (5, [], [Oh], [Oh]),
         (V, [(0, 0, 0, 5, w), (V, 0, V, 5, w), (0, 5, V, 0, 2 * w)], [], [L((0, 0), (0, 5)), L((0, 5), (V, 0)), L((V, 0), (V, 5))])]
    x = x1 - w - sum(g[0] for g in G) * k - 6 * track; y += w; out = []
    for wd, bars, curves, mid in G:
        gx, gy = np.arange(-1, wd * k + 1, 0.04), np.arange(-1, H + 1, 0.04); X, Y = np.meshgrid(gx, gy); D = np.full(X.shape, 9.0)
        for ax, ay, bx, by, past in bars:
            u = np.array([bx - ax, by - ay]) * k; n = np.hypot(*u); u /= n; dx, dy = X - ax * k, Y - ay * k; s = dx * u[0] + dy * u[1]
            D = np.minimum(D, np.maximum(np.abs(dy * u[0] - dx * u[1]), np.maximum(-s, s - n) - past + w))
        for c in curves: D = np.minimum(D, cKDTree(densify(c, 0.02)).query(np.column_stack([X.ravel(), Y.ravel()]))[0].reshape(X.shape))
        D = np.maximum(D, np.maximum(np.abs(Y - H / 2) - H / 2, np.abs(X - wd * k / 2) - wd * k / 2))    # flush edges
        for q in contour_generator(gx, gy, D).lines(w):       # lift at the corners, so each one stays square
            q = densify(q, 0.05)[:-1]; m = len(q); v = np.roll(q, -4, 0) - q; b4 = q - np.roll(q, 4, 0)
            turn = np.abs(np.arctan2(b4[:, 0] * v[:, 1] - b4[:, 1] * v[:, 0], (b4 * v).sum(1)))
            c = [i for i in range(m) if turn[i] > 0.6 and turn[i] >= np.take(turn, range(i - 6, i + 7), mode="wrap").max() - 1e-12]
            c = [i for j, i in enumerate(c) if j == 0 or i - c[j - 1] > 6]
            if not c: out.append(np.vstack([q, q[:1]]) + [x, y]); continue
            q = np.roll(q, -c[0], 0); at = [i - c[0] for i in c] + [m]; q = np.vstack([q, q[:1]]); a = 0
            for e in at[1:]:
                if (e - a) * 0.05 > 0.85:
                    p, u = q[a:e + 1] - q[a], q[e] - q[a]; bulge = np.ptp(p[:, 0] * u[1] - p[:, 1] * u[0]) / np.hypot(*u)
                    out.append((q[[a, e]] if bulge < 0.12 else q[a:e + 1]) + [x, y]); a = e
        out += [q + [x, y] for q in mid]; x += wd * k + track
    return out


def piece():
    black, red, orange = [], [], []
    body = polar(RS, np.array([A_NOW]))[0]
    al, sel, ages, R, F = light(); base = A_NOW - OMEGA * ages; free = al >= AC - 1e-12
    band = [RS * M + (j - (BAND - 1) / 2) * STEP for j in range(BAND)]
    clear = lambda q: (np.hypot(*(q - body).T) > BR) & ((np.hypot(*(q - C).T) > band[-1]) | (np.hypot(*(q - C).T) < band[0]))
    # flash fronts of the escaping light: critical stream -> all the way round -> critical stream
    for k in range(SUB, N * SUB + 1, SUB):
        up, dn = polar(R[k, free], base[k] + F[k, free]), polar(R[k, free], base[k] - F[k, free])
        orange += open_under(np.vstack([up, dn[::-1][1:]]), clear)
    box = np.vstack([up, dn]); print("oldest box", box.min(0).round(1), box.max(0).round(1))
    # streams of captured light: body -> horizon, or -> the oldest front where the light is still on its way
    for i in sel:
        for sg in ((1, -1) if i else (1,)):
            q = polar(R[:, i], base + sg * F[:, i]); q = until(q[np.isfinite(q).all(1)], 2 * M)
            red += open_under(q, lambda q: np.hypot(*(q - body).T) > BR)
    # the captured part of the oldest front: the edge of the light, from the critical stream down onto the horizon
    i = np.flatnonzero(al <= AC + 1e-12)[::-1]
    for sg in (1, -1):
        q = polar(R[-1, i], base[-1] + sg * F[-1, i]); q = until(q[np.isfinite(q).all(1)], 2 * M); red.append(q)
    # matter
    black += [circle(C, x, 2.4 * j, 2.4 * j + 2 * np.pi) for j, x in enumerate(np.linspace(2 * M, 0.74, 40))] + [circle(C, 0.22, 0, 5.3 * np.pi)]
    for x in band:
        g = 2 * np.arcsin(BR / (2 * RS * M)); black.append(circle(C, x, A_NOW + g, A_NOW + 2 * np.pi - g))
    black += [circle(body, x) for x in np.linspace(BR, 0.8, 10)] + [circle(body, 0.22, 0, 5.3 * np.pi)]
    black += title(266.98, 0.02, 6.5, 6.2)
    return {"layers": [("light that escapes", ORANGE, orange), ("light captured", CRIMSON, red),
                       ("mass", BLACK, black)], "bounds": (0, 0, 267, 180)}
