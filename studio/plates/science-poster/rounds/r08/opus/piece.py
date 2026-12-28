"""HORIZON, science poster, round 8: the light drapes over the hole. World units are sheet mm (0..267, 0..180).

ONE FIELD. A body on the last stable orbit (r = 6M) flashes at equal ticks. For every point of the sheet take the moment at
which the light that is there NOW left the body: the emission time t_e(x), in the far observer's clock (Schwarzschild t).
Every coloured line is a level line of t_e, so it is one flash, whole. In this clock light slows down at the hole
(dr/dt -> 0 as r -> 2M), so a front never cuts the horizon: it runs ahead near the photon sphere, turns, and lies down along
the rim. Crimson = light the hole captures (b < 3 sqrt 3 M) and, on fewer and fewer lines, light that only just gets away;
orange = light that escapes. Both are the same lines: only the pen changes, never the curve."""
from contourpy import contour_generator
from lens import *
from field import *

CRIMSON, ORANGE = "#b5122f", "#ee7a10"
M, C = 9.08, np.array([57.0, 98.2])       # scale (mm per M) and the hole
RS, A_NOW, OMEGA = 6.0, np.radians(38.0), 6.0 ** -1.5    # last stable orbit, where the body is now, its exact rate
AGE, N = 12.0, 72                          # age of the oldest flash (M) and number of equal ticks
YOUNG = 6                                  # the body is drawn as this youngest front, filled dark
GAP, EASE = 0.52, 5.0                      # crimson lines that come closer than GAP flow together over EASE (mm)
FADE = 30.0                                # the pen changes between 0 and this many degrees beyond the critical ray, line by line
AC = np.arcsin(BC * np.sqrt(1 - 2 / RS) / RS)     # half-angle of the cone the hole captures (45 degrees at 6M)
ease = lambda t: np.clip(t, 0, 1) ** 2 * (3 - 2 * np.clip(t, 0, 1))


def fronts():
    """Where the light of flash k is now, k = 1..N: exact null geodesics from (6M, 0) in every direction, RK4 in Schwarzschild
    time with x = ln(r - 2) as the radial variable, so the approach to the horizon stays resolved. p = dr/dl, E = 1."""
    e = np.geomspace(1e-9, 1, 900)
    al = np.unique(np.r_[0, AC * (1 - e), AC, AC + (np.pi - AC) * e, np.linspace(0, AC, 700), np.linspace(AC, np.pi, 1400)])
    b = RS * np.sin(al) / np.sqrt(1 - 2 / RS); y = np.array([np.full_like(al, np.log(RS - 2)), -np.cos(al), np.zeros_like(al)])
    def g(y):
        r = 2 + np.exp(y[0]); f = 1 - 2 / r
        return np.array([y[1] / r, f * b**2 * (1 / r**3 - 3 / r**4), f * b / r**2])
    sub = 24; h = AGE / N / sub; out = []; full = np.r_[-al[:0:-1], al]
    for k in range(1, N + 1):
        for _ in range(sub):
            k1 = g(y); k2 = g(y + h / 2 * k1); k3 = g(y + h / 2 * k2); k4 = g(y + h * k3); y = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        r = 2 + np.exp(y[0]); ph = A_NOW - OMEGA * k * AGE / N + np.r_[-y[2][:0:-1], y[2]]; r2 = np.r_[r[:0:-1], r]
        out.append(C + M * np.column_stack([r2 * np.cos(ph), r2 * np.sin(ph)]))
    print("null check", np.abs(y[1]**2 + b**2 * (1 - 2 / r) / r**2 - 1).max())
    return full, out


def circle(c, r, a0=0.0, a1=2 * np.pi):
    a = np.linspace(a0, a1, max(int(abs(a1 - a0) * r / 0.2), 48))
    return np.asarray(c) + r * np.column_stack([np.cos(a), np.sin(a)])


def spin(q, a):
    """The same closed curve, started elsewhere, so the starts of nested rings never line up."""
    i = int(a / (2 * np.pi) * (len(q) - 1)) % (len(q) - 1); return np.vstack([q[i:-1], q[:i + 1]])


def valuation(j, top=9):
    return next((v for v in range(top) if j >> v & 1), top)


def scatter(j, bits=6):
    """Evenly scattered numbers in 0..1 (van der Corput): neighbours never change pen at the same place."""
    return sum((j >> b & 1) / 2 ** (b + 1) for b in range(bits))


def flow_together(lines, hosts, gap, length_, stop=0.08, step=0.1):
    """Streams that join: each line is followed from both ends; where it first comes within gap of a line already drawn it
    leans over, along a smooth ease of the given length, until its ink lies on that line, and ends there."""
    pool = [densify(h, step) for h in hosts]; trees = [cKDTree(p) for p in pool]; out = []
    for q in lines:
        p = densify(q, step); D = np.array([t.query(p)[0] for t in trees]); d = D.min(0)
        if (d >= gap).all(): out.append(p); pool.append(p); trees.append(cKDTree(p)); continue
        for c, dd in ((p, D), (p[::-1], D[:, ::-1])):
            i = int(np.argmax(dd.min(0) < gap)); host = trees[int(np.argmin(dd[:, i]))]
            if i * step < 1.0: continue
            m = int(length_ / step); s = c[i:i + m]; near = host.data[host.query(s)[1]]
            s = s + (near - s) * ease(np.arange(len(s)) / m)[:, None]; gone = np.hypot(*(s - near).T) < stop
            w = np.vstack([c[:i], s[:int(np.argmax(gone)) + 1] if gone.any() else s]); out.append(w); pool.append(w); trees.append(cKDTree(w))
    return out


def rings(edge, focus, near, far):
    """A dark body with any outline: copies of the outline that shrink towards the focus, spacing opening from near to far."""
    mid = edge.mean(0); R = np.hypot(*(edge - mid).T); lean = np.hypot(*(focus - mid)) / R.mean(); out, s = [], 1.0
    while s * R.mean() > 0.75:
        out.append(focus + (edge - focus) * s); s -= (near + (far - near) * (1 - s)) / (1 - lean) / R.mean()
    return out


def hermite(p0, t0, p1, t1, n=120):
    s = np.linspace(0, 1, n)[:, None]; L = np.hypot(*(p1 - p0))
    return (2 * s**3 - 3 * s**2 + 1) * p0 + (s**3 - 2 * s**2 + s) * L * t0 + (3 * s**2 - 2 * s**3) * p1 + (s**3 - s**2) * L * t1


def orbit(edge):
    """The orbit r = 6M as one solid band, 2 mm wide, both edges true circles. Five lines; three where it crosses the crowded light
    ahead of the body, the other two having joined the edges along the tangent. At the body the band opens and its edges run into
    the body's outline along the tangent, like a ring that holds a stone."""
    R0 = RS * M; mid = edge.mean(0); am = np.arctan2(*(mid - C)[::-1]); out, ends, reach, open_ = [], {}, 0.25, np.radians(46)
    at = lambda a, o: C + (R0 + o)[:, None] * np.column_stack([np.cos(a), np.sin(a)])
    e = densify(np.vstack([edge, edge[:1]]), 0.05)[:-1]; t = np.roll(e, -3, 0) - np.roll(e, 3, 0); t /= np.hypot(*t.T)[:, None]
    a0, a1 = am + reach, am + 2 * np.pi - reach
    def inner(o, to, b0, b1, run):                         # a line of the band that joins one of the edges at both ends
        a = np.linspace(b0, b1, 6000); d = np.minimum(a - b0, b1 - a) * R0
        return at(a, to + (o - to) * ease(d / run))
    for side in (1, -1):
        for way, ab in ((1, a0), (-1, a1)):                # from the body's outline to the band, both ways round
            u = np.array([-np.sin(am), np.cos(am)]) * way; n = np.array([np.cos(am), np.sin(am)]) * side
            want = np.cos(open_) * u - np.sin(open_) * n
            i = int(np.argmax(np.abs(t @ want) + ((e - mid) @ n > 0) * ((e - mid) @ u > 0))); T = t[i] * np.sign(t[i] @ want)
            ends[way] = hermite(e[i], T, at(np.array([ab]), np.array([side * 1.0]))[0], np.array([-np.sin(ab), np.cos(ab)]) * way)
        out.append(np.vstack([ends[1][:-1], at(np.linspace(a0, a1, 6000), np.full(6000, side * 1.0)), ends[-1][::-1][1:]]))
        out.append(inner(side * 0.5, side * 1.0, np.radians(94), a1 - 0.06, 7.0))
    return out + [inner(0.0, 1.0, a0 + 0.10, a1, 10.0)]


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
    al, F = fronts(); print("oldest front", F[-1].min(0).round(1), F[-1].max(0).round(1))
    seen = [(N - 1 - i, F[i]) for i in range(YOUNG, N)]       # (rank from the oldest, front)
    red, orange, rim = [], [], circle(C, 2 * M)
    for j, q in sorted(seen, key=lambda z: (-valuation(z[0]), z[0])):
        turn = AC + np.radians(FADE) * scatter(j) ** 1.3; i0, i1 = np.flatnonzero(np.abs(al) <= turn + 1e-12)[[0, -1]]
        red.append(q[i0:i1 + 1]); orange.append((j, densify(np.vstack([q[i1:], q[1:i0 + 1]]), 0.12)))
    red = flow_together(red, [rim], GAP, EASE)
    now = C + M * RS * np.array([np.cos(A_NOW), np.sin(A_NOW)]); edge = F[YOUNG - 1]
    edge = densify(np.vstack([edge, edge[:1]]), 0.1)
    black = [spin(q, 2.4 * i) for i, q in enumerate(graded_disc(C, 2 * M, 0.47, 0.60, focus=0.08 * np.array([np.cos(A_NOW), np.sin(A_NOW)]))) if np.ptp(q[:, 0]) > 1.6]
    mid = edge.mean(0); black += rings(edge, mid + 0.3 * (now - mid), 0.48, 0.62) + orbit(edge[:-1]) + title(266.7, 0.3, 6.5, 6.2)
    return {"layers": [("light that escapes", ORANGE, [q for _, q in sorted(orange, key=lambda z: z[0])]), ("light captured", CRIMSON, red),
                       ("mass", BLACK, black)], "bounds": (0, 0, 267, 180)}
