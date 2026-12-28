"""HORIZON, science poster, round 6: the hole drinks the light. World units are sheet mm (0..267, 0..180).
A body on the last stable orbit (r = 6M) flashes at equal ticks. Each curve is where one flash has got to, now, in
horizon-penetrating (ingoing Eddington-Finkelstein) time T = t + 2M ln(r/2M - 1), so the light runs evenly up to the
horizon and goes in. Orange = light that will escape, crimson = light the hole will swallow, black = matter and its orbits."""
from lens import *
from forms import *

CRIMSON, ORANGE = "#b5122f", "#ee7a10"
M = 12.8
C = np.array([77.8, 89.7])                 # the hole
RS, A_NOW, OMEGA = 6.0, np.radians(38.0), 6.0 ** -1.5    # the body: last stable orbit, where it is now, its exact rate
AGE, N = 9.6, 72                           # age of the oldest flash (M), number of flashes, equal ticks
BR, PITCH = 5.0, 0.5                       # body's drawn radius, pitch of the solid hole
ORBITS, BAND = 30, 4                       # circular orbits drawn from 3M to 6M; lines in the last, stable one


def polar(r, phi):
    return C + M * np.column_stack([r * np.cos(phi), r * np.sin(phi)])


def circle(c, r, a0=0.0, a1=2 * np.pi):
    a = np.linspace(a0, a1, max(int(abs(a1 - a0) * r / 0.25), 24))
    return np.asarray(c) + r * np.column_stack([np.cos(a), np.sin(a)])


AC = np.arcsin(BC * np.sqrt(1 - 2 / RS) / RS)     # half-angle of the cone of light the hole will swallow


def fronts(ages, dt=0.004):
    """Exact null geodesics from (RS, 0) in every direction, RK4 in ingoing Eddington-Finkelstein time.
    p = dr/dl, p^2 = 1 - b^2 (1 - 2/r) / r^2, dT/dl = (1 + 2/r + 4 b^2 / r^4) / (1 - 2 p / r): regular at r = 2."""
    ac = AC; e = np.geomspace(1e-7, 1, 900)
    al = np.unique(np.r_[np.linspace(0, ac, 2500), ac * (1 - e), ac + (np.pi - ac) * e, np.linspace(ac, np.pi, 1200)])
    b = RS * np.sin(al) / np.sqrt(1 - 2 / RS); y = np.array([np.full_like(al, RS), -np.cos(al), np.zeros_like(al)])
    alive = np.ones(len(al), bool); out = []; t = 0.0
    def g(y, b):
        r, p, _ = y; td = (1 + 2 / r + 4 * b**2 / r**4) / (1 - 2 * p / r)
        return np.array([p, b**2 * (1 / r**3 - 3 / r**4), b / r**2]) / td
    for T in ages:
        n = max(int(np.ceil((T - t) / dt)), 1); h = (T - t) / n
        for _ in range(n):
            z, bb = y[:, alive], b[alive]
            k1 = g(z, bb); k2 = g(z + h / 2 * k1, bb); k3 = g(z + h / 2 * k2, bb); k4 = g(z + h * k3, bb)
            y[:, alive] = z + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4); alive &= y[0] > 0.02
        t = T; out.append((y[0].copy(), y[2].copy(), alive.copy()))
    ok = y[0] > 1; r, p, _ = y[:, ok]; bb = b[ok]
    print("null check", np.abs(p**2 + bb**2 * (1 - 2 / r) / r**2 - 1).max().round(8), "first radial arrival", [ages[i] for i, o in enumerate(out) if not o[2][0]][:1])
    return al, out


def cut(q, rho, inside):
    """Split a curve exactly on the circle |q - C| = rho; keep the inner or the outer parts."""
    d = np.hypot(*(q - C).T) - rho; pts, parts = [], []
    for i in range(len(q)):
        if i and d[i] * d[i - 1] < 0:
            x = q[i - 1] + (q[i] - q[i - 1]) * d[i - 1] / (d[i - 1] - d[i])
            if pts: parts.append(np.array(pts + [x])); pts = []
            else: pts = [x]
        if (d[i] <= 0) == inside: pts.append(q[i])
    if len(pts) > 1: parts.append(np.array(pts))
    return parts


def hide(q, c, rad):
    """Hide the part of a curve behind the disc (c, rad), ending exactly on its rim."""
    q = densify(q, 0.05); return split(q, np.hypot(*(q - c).T) > rad)


def under(q, half):
    """Open a curve where it passes under the orbit band, ending exactly on the band's outer lines."""
    q = densify(q, 0.05); return split(q, np.abs(np.hypot(*(q - C).T) - RS * M) > half)


def title(x0, x1, y, H=5.0, W_=3.8):
    adv = (x1 - x0 - W_) / 6; L = lambda *p: np.array(p, float)
    t = np.linspace(0, 2 * np.pi, 60); Oh = np.column_stack([1.9 + 2.5 * np.cos(t), 2.5 + 2.5 * np.sin(t)])
    bowl = [(2.4 + 1.4 * np.cos(q), 3.6 + 1.4 * np.sin(q)) for q in np.linspace(np.pi / 2, -np.pi / 2, 24)]
    G = [[L((0, 0), (0, H)), L((0, 2.5), (W_, 2.5)), L((W_, 0), (W_, H))], [Oh],
         [L((0, 0), (0, H), *bowl, (0, 2.2)), L((2.0, 2.2), (W_, 0))], [L((W_ / 2, 0), (W_ / 2, H))],
         [L((0, H), (W_, H), (0, 0), (W_, 0))], [Oh], [L((0, 0), (0, H), (W_, 0), (W_, H))]]
    return [q + [x0 + i * adv, y] for i, gl in enumerate(G) for q in gl]


def piece():
    black, red, orange = [], [], []
    ages = AGE * np.arange(1, N + 1) / N
    body = polar(RS, np.array([A_NOW]))[0]
    al, fr = fronts(ages); caught = al <= AC
    for k, (r, phi, alive) in enumerate(fr):
        a = A_NOW - OMEGA * ages[k]
        up, dn = polar(r, a + phi), polar(r, a - phi)
        o = np.vstack([up[~caught], dn[~caught][::-1][1:]])
        orange += [w for w in hide(o, body, BR) if length([w]) > 1]
        for side in (up, dn):                                # each half of the captured part: critical ray -> horizon
            i = np.flatnonzero(caught & alive)[::-1]
            if r[i].min() > 2: continue
            for q in cut(side[i], 2 * M, False): red += [w for w in hide(q, body, BR) if length([w]) > 1]
        if r[caught & alive].min() > 2:                      # not yet at the horizon: one whole arc
            i = np.flatnonzero(caught); red += [w for w in hide(np.vstack([up[i][::-1], dn[i][1:]]), body, BR) if length([w]) > 1]
    orange = [w for q in orange for w in under(q, (BAND - 1) * 0.25) if length([w]) > 1]
    print("oldest box", o.min(0).round(1), o.max(0).round(1))
    i = np.flatnonzero(alive); edge = np.vstack([up[i], dn[i][::-1]])
    lit = MPath(np.vstack([edge, edge[:1]]))
    # the hole: one solid disc
    black += [circle(C, x, 2.4 * j, 2.4 * j + 2 * np.pi) for j, x in enumerate(np.arange(2 * M, 0.2, -PITCH))]
    # the orbits: matter can circle only outside r = 3M; rings from there to 6M, equal steps of orbital period apart
    lev = np.linspace(3 ** 1.5, 6 ** 1.5, ORBITS)[:-2] ** (2 / 3)
    print("orbit pitch mm", np.diff(lev * M).round(2))
    for x in lev:
        a = np.linspace(0, 2 * np.pi, 9000) + A_NOW; q = C + x * M * np.column_stack([np.cos(a), np.sin(a)])
        black += [w for w in split(q, ~lit.contains_points(q)) if length([w]) > 1]
    for j in range(BAND):
        x = RS * M + (j - (BAND - 1) / 2) * 0.5; g = BR / x
        black.append(circle(C, x, A_NOW + g, A_NOW + 2 * np.pi - g))
    black += [circle(body, x) for x in np.arange(BR, 0.2, -PITCH)]
    black += title(206.0, 266.98, 0.1)
    return {"layers": [("light that escapes", ORANGE, orange), ("light swallowed", CRIMSON, red),
                       ("mass", BLACK, black)], "bounds": (0, 0, 267, 180)}
