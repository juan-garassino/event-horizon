"""HORIZON, science poster, round 5: light falls in. World units are sheet mm (0..267, 0..180).
A body on the last stable orbit (r = 6M) flashes. Each curve is where one flash has got to, now, in horizon-penetrating
(ingoing Eddington-Finkelstein) time T = t + 2M ln(r/2M - 1), so light crosses the horizon smoothly and ends at r = 0.
Orange = light outside r = 2M, crimson = the same fronts inside it. Black = matter, orbits, and dark no flash has reached."""
from lens import *
from forms import *

CRIMSON, ORANGE = "#b5122f", "#ee7a10"
M = 14.8
C = np.array([88.85, 88.9])                 # the hole
RS, A_NOW, OMEGA = 6.0, np.radians(34.0), 6.0 ** -1.5    # the body: last stable orbit, where it is now, its exact rate
AGE, N, RAMP = 7.4, 38, 1.25               # age of the oldest flash (M), number of flashes, spacing ramp
SUB = 2                                    # inside the horizon each interval is drawn in this many steps
BR, PITCH = 5.2, 0.53                       # body's drawn radius, pitch of the solids
CELL = 0.34                                # radius (M) of the open cell that marks the singularity


def polar(r, phi):
    return C + M * np.column_stack([r * np.cos(phi), r * np.sin(phi)])


def circle(c, r, a0=0.0, a1=2 * np.pi):
    a = np.linspace(a0, a1, max(int(abs(a1 - a0) * r / 0.25), 24))
    return np.asarray(c) + r * np.column_stack([np.cos(a), np.sin(a)])


def fronts(ages, dt=0.004):
    """Exact null geodesics from (RS, 0) in every direction, RK4 in ingoing Eddington-Finkelstein time.
    p = dr/dl, p^2 = 1 - b^2 (1 - 2/r) / r^2, dT/dl = (1 + 2/r + 4 b^2 / r^4) / (1 - 2 p / r): regular at r = 2."""
    ac = np.arcsin(BC * np.sqrt(1 - 2 / RS) / RS); e = np.geomspace(1e-7, 1, 900)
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
    return out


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
    ages = AGE * (np.arange(1, N * SUB + 1) / (N * SUB)) ** RAMP
    body = polar(RS, np.array([A_NOW]))[0]
    for k, (r, phi, alive) in enumerate(fronts(ages)):
        main = (k + 1) % SUB == 0
        if not main and r[alive].min() > 2: continue           # half steps are drawn only inside the horizon
        a = A_NOW - OMEGA * ages[k]; r, phi = r[alive], phi[alive]
        whole = np.vstack([polar(r, a + phi), polar(r, a - phi)[::-1][1:]])     # one closed front, or both ends at r = 0
        whole = densify(whole, 0.08); deep = (N * SUB - 1 - k) % 4 == 0
        parts = cut(whole, 1.6 if deep else CELL * M, False)            # every fourth runs on to the singularity's mark
        for q in parts:
            if main:
                for s in cut(q, 2 * M, False):
                    seen = hide(s, body, BR)
                    if length(seen) > 0.6 * length([s]): orange += [w for w in seen if length([w]) > 1]
            red += [w for w in cut(q, 2 * M, True) if length([w]) > 8]
        if k == N * SUB - 1:
            print("oldest box", whole.min(0).round(1), whole.max(0).round(1)); inner = [w for q in parts for w in cut(q, 2 * M, True)]
    print("inner parts of the oldest front", len(inner))
    # the unlit part of the hole: rings of constant r, each running from one side of the oldest front to the other
    lit = MPath(np.vstack([whole, whole[:1]])); k = 0
    for x in np.arange(2 * M, CELL * M + 0.4, -PITCH):
        a = np.linspace(0, 2 * np.pi, 7200); q = circle(C, x)
        q = C + x * np.column_stack([np.cos(a + A_NOW), np.sin(a + A_NOW)])
        for w in split(q, ~lit.contains_points(q)):
            if length([w]) > 0.6: black.append(w[::-1] if k % 2 else w); k += 1
    black.append(circle(C, CELL * M))                          # the core ring, on which the other fronts rest
    black[0] = circle(C, 2 * M)                                # the horizon itself, whole
    black += [circle(C, x) for x in (0.4, 0.9, 1.4)]
    black += [circle(C, 3 * M)]                                # photon sphere, whole
    g = BR / (RS * M); black.append(circle(C, RS * M, A_NOW + g, A_NOW + 2 * np.pi - g))
    s = np.linspace(0, 1, 400); a = A_NOW - g - (1 - s) * (OMEGA * AGE - g)      # the way it has come since the oldest flash
    for sg in (-1, 1):
        d = RS * M + sg * 1.3 * s; black.append(C + np.column_stack([d * np.cos(a), d * np.sin(a)]))
    black += [circle(body, x) for x in np.arange(BR, 0.3, -PITCH)]
    black += title(206.0, 266.98, 0.1)
    return {"layers": [("light outside the horizon", ORANGE, orange), ("light inside", CRIMSON, red),
                       ("mass", BLACK, black)], "bounds": (0, 0, 267, 180)}
