"""HORIZON, science poster, round 4: one frozen instant of light. World units are sheet mm (0..267, 0..180).
A body circles on the last stable orbit (r = 6M) and flashes at equal ticks. Each closed curve is where one flash has
got to, now (Schwarzschild time). Orange = the part of a front that will escape, crimson = the part that will not.
Crimson fronts slow down and crowd together as they near the horizon; in this time coordinate they never reach it."""
from lens import *
from forms import *

CRIMSON, ORANGE = "#b5122f", "#ee7a10"
M = 12.35
C = np.array([74.4, 82.8])                 # the hole
RS = 6.0                                   # the body's orbit
A_NOW = np.radians(40.0)                   # where the body is now
OMEGA = RS ** -1.5                         # its exact angular speed in Schwarzschild time
TICK, N = 1.36 / M, 78                     # time between flashes (1.36 mm of light travel far away), number of flashes
JOIN = 75                                  # samples (0.12 mm each) over which a front joins its elder
BR = 5.0                                   # body's drawn radius
SHELL = 9                                  # rings in the shell 2M..3M
GAP = 0.50                                 # two fronts nearer than this are drawn as one


def polar(r, phi):
    return C + M * np.column_stack([r * np.cos(phi), r * np.sin(phi)])


def circle(c, r, a0=0.0, a1=2 * np.pi):
    a = np.linspace(a0, a1, max(int(abs(a1 - a0) * r / 0.25), 24))
    return np.asarray(c) + r * np.column_stack([np.cos(a), np.sin(a)])


AC = np.arcsin(BC * np.sqrt(1 - 2 / RS) / RS)     # half-angle of the cone of light the hole will swallow


def directions():
    """Emission angles from the inward direction, 0..pi, crowded about the critical angle where rays part."""
    e = np.geomspace(1e-9, 1, 900)
    lo = AC * (1 - e[::-1]); hi = AC + (np.pi - AC) * e
    return np.r_[np.linspace(0, AC, 700)[:-1], lo, hi, np.linspace(AC, np.pi, 900)[1:]]


def fronts(times, sub=24):
    """Exact null geodesics from (RS, 0), all directions, marched in Schwarzschild time with RK4:
    dr/dt = f p, dp/dt = f b^2 (1/r^3 - 3/r^4), dphi/dt = f b / r^2, f = 1 - 2/r, p^2 = 1 - b^2 f / r^2."""
    al = np.unique(directions()); f0 = 1 - 2 / RS; b = RS * np.sin(al) / np.sqrt(f0)
    y = np.array([np.full_like(al, RS), -np.cos(al), np.zeros_like(al)]); out = []; t = 0.0
    def g(y):
        r, p, _ = y; f = 1 - 2 / r
        return np.array([f * p, f * b**2 * (1 / r**3 - 3 / r**4), f * b / r**2])
    for T in times:
        h = (T - t) / sub
        for _ in range(sub):
            k1 = g(y); k2 = g(y + h / 2 * k1); k3 = g(y + h / 2 * k2); k4 = g(y + h * k3)
            y = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        t = T; out.append(y.copy())
    r, p, _ = y; print("null check", np.abs(p**2 + b**2 * (1 - 2 / r) / r**2 - 1).max(), "max turn deg", np.degrees(y[2].max()))
    return al, out


def even(q, step=0.12):
    return densify(q, step)


def piece():
    black, red, orange = [], [], []
    al, fr = fronts(TICK * np.arange(1, N + 1)); swallowed = al <= AC
    body = polar(RS, np.array([A_NOW]))[0]
    inked = []
    ends = []
    # oldest first, then every 32nd, 16th ... every 2nd front: where fronts crowd, the later ones join the earlier
    for k in sorted(range(1, N + 1), key=lambda k: (k != N, -((N - k) & -(N - k)), N - k)):
        r, _, phi = fr[k - 1]; a = A_NOW - OMEGA * TICK * k
        up, dn = polar(r, a + phi), polar(r, a - phi)
        if np.hypot(*(np.vstack([up, dn]) - body).T).min() < BR + 0.5: continue    # still inside the body
        o = np.vstack([up[~swallowed], dn[~swallowed][::-1][1:]]); orange.append(o)
        i = np.flatnonzero(swallowed)
        whole = even(np.vstack([up[i][::-1], dn[i][1:]])); tree = cKDTree(np.vstack(inked)) if inked else None  # critical edge, hole side, critical edge
        near = np.flatnonzero(tree.query(whole)[0] < GAP) if inked else []
        if not len(near): new = [whole]
        else:
            ends.append(k); new = []
            for h, j in ((whole, near[0]), (whole[::-1], len(whole) - 1 - near[-1])):
                if j < 8: continue
                e = min(j + JOIN, len(h)); f = np.linspace(0, 1, e - j)[:, None]; f = f * f * (3 - 2 * f)
                w = tree.data[tree.query(h[j:e])[1]]          # the last 9 mm lean over and touch: a join, not an end
                new.append(np.vstack([h[:j], (1 - f) * h[j:e] + f * w]))
        new = [q for q in new if length([q]) > 1.0]; red += new; inked += [densify(q, 0.05) for q in new]
        if k == N:
            edge = np.vstack([up, dn[::-1]]); print("oldest front box", edge.min(0).round(1), edge.max(0).round(1), "nearest r", r.min())
    print("body", body.round(1), "critical half angle", np.degrees(AC).round(2), "fronts", len(orange), "frozen", len(ends))

    # the hole: solid, darkest form on the sheet, with the singularity as a point in an open cell
    black += [circle(C, x, 2.4 * j, 2.4 * j + 2 * np.pi) for j, x in enumerate(np.arange(2 * M, 2.4, -0.5))] + [circle(C, x) for x in (0.45, 0.9)]
    # the shell where no light can stay in orbit, 2M to 3M: rings one equal step of radial light travel apart
    # (dr = (1 - 2/r) dt), so they close up on the horizon by themselves; they stop where the light has already come
    tort = lambda r: r + 2 * np.log(r / 2 - 1); fine = np.linspace(2.0001, 3.0, 40000)
    r1 = 2 + 1.35 / M; m = SHELL; levels = np.interp(np.linspace(tort(r1), tort(3.0), m), tort(fine), fine)
    print("shell pitch mm", np.diff(levels * M).round(2))
    lit = MPath(edge)
    for x in levels:
        s = circle(C, x * M, A_NOW, A_NOW + 2 * np.pi); s = densify(s, 0.05)
        black += [q for q in split(s, ~lit.contains_points(s)) if length([q]) > 1.0]
    # the orbit r = 6M, one closed line, and the body on it
    g = BR / (RS * M); black.append(circle(C, RS * M, A_NOW + g, A_NOW + 2 * np.pi - g))
    black += [circle(body, x) for x in np.arange(BR, 0.3, -0.5)]
    # title: single stroke capitals, right aligned
    H, W_ = 5.0, 3.8; X0, X1 = 206.0, 266.98; adv = (X1 - X0 - W_) / 6
    L = lambda *p: np.array(p, float)
    t = np.linspace(0, 2 * np.pi, 60); Oh = np.column_stack([1.9 + 2.5 * np.cos(t), 2.5 + 2.5 * np.sin(t)])
    bowl = [(2.4 + 1.4 * np.cos(q), 3.6 + 1.4 * np.sin(q)) for q in np.linspace(np.pi / 2, -np.pi / 2, 24)]
    G = [[L((0, 0), (0, H)), L((0, 2.5), (W_, 2.5)), L((W_, 0), (W_, H))], [Oh],
         [L((0, 0), (0, H), *bowl, (0, 2.2)), L((2.0, 2.2), (W_, 0))], [L((W_ / 2, 0), (W_ / 2, H))],
         [L((0, H), (W_, H), (0, 0), (W_, 0))], [Oh], [L((0, 0), (0, H), (W_, 0), (W_, H))]]
    for i, gl in enumerate(G): black += [q + [X0 + i * adv, 0.1] for q in gl]
    return {"layers": [("light that will escape", ORANGE, orange), ("light that will not", CRIMSON, red),
                       ("mass", BLACK, black)], "bounds": (0, 0, 267, 180)}
