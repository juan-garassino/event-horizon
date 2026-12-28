"""HORIZON, science poster, round 2. World units are sheet millimetres (0..267, 0..180); 1 M = 22 mm.
A cut through the hole: an evenly spaced beam enters from the right; what is captured, what just is not, and one
body standing in the light. Black = mass, crimson = light that falls in, orange = light on the edge of falling."""
from lens import *
from forms import *
from scipy.integrate import cumulative_simpson

CRIMSON, ORANGE = "#b5122f", "#ee7a10"
M = 22.0
C = np.array([83.3, 143.3])                # singularity
PITCH = 0.55
N = 74                                     # beam divided evenly: ray k has b = k/N * 3 sqrt 3 M; ray N is the critical one
DB = BC / N
K_BODY, HALF = 52, 6                       # the body is centred on ray K_BODY and just clears rays K_BODY +- HALF
INNER = (0, 15, 29, 42, 59, 65, 70)        # rays followed inside the horizon to r = 0
CORE = 3.3
X0, X1 = 145.3, 266.9                      # footer column
S = (X1 - X0) / 30.0                       # footer scale: r = 0..30 M


def polar(r, phi):
    return C + M * np.column_stack([r * np.cos(phi), r * np.sin(phi)])


def circle(c, r, a0=0.0, a1=2 * np.pi):
    a = np.linspace(a0, a1, max(int(abs(a1 - a0) * r / 0.3), 24))
    return np.asarray(c) + r * np.column_stack([np.cos(a), np.sin(a)])


def captured(b, u1=0.5, n=8001):
    """Exact null geodesic (du/dphi)^2 = 1/b^2 - u^2 (1 - 2u) from infinity to u1 (b < 3 sqrt 3)."""
    s = np.linspace(0, 1, n); u = u1 * (s if u1 <= 0.5 else s**2)
    f = 1 / np.sqrt(1 / b**2 - u**2 * (1 - 2 * u))
    return u, cumulative_simpson(f * (u1 if u1 <= 0.5 else 2 * u1 * s), x=s, initial=0)


def ray(b):
    if b == 0: return np.array([[267.0, C[1]], [C[0] + 2 * M, C[1]]])
    u, phi = captured(b); p = polar(1 / u[1:], -phi[1:])
    i = np.flatnonzero(p[:, 0] > 267.0)[-1]
    t = (267.0 - p[i, 0]) / (p[i + 1, 0] - p[i, 0])
    return np.vstack([p[i] + t * (p[i + 1] - p[i]), p[i + 1:]])


def ray_angle_inside(b, r):
    """Direction of the infalling ray b at radius r <= 2M (r in M)."""
    if b == 0: return np.zeros_like(r)
    u, phi = captured(b, 40.0, 40001)
    return -np.interp(1 / r, u, phi)


def until_disc(p, c, r):
    q = densify(p, 0.05); d = np.hypot(*(q - c).T) - r; hit = np.flatnonzero(d < 0)
    if not len(hit): return p
    i = hit[0]; t = d[i - 1] / (d[i - 1] - d[i])
    return np.vstack([q[:i], q[i - 1] + t * (q[i] - q[i - 1])])


def piece():
    black, red, orange = [], [], []
    rays = [ray(k * DB) for k in range(N)]

    # the body: on r = 6M where ray K_BODY crosses it, as large as the gap between rays K +- HALF
    u, phi = captured(K_BODY * DB)
    ang = -np.interp(1 / 6, u, phi); body = polar(np.array([6.0]), np.array([ang]))[0]
    clear = [np.hypot(*(densify(rays[k], 0.05) - body).T).min() for k in (K_BODY - HALF, K_BODY + HALF)]
    BR = min(clear) - 0.45
    print("body", body, "angle", np.degrees(ang), "radius", BR, "clearances", clear)

    # 1. captured light, evenly spaced far away
    red += [until_disc(p, body, BR) for p in rays]
    print("last landing angles / pi", [round(captured(k * DB)[1][-1] / np.pi, 2) for k in (K_BODY, 60, 70, 73)])

    # 2. the horizon r = 2M: solid disc, parted along a few of the rays, which run on to r = 0
    rr = np.linspace(2 * M + 1.5, 0.9, 3000); paths = []
    for k in INNER:                                                   # a little of the outer ray, then the inside
        q = polar(rr / M, ray_angle_inside(k * DB, rr / M)); paths.append(q)
        red.append(q[(rr <= 2 * M) & (rr >= 1.9)])
    half = lambda r: 0.55 + 0.45 * np.clip(r / (2 * M), 0, 1)         # half width of a parting, mm
    trees = [cKDTree(densify(q, 0.03)) for q in paths]
    free = lambda p, skip=None, gap=0.0: np.all([t.query(p)[0] >= gap + half(np.hypot(*(p - C).T)) for j, t in enumerate(trees) if j != skip], axis=0)
    on = lambda p: (np.hypot(*(p - C).T) <= 2 * M) & (np.hypot(*(p - C).T) >= CORE)
    for n, r in enumerate(np.arange(2 * M, CORE, -PITCH)):
        s = circle(C, r, 0, 2 * np.pi); s = densify(s, 0.04); ok = free(s, gap=0.24) & (s[:, 1] < 179.8)   # ring ends rest against the bank
        j = int(np.argmin(ok)); s, ok = np.roll(s[:-1], -j, 0), np.roll(ok[:-1], -j)      # start inside a parting
        black += [q for q in split(s, ok) if length([q]) > 1.0]
    for j, q in enumerate(paths):                                     # each parting has its own drawn banks
        t = np.gradient(q, axis=0); t /= np.hypot(*t.T)[:, None]; nrm = np.column_stack([-t[:, 1], t[:, 0]])
        for sg in (1, -1):
            e = densify(q + sg * half(rr)[:, None] * nrm, 0.04)
            black += [x for x in split(e, free(e, j, 0.2) & on(e)) if length([x]) > 1.0]
    top = 179.95; c0 = np.sqrt(4 * M * M - (top - C[1]) ** 2)         # the sheet edge, ruled where it crops the disc
    e = densify(np.array([[C[0] - c0, top], [C[0] + c0, top]]), 0.04); black += split(e, free(e))
    black += [circle(C, r) for r in (0.5, 1.0, 1.5)]

    # 3. the critical ray b = 3 sqrt 3 M, exact: it winds onto the photon sphere r = 3M
    p0 = np.arctanh(np.sqrt(1 / 3)); phi = np.linspace(0.02, 3.4 * np.pi, 8000)
    q = polar(1 / (-1 / 6 + 0.5 * np.tanh(phi / 2 + p0) ** 2), -phi)
    t = np.gradient(q, axis=0); t /= np.hypot(*t.T)[:, None]; nrm = np.column_stack([-t[:, 1], t[:, 0]])
    orange += [q + 0.27 * nrm, (q - 0.27 * nrm)[::-1]]                # one heavy line: two passes 0.54 mm apart

    # 4. innermost stable orbit, r = 6M, and the body on it
    g = 2 * np.arcsin(BR / (12 * M))
    black.append(circle(C, 6 * M, ang + g, ang - g + 2 * np.pi))
    black += [circle(body, r) for r in np.arange(BR, 0.4, -PITCH)]

    # 5. footer: the same section in small, r = 0 at its left edge: horizon, photon sphere, then the disk's flux
    y0 = 0.1; O = np.array([X0, y0])
    black.append(np.array([[X0, y0 + 2 * S], [X0, y0], [X0 + 6 * S + 0.8, y0]]))   # beyond 6M the fill makes its own base
    black += [circle(O, r, 0, np.pi / 2) for r in np.arange(2 * S, 0.6, -PITCH)]
    orange.append(circle(O, 3 * S, 0.02, np.pi / 2))
    r = np.linspace(6.0001, 30, 1200); F = np.nan_to_num(flux_observed_vec(r, 1.0, np.ones_like(r)))
    h = 3 * S * F / F.max(); x = X0 + S * r; print("flux peak r =", r[F.argmax()], "footer mm/M", S)
    black.append(np.column_stack([x, y0 + h]))
    for n, xx in enumerate(np.arange(X0 + 6 * S + 0.8, X1 + 0.01, 0.62)):
        s = np.array([[xx, y0], [xx, y0 + np.interp(xx, x, h)]]); black.append(s[::-1] if n % 2 else s)

    # 6. title, single stroke capitals, justified to the footer column
    H, W_, base = 5.0, 3.8, 16.6; adv = (X1 - X0 - W_) / 6
    L = lambda *p: np.array(p, float)
    t = np.linspace(0, 2 * np.pi, 60); Oh = lambda: np.column_stack([1.9 + 2.5 * np.cos(t), 2.5 + 2.5 * np.sin(t)])
    bowl = [(2.4 + 1.4 * np.cos(q), 3.6 + 1.4 * np.sin(q)) for q in np.linspace(np.pi / 2, -np.pi / 2, 24)]
    G = [[L((0, 0), (0, H)), L((0, 2.5), (W_, 2.5)), L((W_, 0), (W_, H))], [Oh()],
         [L((0, 0), (0, H), *bowl, (0, 2.2)), L((2.0, 2.2), (W_, 0))], [L((W_ / 2, 0), (W_ / 2, H))],
         [L((0, H), (W_, H), (0, 0), (W_, 0))], [Oh()], [L((0, 0), (0, H), (W_, 0), (W_, H))]]
    for i, gl in enumerate(G): black += [s + [X0 + i * adv, base] for s in gl]
    return {"layers": [("light that falls in", CRIMSON, red), ("light on the edge", ORANGE, orange),
                       ("mass and orbits", BLACK, black)], "bounds": (0, 0, 267, 180)}
