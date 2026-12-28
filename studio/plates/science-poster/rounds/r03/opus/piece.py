"""HORIZON, science poster, round 3. World units are sheet millimetres (0..267, 0..180); 1 M = 17 mm.
Nothing is trimmed by the page: every line starts and ends on a form. Black = mass, crimson = lines of sight that
end in the hole, orange = the one line between falling and escaping."""
from lens import *
from forms import *
from scipy.integrate import cumulative_simpson

CRIMSON, ORANGE = "#b5122f", "#ee7a10"
M = 17.0
C = np.array([102.0, 124.0])               # singularity: 0.382 of the width, 0.69 of the height
PITCH = 0.55
PITCH_H = 0.52                             # the hole is the darkest form
N = 60                                     # ray k has b = k/N * 3 sqrt 3 M; ray N is the critical one
DB = BC / N
K_BODY, HALF = 48, 6                       # the body fills the gap between rays K_BODY +- HALF
INNER = (0, 11, 22, 32, 41)                # rays followed inside the horizon to r = 0
CORE = 3.0
XB, X1 = 260.4, 266.98                     # the plate (solid bar): left and right edge
A0, SWEEP = np.radians(245.5), np.radians(36.6)   # disk sector: starting radius, angle swept at 6M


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
    if b == 0: return np.array([[XB, C[1]], [C[0] + 2 * M, C[1]]])
    u, phi = captured(b); p = polar(1 / u[1:], -phi[1:])
    i = np.flatnonzero(p[:, 0] > XB)[-1]
    t = (XB - p[i, 0]) / (p[i + 1, 0] - p[i, 0])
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
    print("landing angles deg", [round(np.degrees(captured(k * DB)[1][-1]), 1) for k in INNER + (43, 53, 57, 58, 59)])

    # 1. lines of sight, evenly spaced on the plate
    red += [until_disc(p, body, BR) for p in rays]

    # 2. the horizon r = 2M: solid disc, parted along five of the rays, which run on to r = 0
    rr = np.linspace(2 * M + 1.5, 0.9, 3000); paths = []
    for k in INNER:
        q = polar(rr / M, ray_angle_inside(k * DB, rr / M)); paths.append(q)
        red.append(q[(rr <= 2 * M) & (rr >= 1.9)])
    half = lambda r: 0.5 + 0.55 * np.clip(r / (2 * M), 0, 1)
    trees = [cKDTree(densify(q, 0.03)) for q in paths]
    free = lambda p, skip=None, gap=0.0: np.all([t.query(p)[0] >= gap + half(np.hypot(*(p - C).T)) for j, t in enumerate(trees) if j != skip], axis=0)
    on = lambda p: (np.hypot(*(p - C).T) <= 2 * M) & (np.hypot(*(p - C).T) >= CORE)
    for r in np.arange(2 * M, CORE, -PITCH_H):
        s = densify(circle(C, r), 0.04); ok = free(s, gap=0.24)
        j = int(np.argmin(ok)); s, ok = np.roll(s[:-1], -j, 0), np.roll(ok[:-1], -j)
        black += [q for q in split(s, ok) if length([q]) > 1.0]
    for j, q in enumerate(paths):
        t = np.gradient(q, axis=0); t /= np.hypot(*t.T)[:, None]; nrm = np.column_stack([-t[:, 1], t[:, 0]])
        for sg in (1, -1):
            e = densify(q + sg * half(rr)[:, None] * nrm, 0.04)
            black += [x for x in split(e, free(e, j, 0.2) & on(e)) if length([x]) > 1.0]
    black += [circle(C, r) for r in (0.5, 1.0, 1.5)]

    # 3. the critical ray b = 3 sqrt 3 M, exact: winds onto r = 3M and melts into its own first turn
    p0 = np.arctanh(np.sqrt(1 / 3)); phi = np.linspace(0.02, 3.64 * np.pi, 12000)
    q = polar(1 / (-1 / 6 + 0.5 * np.tanh(phi / 2 + p0) ** 2), -phi)
    i = np.flatnonzero(q[:, 0] > XB)[-1]; w = (XB - q[i, 0]) / (q[i + 1, 0] - q[i, 0])
    q = np.vstack([q[i] + w * (q[i + 1] - q[i]), q[i + 1:]]); ycrit = q[0, 1]
    t = np.gradient(q, axis=0); t /= np.hypot(*t.T)[:, None]; nrm = np.column_stack([-t[:, 1], t[:, 0]])
    W2 = 0.24; passes = []   # two passes; on the second turn each
    side = 1 if np.hypot(*(q[-1] + nrm[-1] - C)) < np.hypot(*(q[-1] - C)) else -1   # ends where it meets the first
    ph = phi[-len(q):]; m1, m0 = np.searchsorted(ph, np.radians([320, 480])); inner = cKDTree((q + side * W2 * nrm)[:m1])
    for sg in (side, -side):
        e = q + sg * W2 * nrm; d = inner.query(e)[0]
        stop = m0 + int(np.argmax(d[m0:] < 0.46)) if (d[m0:] < 0.46).any() else len(e)
        passes.append(e[:stop]); print("critical pass ends at", round(np.degrees(ph[stop - 1]), 1), "deg")
    orange += [passes[0], passes[1][::-1]]
    print("critical ray: top", q[:, 1].max(), "left", q[:, 0].min(), "at plate y", ycrit)

    # 4. the plate: solid where the sight line ends in the hole, open where it ends on the body
    ya, yb = [np.mean([rays[k][0, 1], rays[k + 1][0, 1]]) for k in (K_BODY - HALF, K_BODY + HALF - 1)]
    for hi, lo in ((C[1], ya), (yb, ycrit)):
        for n, x in enumerate(np.linspace(XB, X1, 13)):
            s = np.array([[x, lo], [x, hi]]); black.append(s[::-1] if n % 2 else s)
        black += [np.array([[XB, y], [X1, y]]) for y in (lo, hi)]
    black += [np.array([[x, yb], [x, ya]]) for x in (XB, X1)]

    # 5. the disk from 6M to 8M: arcs as dense as its flux, each as long as its gas travels in one same time
    om = lambda r: r ** -1.5; T = SWEEP / om(6.0); R0, R1 = 6.0, 8.0
    r = np.linspace(R0 + 1e-6, R1, 4000); F = np.nan_to_num(flux_observed_vec(r, 1.0, np.ones_like(r)))
    cum = cumulative_simpson(F, x=r, initial=0); per = F[-1] * 0.66 / M      # one line per 0.66 mm at 8M
    lines = np.interp(np.arange(cum[-1], 0, -per), cum, r)
    print("disk lines", len(lines), "T", T, "spacing mm", np.round(-np.diff(lines) * M, 2))
    for n, x in enumerate(lines):
        e = 0.0 if n == 0 else 0.22 / (x * M)
        s = circle(C, x * M, A0 - e, A0 - T * om(x) + e); black.append(s[::-1] if n % 2 else s)
    x = np.linspace(R0, R1, 200)
    black += [polar(x, np.full_like(x, A0)), polar(x, A0 - T * om(x))]

    # 6. innermost stable orbit r = 6M: from the body, forward to the front of the disk whose inner edge it is
    g = 2 * np.arcsin(BR / (12 * M))
    black.append(circle(C, 6 * M, ang + 2 * np.pi - g, A0 - SWEEP))
    black += [circle(body, x) for x in np.arange(BR, 0.4, -PITCH)]

    # 7. title, single stroke capitals, justified to the footer column
    H, W_, base = 5.0, 3.8, 0.1; X0 = body[0]; adv = (X1 - X0 - W_) / 6
    L = lambda *p: np.array(p, float)
    t = np.linspace(0, 2 * np.pi, 60); Oh = lambda: np.column_stack([1.9 + 2.5 * np.cos(t), 2.5 + 2.5 * np.sin(t)])
    bowl = [(2.4 + 1.4 * np.cos(q), 3.6 + 1.4 * np.sin(q)) for q in np.linspace(np.pi / 2, -np.pi / 2, 24)]
    G = [[L((0, 0), (0, H)), L((0, 2.5), (W_, 2.5)), L((W_, 0), (W_, H))], [Oh()],
         [L((0, 0), (0, H), *bowl, (0, 2.2)), L((2.0, 2.2), (W_, 0))], [L((W_ / 2, 0), (W_ / 2, H))],
         [L((0, H), (W_, H), (0, 0), (W_, 0))], [Oh()], [L((0, 0), (0, H), (W_, 0), (W_, H))]]
    for i, gl in enumerate(G): black += [s + [X0 + i * adv, base] for s in gl]
    return {"layers": [("sight lines into the hole", CRIMSON, red), ("the critical ray", ORANGE, orange),
                       ("mass, disk, plate", BLACK, black)], "bounds": (0, 0, 267, 180)}
