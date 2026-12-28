"""HORIZON, science poster. World units are sheet millimetres (0..267, 0..180); 1 M = 22 mm everywhere.
A cut through the hole: parallel light enters from the right, one orbiting body stands in it."""
from lens import *
from forms import *
from scipy.integrate import cumulative_simpson

CRIMSON, ORANGE = "#b5122f", "#ee7a10"
M = 22.0                                   # mm per M, one scale for the whole sheet
C = np.array([30.0, 122.0])                # singularity
PITCH = 0.55
SLIT = 1.3                                 # half width of the open channel through the disc
CORE = 3.6                                 # radius of the open cell round the singularity
BODY_R, BODY_ANG = 9.0, np.radians(-21.0)  # orbiting body, on r = 6M
STEP = np.radians(2.0)                     # rays land on the horizon this far apart
B_LAST = 4.05                              # last captured ray drawn
FLUX_H = 27.0                              # height of the flux peak


def polar(r, phi):
    return C + M * np.column_stack([r * np.cos(phi), r * np.sin(phi)])


def circle(c, r, a0=0.0, a1=2 * np.pi):
    a = np.linspace(a0, a1, max(int(abs(a1 - a0) * r / 0.4), 24))
    return np.asarray(c) + r * np.column_stack([np.cos(a), np.sin(a)])


def captured(b, n=6001):
    """Exact null geodesic, (du/dphi)^2 = 1/b^2 - u^2 (1 - 2u), from infinity to u = 1/2 (b < 3 sqrt 3)."""
    u = np.linspace(0, 0.5, n)
    return u, cumulative_simpson(1 / np.sqrt(1 / b**2 - u**2 * (1 - 2 * u)), x=u, initial=0)


def ray(b):
    u, phi = captured(b)
    p = polar(1 / u[1:], -phi[1:])
    i = np.flatnonzero(p[:, 0] > 267.0)[-1]
    t = (267.0 - p[i, 0]) / (p[i + 1, 0] - p[i, 0])
    return np.vstack([p[i] + t * (p[i + 1] - p[i]), p[i + 1:]])


def until_disc(p, c, r):
    """Curve up to its first meeting with a disc, end point exact on the edge."""
    q = densify(p, 0.05); d = np.hypot(*(q - c).T) - r; hit = np.flatnonzero(d < 0)
    if not len(hit): return p, False
    i = hit[0]; t = d[i - 1] / (d[i - 1] - d[i])
    return np.vstack([q[:i], q[i - 1] + t * (q[i] - q[i - 1])]), True


def piece():
    body = C + 6 * M * np.array([np.cos(BODY_ANG), np.sin(BODY_ANG)])
    black, red, orange = [], [], []

    # 1. the horizon, r = 2M: solid disc, cropped by the left frame, open channel along the axis
    R = 2 * M
    for k, r in enumerate(np.arange(R, CORE - 0.01, -PITCH)):
        e = np.arcsin(SLIT / r); s = circle(C, r, e, 2 * np.pi - e)
        black.append(s[::-1] if k % 2 else s)
    # the singularity
    black += [circle(C, r) for r in (0.8, 1.35)]
    # ruled edges: both sides of the channel, and the crop at the left frame
    black += [np.array([[C[0] + CORE, C[1] + s * SLIT], [C[0] + R, C[1] + s * SLIT]]) for s in (1, -1)]
    crop = np.sqrt(R**2 - C[0] ** 2)
    black.append(np.array([[0.05, C[1] - crop], [0.05, C[1] + crop]]))

    # 2. captured light: equal steps of landing angle on the horizon, so spacing = bending
    bs = np.linspace(0.02, B_LAST, 160); land = np.array([captured(b, 2001)[1][-1] for b in bs])
    for a in np.arange(STEP, land[-1], STEP):
        p, _ = until_disc(ray(np.interp(a, land, bs)), body, BODY_R)
        red.append(p)
    red.append(np.array([[267.0, C[1]], [C[0] + 1.35, C[1]]]))       # b = 0, through to r = 0

    # 3. the critical ray, b = 3 sqrt 3 M: u = -1/6 + tanh^2(phi/2 + p0)/2; its limit is the photon sphere
    p0 = np.arctanh(np.sqrt(1 / 3)); phi = np.linspace(0.02, 4 * np.pi, 6000)
    c = polar(1 / (-1 / 6 + 0.5 * np.tanh(phi / 2 + p0) ** 2), -phi)
    orange.append(c[phi <= 3 * np.pi])                              # one unbroken ray: it winds down onto r = 3M

    # 4. the disk: Page-Thorne flux against r, standing on the plane, from 6M to the frame
    x = np.arange(C[0] + 6 * M, 267.0, 0.25); rr = (x - C[0]) / M
    F = flux_observed_vec(np.maximum(rr, 6 + 1e-6), 1.0, np.ones_like(rr)); F = np.nan_to_num(F)
    h = FLUX_H * F / F.max(); print("flux peak r =", rr[F.argmax()])
    orange.append(np.column_stack([x, C[1] + h]))
    for k, y in enumerate(np.arange(1.1, FLUX_H - 1.1, 1.1)):       # level lines, both ends on the curve or frame
        up = np.interp(y, h[:F.argmax()], x[:F.argmax()])
        down = 267.0 if h[-1] > y else np.interp(-y, -h[F.argmax():], x[F.argmax():])
        s = np.array([[up, C[1] + y], [down, C[1] + y]]); orange.append(s[::-1] if k % 2 else s)

    # 5. the innermost stable orbit, r = 6M, and the body on it
    g = 2 * np.arcsin(BODY_R / (12 * M))
    black.append(circle(C, 6 * M, BODY_ANG + g, BODY_ANG - g + 2 * np.pi))
    black += [circle(body, r) for r in np.arange(BODY_R, 0.4, -PITCH)]

    # 6. title, single stroke capitals
    H, W_, adv = 5.0, 3.8, 11.0; x0, y0 = 266.8 - 6 * adv - W_, 17.0
    L = lambda *p: np.array(p, float)
    O = lambda: 2.5 + 2.5 * np.column_stack([np.cos(np.linspace(0, 2 * np.pi, 60)), np.sin(np.linspace(0, 2 * np.pi, 60))])
    bowl = [(2.4 + 1.4 * np.cos(t), 3.6 + 1.4 * np.sin(t)) for t in np.linspace(np.pi / 2, -np.pi / 2, 24)]
    G = [[L((0, 0), (0, H)), L((0, 2.5), (W_, 2.5)), L((W_, 0), (W_, H))], [O() - [0.6, 0]],
         [L((0, 0), (0, H), *bowl, (0, 2.2)), L((2.0, 2.2), (W_, 0))], [L((W_ / 2, 0), (W_ / 2, H))],
         [L((0, H), (W_, H), (0, 0), (W_, 0))], [O() - [0.6, 0]], [L((0, 0), (0, H), (W_, 0), (W_, H))]]
    for i, gl in enumerate(G): black += [s + [x0 + i * adv, y0] for s in gl]
    return {"layers": [("light that falls in", CRIMSON, red), ("light that does not", ORANGE, orange),
                       ("mass and orbits", BLACK, black)], "bounds": (0, 0, 267, 180)}
