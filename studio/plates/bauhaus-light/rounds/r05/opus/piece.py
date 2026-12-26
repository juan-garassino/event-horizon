"""BAUHAUS LIGHT r05: LAMP AND HOLE. A quarter-round lamp in the lower left corner sends one fan of light through its
shutters. Red falls in and goes on inside, in black, to r = 0; blue is thrown round onto a curved screen; the
critical ray joins the circle at 3M. M = 1, 10 mm per M, hole at the origin."""
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq
from scipy.spatial import cKDTree
from lens import *
from forms import *

BC = 3 * np.sqrt(3)
MM = 0.1                                              # one paper millimetre in units of M
X0, X1, Y0, Y1 = -17.7, 9.0, -9.0, 9.0
L = np.array([X0, Y0])                                # the lamp's centre is the sheet's lower left corner
D = np.hypot(*L); AZ = np.arctan2(L[1], L[0])         # its distance and azimuth seen from the hole
LAMP, JAW = 6.0, (6.25, 7.25)                                  # lamp radius = a third of the sheet height; the shutters' radii
SKY, THICK = 8.0, 1.0                                 # round screen
OPEN = 1.0 / 10                                       # 1 mm: shutters and screen, lighter than the hole
K = 0.52 * MM; KS = (-2, -1, 0, 1, 2)                 # critical band
T1, T2 = (0.2, 1.0), (1.0, 2.4)                      # heights above 3M over which it thins 3 -> 1 and 5 -> 3
STEP = 0.52 * MM / LAMP                               # one ray every 0.52 mm of the lamp's edge
SEP, RIM = 0.44 * MM, 0.70 * MM                      # inside the hole: closest approach, pitch of the candidates
F = np.sqrt(1 - 2 / D)
b_of = lambda a: D * np.sin(a) / F                    # impact parameter of light leaving at angle a off the axis
AC = np.arcsin(BC * F / D)                            # the critical angle


# ---------------------------------------------------------------- physics
def polar(r, phi, s):
    """phi: angle swept since the lamp; s = +1 passes over the hole, -1 under it."""
    t = AZ - s * phi
    return np.column_stack([r * np.cos(t), r * np.sin(t)])


def ray(a):
    """Null geodesic from the lamp, u'' + u = 3u^2; ends on the horizon or far away. Returns points and swept angle."""
    s, b = np.sign(a), abs(b_of(a))
    out, fall = (lambda p, y: y[0] - 0.02), (lambda p, y: y[0] - 0.5)
    out.terminal = fall.terminal = True; out.direction = -1
    sol = solve_ivp(lambda p, y: [y[1], 3 * y[0] ** 2 - y[0]], (0, 15), [1 / D, np.sqrt(1 / b**2 - 1 / D**2 + 2 / D**3)],
                    method="DOP853", rtol=1e-11, atol=1e-13, events=[out, fall], dense_output=True)
    p = np.linspace(0, sol.t[-1], 3000)
    return polar(1 / sol.sol(p)[0], p, s), sol.t[-1]


def sweep(a):
    """Swept angle at the horizon, by quadrature (independent of ray)."""
    b = abs(b_of(a))
    return quad(lambda u: 1 / np.sqrt(1 / b**2 - u * u + 2 * u**3), 1 / D, 0.5, limit=300, points=[1 / 3])[0]


def inside(a, phi0):
    """The same geodesic from r = 2M to r = 0: dphi = dr / sqrt(r^4/b^2 - r^2 + 2r), with r = q^2."""
    b = abs(b_of(a)); q = np.linspace(np.sqrt(2), 0, 1500); r = q * q
    f = 2 / np.sqrt(r**3 / b**2 - r + 2)
    phi = phi0 + np.r_[0, np.cumsum((f[1:] + f[:-1]) / 2 * -np.diff(q))]
    return polar(r, phi, np.sign(a))


def r_crit(p):
    return 1 / (-1 / 6 + 0.5 * np.tanh(p / 2 + np.arctanh(1 / np.sqrt(3))) ** 2)


def critical_band():
    """Five strokes along the critical ray, thinning to one as it winds: the outer pair runs into its neighbours, then
    those into the middle one, which alone goes on round and closes into the circle at 3M."""
    p0 = brentq(lambda p: r_crit(p) - D, 1e-3, 1.0)
    p = np.linspace(p0, p0 + 9, 30000); h = r_crit(p) - 3; mid = polar(r_crit(p), p - p0, 1)
    t = np.gradient(mid, axis=0); t /= np.hypot(*t.T)[:, None]
    nrm = np.column_stack([-t[:, 1], t[:, 0]]); ease = lambda x: np.clip(x, 0, 1) ** 2 * (3 - 2 * np.clip(x, 0, 1))
    one, two = ease((h - T1[0]) / (T1[1] - T1[0])), ease((h - T2[0]) / (T2[1] - T2[0])); out = []
    for k in KS:
        o = np.sign(k) * K * (one if abs(k) == 1 else one + two if abs(k) == 2 else 0 * one)
        end = {0: h > 0.006, 1: one > 0.07, 2: two > 0.07}[abs(k)]
        out.append((mid + nrm * o[:, None])[end])
    return out, mid


# ---------------------------------------------------------------- exact edges
def cut(q, f):
    """The runs of q where f > 0, each end bisected onto f = 0."""
    q = densify(q, 0.03); v = f(q); res, cur = [], []
    for i in range(len(q)):
        if i and (v[i] > 0) != (v[i - 1] > 0):
            a, c = (q[i - 1], q[i]) if v[i - 1] > 0 else (q[i], q[i - 1])
            for _ in range(30):
                m = (a + c) / 2
                if f(m[None])[0] > 0: a = m
                else: c = m
            cur.append(a)
            if v[i] <= 0: res.append(np.array(cur)); cur = []
        if v[i] > 0: cur.append(q[i])
    if len(cur) > 1: res.append(np.array(cur))
    return [r for r in res if len(r) > 1]


off_lamp = lambda q: np.hypot(q[:, 0] - L[0], q[:, 1] - L[1]) - LAMP


def arc(c, r, a0, a1):
    t = np.linspace(a0, a1, max(int(abs(a1 - a0) * 120), 24))
    return np.column_stack([c[0] + r * np.cos(t), c[1] + r * np.sin(t)])


def sector(c, ri, ro, a0, a1, n=5):
    """A thick arc: its outline and exact inward offsets, each side its own stroke so that corners stay sharp."""
    out = []
    for i in range(n):
        d = i * OPEN; A, B = ri + d, ro - d
        ta, tb = np.arcsin(d / A), np.arcsin(d / B)
        p, q = arc(c, A, a0 + ta, a1 - ta), arc(c, B, a1 - tb, a0 + tb)
        out += [p, np.vstack([p[-1:], q[:1]]), q, np.vstack([q[-1:], p[:1]])]
    m = (ri + ro) / 2; d = (ro - ri) / 2; t = np.arcsin(d / m)
    return out + [arc(c, m, a0 + t, a1 - t)]


# ---------------------------------------------------------------- the inside of the hole
def iris(angles, seam):
    """Captured light from r = 2M to r = 0, drawn rays first, then the light between them. A stroke ends at the
    singularity or where it runs into a neighbour, and a new one
    starts where neighbours have drawn apart, so the tone stays even; nothing crosses."""
    kept, pts = [], []
    for a, phi in [seam] + angles:
        q = densify(inside(a, phi), 0.01); free = np.ones(len(q), bool)
        if pts:                                                          # stop for good at the seam
            hit = cKDTree(pts[0]).query(q)[0] < SEP
            if hit.any(): q = q[:np.argmax(hit)]
            if len(q) < 12: continue
            free = cKDTree(np.vstack(pts)).query(q)[0] > SEP
        for i, j in runs(free):
            if (j - i) * 0.01 > (0.12 if i == 0 else 0.9): kept.append(q[i:j])
        pts += kept[len(pts):]
    return kept


def piece():
    # light leaving the lamp every 0.56 mm, on both sides of the critical band
    gap = (2 * K + 0.052) / LAMP
    up = AC - gap - STEP * np.arange(200); up = up[up > 1e-3]
    last = sweep(up[0])                                                  # the highest red ray lands here ...
    low = brentq(lambda a: sweep(-a) - (2 * np.pi - last - 0.12), 0.01, AC - 1e-3)
    dn = up[-1] - STEP * np.arange(1, 200); dn = dn[dn > -low]           # ... and the lowest just meets it
    reds = np.r_[up, dn]; reds = reds[np.abs(reds) > 1e-5]
    red, land = [], {}
    for a in reds:
        q, phi = ray(a); land[a] = phi; red += cut(q, off_lamp)

    blue, hits = [], []
    a = AC + gap
    while b_of(a) < 7.72:
        q, _ = ray(a); r = np.hypot(*q.T); i = np.argmin(r); j = i + np.argmax(r[i:] > SKY)
        e = q[j - 1] + (SKY - r[j - 1]) / (r[j] - r[j - 1]) * (q[j] - q[j - 1])
        blue += cut(np.vstack([q[:j], e]), off_lamp); hits.append(np.arctan2(e[1], e[0])); a += STEP
    hits = np.unwrap(hits); top = a - STEP
    print("red", len(reds), "blue", len(hits), "screen deg", np.degrees(hits[[0, -1]]), "rim deg", np.degrees([last, land[reds[-1]]]))

    # inside: subdivide between neighbouring red rays until the rim is evenly dark
    order = sorted(reds); fill = []
    for a0, a1 in zip(order[:-1], order[1:]):
        w0, w1 = np.sign(a0) * land[a0], np.sign(a1) * land[a1]
        if a0 < 0 < a1: w0, w1 = -sweep(a0), sweep(a1)
        n = max(int(abs(w1 - w0) * 2 / RIM), 1)
        ts = np.linspace(a0, a1, 60); ws = np.array([np.sign(t) * sweep(t) for t in ts])
        for j in range(1, 2 * n):                                        # first the even pitch, then its halves
            a = np.interp(w0 + (w1 - w0) * j / (2 * n), ws, ts)
            fill.append((j % 2 + abs(j / (2 * n) - 0.5), (a, sweep(a))))
    fill = [f for _, f in sorted(fill, key=lambda z: z[0])]
    hole = iris([(a, land[a]) for a in reds[:-1]] + fill, (reds[-1], land[reds[-1]]))

    band, mid = critical_band(); tree = cKDTree(mid)
    under = lambda q: tree.query(q)[0] - 2 * K - 0.3 * MM
    full = lambda r: arc((0, 0), r, 0, 2 * np.pi)
    black = hole + [full(2.0), full(3.0)]
    for q in band: black += cut(q, off_lamp)
    black += sector((0, 0), SKY, SKY + THICK, hits[0], hits[-1])
    black += cut(arc((0, 0), SKY, hits[-1], hits[0] + 2 * np.pi), under)
    # the lamp: a third of the sheet high, quarter rings; its shutters leave exactly the fan open
    axis = AZ + np.pi; lo, hi = axis + reds[-1] - STEP, axis + top + 2.2 * STEP
    black += sector(L, *JAW, 0, lo) + sector(L, *JAW, hi, np.pi / 2)
    r = LAMP
    while r > 0.2:                                                       # bright in the middle, darker to the limb
        black.append(arc(L, r, 0, np.pi / 2)); r -= 0.075 + 0.20 * np.sqrt(1 - (r / LAMP) ** 2)
    black += [np.array([L, L + [LAMP, 0]]), np.array([L, L + [0, LAMP]])]
    e = 0.005
    return {"layers": [("falls in", RED, red), ("gets away", BLUE, blue), ("lamp, screen, hole, critical ray", BLACK, black)],
            "bounds": (X0 - e * 1.483, Y0 - e, X1 + e * 1.483, Y1 + e)}
