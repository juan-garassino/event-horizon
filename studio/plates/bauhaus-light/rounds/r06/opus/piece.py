"""BAUHAUS LIGHT r06: STAR AND HOLE. Light spreads from the heart of a star and drains into the heart of a hole. Red
falls in and goes on inside, in black, to r = 0; blue gets away and lands on the circle r = 6M, where it piles up as a
flame whose height is the brightness; the critical ray closes into the ring at 3M. M = 1, 10 mm per M, hole at 0."""
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq
from scipy.spatial import cKDTree
from lens import *
from forms import *

BC = 3 * np.sqrt(3)
MM = 0.1                                              # one paper millimetre in units of M
X0, X1, Y0, Y1 = -17.7, 9.0, -9.0, 9.0
STAR = 4.0                                            # the star's radius: twice the hole's
L = np.array([X0 + STAR, Y0 + STAR])
D = np.hypot(*L); AZ = np.arctan2(L[1], L[0])         # its distance and azimuth seen from the hole
WALL = 6.0                                            # the circle where the light that gets away is weighed
TALL = 3.0                                            # height of the flame at its brightest
N = 480; STEP = 2 * np.pi / N                         # one ray every 0.52 mm of the star's edge, all the way round
PEN = 0.12 * MM
K = 0.52 * MM                                         # the critical light is three strokes, 0.52 mm apart
SEP, RIM = 0.44 * MM, 120                       # inside the hole: closest approach, strokes at the rim
FL = 0.56 * MM                                        # pitch of the flame's strokes
F = np.sqrt(1 - 2 / D)
b_of = lambda a: D * np.sin(a) / F                    # impact parameter of light leaving at angle a off the axis
a_of = lambda b: np.arcsin(b * F / D)
AC, AG = a_of(BC), a_of(WALL / np.sqrt(1 - 2 / WALL)) # critical light; light that only grazes the wall


# ---------------------------------------------------------------- physics
def polar(r, phi, s=1):
    """phi: angle swept since the star; s = +1 passes over the hole, -1 under it."""
    t = AZ - s * phi
    return np.column_stack([r * np.cos(t), r * np.sin(t)])


def ray(a):
    """Null geodesic from the star, u'' + u = 3u^2; ends on the horizon or far away. Returns swept angle and radius."""
    b = abs(b_of(a))
    out, fall = (lambda p, y: y[0] - 0.05), (lambda p, y: y[0] - 0.5)
    out.terminal = fall.terminal = True; out.direction = -1
    sol = solve_ivp(lambda p, y: [y[1], 3 * y[0] ** 2 - y[0]], (0, 25), [1 / D, np.sqrt(1 / b**2 - 1 / D**2 + 2 / D**3)],
                    method="DOP853", rtol=1e-11, atol=1e-13, events=[out, fall], dense_output=True)
    p = np.linspace(0, sol.t[-1], 4000)
    return p, 1 / sol.sol(p)[0]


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


def landing(p, r):
    """Swept angle where an escaping ray comes back out through the wall."""
    i = np.argmin(r); j = i + np.argmax(r[i:] > WALL)
    return p[j - 1] + (WALL - r[j - 1]) / (r[j] - r[j - 1]) * (p[j] - p[j - 1])


def r_crit(p):
    return 1 / (-1 / 6 + 0.5 * np.tanh(p / 2 + np.arctanh(1 / np.sqrt(3))) ** 2)


def critical_band():
    """The critical ray as three strokes. They swing into the ring at 3M and go once round; coming back under the
    arriving band, the outer and the middle stroke each run into its inner edge, and that edge closes onto itself."""
    p0 = brentq(lambda p: r_crit(p) - D, 1e-3, 1.0)
    p = np.linspace(p0, p0 + 14, 60000); r = r_crit(p); mid = polar(r, p - p0); h = r - 3
    t = np.gradient(mid, axis=0); t /= np.hypot(*t.T)[:, None]; nrm = np.column_stack([-t[:, 1], t[:, 0]])
    away = np.hypot(*(mid - L).T) > STAR; out = []
    for k, stop in ((1, 2 * K + PEN), (0, K + PEN), (-1, 0.05 * MM)):
        end = np.argmax(h < stop) + int(2 * np.pi / (p[1] - p[0]))
        out.append((mid + nrm * k * K)[away & (np.arange(len(p)) <= end)])
    return out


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


off_star = lambda q: np.hypot(q[:, 0] - L[0], q[:, 1] - L[1]) - STAR


def ring(c, r):
    t = np.linspace(0, 2 * np.pi, 721)
    return np.column_stack([c[0] + r * np.cos(t), c[1] + r * np.sin(t)])


# ---------------------------------------------------------------- the inside of the hole
def iris(angles, seam):
    """Captured light from r = 2M to r = 0, in the order given. A stroke ends at the singularity or where it runs into
    a neighbour; every stroke starts on the horizon and none starts inside."""
    kept, pts = [], []
    for a, phi in [seam] + angles:
        q = densify(inside(a, phi), 0.01)
        if pts:
            hit = cKDTree(np.vstack(pts)).query(q)[0] < SEP
            if hit.any(): q = q[:np.argmax(hit)]
        if len(q) < 25: continue
        kept.append(q); pts.append(q)
    return kept


def flame():
    """Brightness of the wall, dalpha/dphi: light per length of wall, for every escaping ray. Zero at the grazing ray
    and dying away exponentially towards the critical one, so the form closes to a point at both ends."""
    x = np.linspace(0, 1, 260)[1:-1]
    a = np.sort(np.r_[AC + (AG - AC) * x**2 * (3 - 2 * x), AC + (AG - AC) * np.geomspace(1e-5, 1e-2, 60)])
    ph = np.array([landing(*ray(v)) for v in a])
    lum = np.abs(np.gradient(a, ph))
    ph, lum = ph[:-4], lum[:-4]                                          # one-sided differences at the very end
    p, r = ray(AG); graze = p[np.argmin(r)]
    return np.r_[graze, ph[::-1]], np.r_[0, lum[::-1] / lum.max()]


def piece():
    ks = np.arange(2, N)
    up = AC - ks * STEP; up = up[up > 1e-3]
    last = sweep(up[0])                                                  # the highest red ray lands here ...
    low = brentq(lambda a: sweep(-a) - (2 * np.pi - last - 0.10), 0.01, AC - 1e-3)
    dn = up[-1] - STEP * np.arange(1, N); dn = dn[dn > -low]             # ... and the lowest just meets it
    reds = np.r_[up, dn]; reds = reds[np.abs(reds) > 1e-5]
    red, land = [], {}
    for a in reds:
        p, r = ray(a); land[a] = p[-1]; red += cut(polar(r, p, np.sign(a)), off_star)

    # blue: every ray to the wall; the flame stands on it
    ph, lum = flame(); top = lambda p: WALL + TALL * np.interp(p, ph, lum)
    blue = []
    for a in AC + STEP * np.arange(2, N):
        if a >= AG: break
        p, r = ray(a); e = landing(p, r); i = p < e
        blue += cut(polar(np.r_[r[i], WALL], np.r_[p[i], e]), off_star)
    nblue = len(blue)
    p0, pk = ph[0], ph[np.argmax(lum)]                                   # it leaves the wall at the grazing ray ...
    p, r = ray(reds.min()); behind = lambda q: np.interp(-q, -r, p)      # ... and goes behind the falling light:
    p1 = brentq(lambda q: q - 2 * np.pi + behind(top(q)), pk, ph[-1])    # its last strokes end on the lowest red ray
    for j, q in enumerate(np.arange(p0 + FL / WALL, p1, FL / WALL)):
        r0 = WALL if q < 2 * np.pi - behind(WALL) else brentq(lambda v: q - 2 * np.pi + behind(v), WALL, top(q))
        if top(q) - r0 > 0.2 * MM: blue.append(polar(np.array([r0, top(q)])[::1 if j % 2 else -1], np.full(2, q)))
    print("red", len(reds), "blue", nblue, "flame deg", np.degrees(AZ - np.array([p0, pk, p1])) % 360, "last", np.degrees(last))

    # inside the hole: equal gaps between the rays as they cross the horizon, coarse levels first, so that they thin
    # out by halves
    signed = lambda a: np.sign(a) * sweep(a)
    ts = np.r_[np.linspace(reds.min(), -1e-4, 150), np.linspace(1e-4, AC - 2 * STEP, 150)]; ws = np.array([signed(t) for t in ts])
    lean = 2 / np.sqrt(4 + b_of(ts) ** 2)                                # sine of the angle between ray and horizon
    g = np.r_[0, np.cumsum((lean[1:] + lean[:-1]) * np.diff(ws))]        # distance across the rays, along the horizon
    m = RIM
    j = np.arange(1, m); lev = np.array([(int(v) & -int(v)) for v in j])
    fill = []
    for v in j[np.argsort(-lev, kind="stable")]:
        a = np.interp(g[-1] * v / m, g, ts); a = a if abs(a) > 1e-4 else 1e-4
        fill.append((a, sweep(a)))
    hole = iris(fill, (reds.min(), land[reds.min()]))

    black = hole + [ring((0, 0), 2.0)] + critical_band()
    # the star: light runs straight out from the core; the number of rays doubles at each drawn shell
    axis = AZ + np.pi
    kred = int(round((AC - reds.min()) / STEP)); kblue = nblue + 1       # the fan keeps its colours down to the core
    for k in range(-N // 2, N // 2, 2):
        t = axis + AC + k * STEP; u = np.array([np.cos(t), np.sin(t)])
        pen = blue if 0 < k <= kblue else red if -kred <= k < 0 else black
        pen.append(np.array([L + u * (STAR / 4 if k % 4 == 0 else STAR / 2), L + u * STAR]))
    black += [ring(L, STAR), ring(L, STAR / 2), ring(L, STAR / 4)]
    e = 0.005
    return {"layers": [("falls in", RED, red), ("gets away", BLUE, blue), ("star, hole, critical ray", BLACK, black)],
            "bounds": (X0 - e * 1.483, Y0 - e, X1 + e * 1.483, Y1 + e)}
