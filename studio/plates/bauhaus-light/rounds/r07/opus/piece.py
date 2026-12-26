"""BAUHAUS LIGHT r07: STAR AND HOLE. Light leaves a star. Red falls into the hole; blue gets away and lands on the
circle r = 6M, where a crescent stands as high as the light is bright; the bold line between them is the critical ray,
which never decides and closes into the ring at 3M. The hole is filled with the light that leaks off that ring.
M = 1, 10 mm per M, hole at 0."""
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq
from scipy.spatial import cKDTree
from lens import *
from forms import *

BC = 3 * np.sqrt(3)
MM = 0.1                                              # one paper millimetre in units of M
X0, X1, Y0, Y1 = -17.7, 9.0, -9.0, 9.0
STAR = 3.0                                            # the star's radius: that of the ring it feeds
CORE = 0.75                                           # its white heart
L = np.array([-13.7, -5.0])
D = np.hypot(*L); AZ = np.arctan2(L[1], L[0])         # its distance and azimuth seen from the hole
WALL = 6.0                                            # the circle where the light that gets away is weighed
TALL = 3.0                                            # height of the flame at its brightest
N = 354; STEP = 2 * np.pi / N                         # one ray every 0.53 mm of the star's edge
WIDE, JOIN, SUNK = 0.20 * MM, 0.45 * MM, 0.24 * MM    # the critical ray: second pass, where it joins, where it ends
RIM = 96                                              # strokes crossing the horizon
TIP = np.radians(320)                                 # swept angle at which the crescent closes
FL = 0.46 * MM                                        # pitch of the flame's strokes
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


def critical_line():
    """The critical ray, one continuous stroke: from the star's core round the hole, once round the ring at 3M, and on
    until it has sunk into its own track. A second pass one pen width inside makes it bold from the star's rim to where
    the ring comes back under it; there the pass runs into the ring. So no end shows, and the ray thins into the ring."""
    p0 = brentq(lambda p: r_crit(p) - D, 1e-3, 1.0)
    p = np.linspace(p0, p0 + 16, 60000); r = r_crit(p); mid = polar(r, p - p0)
    t = np.gradient(mid, axis=0); t /= np.hypot(*t.T)[:, None]; nrm = np.column_stack([-t[:, 1], t[:, 0]])
    lap = int(2 * np.pi / (p[1] - p[0])); far = np.hypot(*(mid - L).T)
    on, sunk = np.argmax(r - 3 < JOIN), np.argmax(r - 3 < SUNK)
    x = np.clip((p - p[on]) / 0.6 + 1, 0, 1); gap = WIDE + (r[on] - 3 - WIDE) * x * x * (3 - 2 * x)
    side = mid - nrm * gap[:, None] * np.sign(np.sum(nrm * mid, axis=1))[:, None]  # towards the hole
    i = np.arange(sunk + lap); y = np.clip((p[i] - p[sunk + lap]) / 0.50 + 1, 0, 1)
    out = polar(r[i] + (r[np.maximum(i - lap, 0)] - r[i]) * y * y * (3 - 2 * y), p[i] - p0)  # the last half radian sink in
    return [out[np.argmax(far > CORE):], side[np.argmax(far > STAR):on + 1][::-1]]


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


# ---------------------------------------------------------------- the forms
def leak():
    """Light that slips off the ring at 3M falls in from every side with the same b = 3 sqrt(3) M. Crossing the hole its
    paths keep an almost constant distance from each other down to r = 1M; from there they drop out by halves."""
    q = np.linspace(np.sqrt(2), 0, 3000); r = q * q
    f = 2 / np.sqrt(r**3 / BC**2 - r + 2)
    phi = np.r_[0, np.cumsum((f[1:] + f[:-1]) / 2 * -np.diff(q))]
    out = []
    for k in range(RIM):
        lev = (k & -k) if k else RIM                                     # 1, 2, 4 ...: odd strokes stop first
        g = (k // (2 * lev)) * 0.618034 % 1                              # and not all at one radius
        lo, hi = {1: (0.80, 0.97), 2: (0.34, 0.47), 4: (0.17, 0.23), 8: (0.085, 0.11), 16: (0.04, 0.05)}.get(lev, (0, 0))
        i = (r >= lo + (hi - lo) * g) & (r <= 2 - 0.32 * MM)             # they come out just under the horizon
        out.append(polar(r[i], phi[i] + 2 * np.pi * k / RIM)[::1 if k % 2 else -1])
    return out


def flame():
    """Brightness of the wall, dalpha/dphi: light per length of wall, for every escaping ray."""
    x = np.linspace(0, 1, 260)[1:-1]
    a = np.sort(np.r_[AC + (AG - AC) * x**2 * (3 - 2 * x), AC + (AG - AC) * np.geomspace(1e-5, 1e-2, 60)])
    ph = np.array([landing(*ray(v)) for v in a])
    lum = np.abs(np.gradient(a, ph))
    ph, lum = ph[:-4], lum[:-4]                                          # one-sided differences at the very end
    p, r = ray(AG); graze = p[np.argmin(r)]
    return np.r_[graze, ph[::-1]], np.r_[0, lum[::-1] / lum.max()]


def star(kred, kblue):
    """Light straight out from the core, one ray in three, every other one joining further out where there is room.
    The slices that become the red and the blue fan carry their colour from the core."""
    red, blue, black = [], [], []
    for k in range(-N // 2, N // 2):
        pen = blue if 0 < k <= kblue else red if -kred <= k < 0 else black
        if k == 0 or k % 3: continue                                     # k = 0 is the critical ray itself
        t = AZ + np.pi + AC + k * STEP; u = np.array([np.cos(t), np.sin(t)])
        r0 = CORE if k % 6 == 0 else 1.45 + 0.5 * ((k // 6) * 0.618034 % 1)
        pen.append(np.array([L + u * r0, L + u * STAR])[::1 if k % 6 else -1])
    return red, blue, black


def piece():
    # red: from the critical ray down to the one that meets the highest behind the hole
    up = AC - np.arange(1, N) * STEP; up = up[up > 1e-3]
    last = sweep(up[0])
    low = brentq(lambda a: sweep(-a) - (2 * np.pi - last - 0.10), 0.01, AC - 1e-3)
    dn = up[-1] - STEP * np.arange(1, N); dn = dn[dn > -low]
    reds = np.r_[up, dn]; reds = reds[np.abs(reds) > 1e-5]
    red = []
    for a in reds:
        p, r = ray(a); red += cut(polar(r, p, np.sign(a)), off_star)

    # blue: every ray to the wall, and one more, so close to critical that it peels off the bold line
    ph, lum = flame()
    blues = AC + STEP * np.arange(1, N); blues = blues[blues < a_of(BC + 0.97 * (b_of(AG) - BC))]; nblue = len(blues)
    blue = []
    # the crescent: brightness above the level at which it closes. Its first strokes stand on the outermost ray
    floor = np.interp(TIP, ph, lum)
    top = lambda q: WALL + TALL * (np.interp(q, ph, lum) - floor) / (1 - floor)
    p, r = ray(blues[-1]); e = landing(p, r); foot = lambda q: np.interp(q, p, r) if q < e else WALL
    print("outermost: min r", r.min(), "lands", np.degrees(e), "graze", np.degrees(ph[0]), "floor", floor, "red", len(reds), "blue", nblue)
    # one more ray, so close to critical that it peels off the bold line: it lands where the crescent ends
    end = brentq(lambda q: top(q) - WALL - 0.75 * MM, ph[0] + 2, TIP)
    for j, q in enumerate(np.arange(ph[0], end + 1e-9, FL / WALL)):
        if top(q) - foot(q) > 0.05 * MM:
            blue.append(polar(np.array([foot(q), top(q)])[::1 if j % 2 else -1], np.full(2, q)))
    tipray = brentq(lambda a: landing(*ray(a)) - end, AC + 1e-4, AC + STEP)
    c = cKDTree(critical_line()[0])
    for a in np.r_[blues, tipray]:
        p, r = ray(a); e = landing(p, r); i = p < e
        q = polar(np.r_[r[i], WALL], np.r_[p[i], e])
        if a == tipray:
            q = densify(q, 0.005); q = q[np.argmax((c.query(q)[0] > 0.3 * MM) & (off_star(q) > 0)):]
        blue += cut(q, off_star)

    sr, sb, sk = star(int(round((AC - reds.min()) / STEP)), nblue)
    black = leak() + [ring((0, 0), 2.0), *critical_line()] + sk + [ring(L, STAR)]
    e = 0.005
    return {"layers": [("falls in", RED, sr + red), ("gets away", BLUE, sb + blue), ("star, hole, critical ray", BLACK, black)],
            "bounds": (X0 - e * 1.483, Y0 - e, X1 + e * 1.483, Y1 + e)}
