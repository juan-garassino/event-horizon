"""BAUHAUS SHIFT, r06 opus. World units are millimetres on the 267 x 180 drawing area, origin bottom-left.
Every coloured line is a true shift contour that closes on the disk's inner edge; the two black blades stand on
that edge and on the great circle, so no form ends at a cut."""
import sys
from pathlib import Path
import numpy as np
from matplotlib.path import Path as MPath
from scipy.optimize import brentq
from scipy.spatial import cKDTree
from lens import *
from forms import *
sys.path.insert(0, str(Path(__file__).resolve().parents[4] / "isoredshift" / "data"))
from physics import ExactLens, iso_lines, shift_field, edge_range, one_plus_z

SHEET = (0.0, 0.0, 267.0, 180.0)
INCL = 60                        # degrees from the disk axis
S = 4.6                          # mm per M
C = np.array([115.0, 90.0])      # the hole
STEP_R, STEP_B = 0.0075, 0.005   # equal steps of ln(1+z) in each pen, widened only where lines would come closer than TIGHT
TIGHT_R, TIGHT_B = 0.81, 0.67     # mm; chosen so that the great circle passes between two loops and grazes none
BLUE0, RED0 = -0.139, 0.2125     # first contour drawn on each side; both close on the sheet
EPS, FAN0 = 0.032, 7              # the blades are |ln(1+z)| < EPS, with this many intervals at the inner edge
CORE = 0.55                      # mm, pitch of the rings in hole and body
ORBIT = 90.0                     # mm, orbit of the body: touches the top and the foot of the sheet
HUB = ORBIT - 0.55               # inner line of the circle's double stroke: the blades stand on it
DOT_R, DOT_A = 7.0, np.radians(42)
WAVES = 26                       # wave fan: wavefronts in each quarter


def circle(c, r, a0=0.0, a1=2 * np.pi):
    t = np.linspace(a0, a1, max(int(abs(a1 - a0) * r / 0.3), 24))
    return np.column_stack([c[0] + r * np.cos(t), c[1] + r * np.sin(t)])


def pebble(edge_r, c, pitch):
    """Closed rings about c inside the outline edge_r(theta): the outline's own echo, smoother with every step in."""
    th = np.linspace(0, 2 * np.pi, 1441); f = np.fft.rfft(edge_r(th[:-1])); m = f[0].real / 1440; k = np.arange(len(f))
    low = edge_r(th).min(); n = round((0.1 * m + 0.9 * low) / pitch); out = []
    for i in range(n):
        t = 1 - i / (n - 0.1); e = np.fft.irfft(f * np.exp(-(k * 0.9 * (1 - t)) ** 2 / 2), 1440); e = np.r_[e, e[0]]
        out.append(c + (t * e)[:, None] * np.column_stack([np.cos(th), np.sin(th)]))
    return out


def piece():
    L = ExactLens(INCL, wide=True); mm = lambda p: C + S * p
    ang = np.linspace(0, 2 * np.pi, 2881)
    orbit = lambda r, n=0: mm(L.image(n, ang, np.full_like(ang, r)))
    rim = orbit(6.0); inrim = MPath(rim).contains_points; edge = cKDTree(densify(rim, 0.03))
    zmin, zmax = edge_range(L); field = shift_field(L)
    blue, red, black = [], [], []

    # 1. the shift field: contours at one constant step, each a closed petal standing on the inner edge
    def petal(s):
        return mm(max(iso_lines(L, [float(np.exp(s))], field=field)[float(np.exp(s))], key=len))
    for pen, s, top, ds, tight in ((blue, BLUE0, np.log(zmin), -STEP_B, TIGHT_B), (red, RED0, np.log(zmax), STEP_R, TIGHT_R)):
        used = []; q = petal(s)
        while True:
            pen.append(q if len(pen) % 2 else q[::-1]); used.append(round(float(s), 4))
            tree = cKDTree(densify(q, 0.05)); room = lambda s: np.percentile(tree.query(densify(petal(s), 0.3))[0], 15) - tight
            end = top - np.sign(ds) * 0.004
            if (end - s) / ds < 1: break
            n = s + ds
            if room(n) < 0:
                if room(end) < 0: break
                n = brentq(room, n, end, xtol=1e-5)
            s, q = n, petal(n)
        print("levels", used, "box", pen[0].min(0), pen[0].max(0))

    # 2. the blades: unshifted light, a fan of constant-shift lines from the inner edge out to the great circle.
    #    On every orbit where the orbital period has doubled (r x 2^(2/3)) the number of lines doubles too.
    absc = lambda s, r: (np.exp(s) * np.sqrt(1 - 3 / r) - 1) * r ** 1.5 / np.sin(L.incl)
    def alpha(s, r, up):                                          # image angle of shift s on orbit r, far (up) or near half
        a0, a1 = (np.pi / 2, 3 * np.pi / 2) if up else (-np.pi / 2, np.pi / 2)
        return brentq(lambda a: L.image(0, np.array([a]), np.array([r]))[0, 0] - absc(s, r), a0, a1)
    at = lambda s, r, up: mm(L.image(0, np.array([alpha(s, r, up)]), np.array([r])))[0]
    reach = lambda s, up: brentq(lambda r: np.hypot(*(at(s, r, up) - C)) - HUB, 15, 60)     # orbit on which shift s meets the circle
    for up in (True, False):
        n = 0
        for gen in range(6):
            r0 = 6.0 * 2 ** (2 * gen / 3); m = FAN0 * 2 ** gen; drawn = 0
            for k in range(m + 1):
                if gen and k % 2 == 0: continue                   # this line already runs from an inner orbit
                e = EPS * (2 * k / m - 1); r1 = reach(e, up)
                if r1 - r0 < 0.5: continue
                q = np.array([at(e, r, up) for r in np.linspace(r0, r1, 160)]); black.append(q[::-1] if n % 2 else q); n += 1; drawn += 1
            if gen and drawn:                                     # the orbit itself, from side to side of the blade
                q = mm(L.image(0, np.linspace(alpha(-EPS, r0, up), alpha(EPS, r0, up), 200), np.full(200, r0)))
                black += split(densify(q, 0.05), np.hypot(*(densify(q, 0.05) - C).T) <= HUB)
            print("blade", up, "orbit", round(r0, 2), "new lines", drawn)
        print("  reaches r =", reach(-EPS, up), reach(EPS, up), at(-EPS, reach(-EPS, up), up), at(EPS, reach(EPS, up), up))

    # 3. the hole: the shadow 3 sqrt 3 M, its foot behind the near side of the disk; closed rings
    black.append(rim); R = BC * S
    b = lambda g: edge.query(g)[0] * np.where(inrim(g), 1, -1)
    low, high = C[1] - brentq(lambda d: b(np.array([C - [0, d]]))[0] - 0.55, 5, 23), C[1] + R - 0.15
    K = np.array([C[0], (low + high) / 2])                        # middle of the visible shadow
    ok = lambda q: (np.hypot(*(q - C).T) < R - 0.15) & (b(q) > 0.55)
    def edge_r(th):
        d = np.column_stack([np.cos(th), np.sin(th)]); lo, hi = np.zeros(len(th)), np.full(len(th), 2 * R)
        for _ in range(40):
            m = (lo + hi) / 2; k = ok(K + m[:, None] * d); lo, hi = np.where(k, m, lo), np.where(k, hi, m)
        return lo
    black += pebble(edge_r, K, CORE); print("hole", low, high, K)
    g = orbit(6.0, 1); s = np.log(one_plus_z(6.0, (g[:, 0] - C[0]) / S, L.incl)); inside = b(g) > -0.1   # second image of 6M
    h = np.roll(np.arange(len(g) - 1), -int(np.argmin(g[:-1, 1])))
    for pen, keep in ((red, s > 0), (blue, s <= 0)):
        for q in split(g[h], (keep & inside)[h]): pen.append(q)

    # 4. the body and its orbit, a circle round the hole in the plane facing us
    dot = C + ORBIT * np.array([np.cos(DOT_A), np.sin(DOT_A)]); w = 2 * np.arcsin(DOT_R / 2 / ORBIT)
    black += [circle(C, ORBIT, DOT_A + w, DOT_A + 2 * np.pi - w), circle(C, HUB, DOT_A + 2 * np.pi - w, DOT_A + w)]
    black += [circle(dot, q) for q in np.arange(DOT_R, 0.2, -CORE)]
    r = brentq(lambda r: float(L.b(0, np.array([np.pi / 2]), np.array([r]))[0]) * S - ORBIT, 7, 60); print("orbit r =", r, dot)

    # 5. ground line and wave fan: the same wavefronts at the shortest and the longest received wavelength
    FAN = (267.0 - C[0] - ORBIT) / (1 + zmin / zmax)               # its left end stands under the right end of the orbit
    lam = FAN / WAVES / zmax; Q = np.array([267.0 - FAN, 0.0])
    black.append(np.array([[C[0] + 5.0, 0.0], [267.0, 0.0]])); black.append(np.array([Q, Q + [0, FAN]]))
    for k in range(1, WAVES + 1):
        for pen, z, a0 in ((red, zmax, 0.0), (blue, zmin, np.pi / 2)):
            q = circle(Q, k * lam * z, a0, a0 + np.pi / 2); pen.append(q[::-1] if k % 2 else q)
    print("fan", Q, FAN * zmin / zmax, lam, zmin, zmax)
    return {"layers": [("receding", RED, red), ("approaching", BLUE, blue), ("unshifted", BLACK, black)], "bounds": SHEET}
