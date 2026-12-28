"""BAUHAUS SHIFT, r11 opus. The hole and its hanging ghost are one body standing in a stream of unshifted light.

Schwarzschild, M = 1. World units are millimetres on the 267 x 180 drawing area.
One field makes all the lines outside the body: F = squash(ln(1+z)) w, the shift of the disk's direct image, where w falls to 0 on
the outline of the body. Black lines (no shift) also fall to 0 on the great orbit. So every line closes: black parts round the body
and swells into two wedges, blue and red turn back before they reach it.
Inside the body: the hole, and the second image of the whole disk, orbit by orbit, Lens.image(1, alpha, r)."""
import sys
import numpy as np
from matplotlib.path import Path as MPath
from scipy.ndimage import distance_transform_edt, gaussian_filter, map_coordinates
from scipy.optimize import brentq
from scipy.interpolate import RectBivariateSpline
from scipy.sparse import diags
from scipy.sparse.linalg import splu
from lens import *
from field import *
from scipy.ndimage import gaussian_filter1d
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[4] / "isoredshift" / "data"))
from physics import ExactLens, one_plus_z

SHEET = (0.0, 0.0, 267.0, 180.0)
INCL = 76                        # degrees from the disk axis
S = 4.7                          # mm per M
C = np.array([120.0, 90.0])      # the hole
TILT = np.radians(13)            # roll of the camera
R_OUT, NG = 100.0, 28            # outer edge of the ghost, M; orbits drawn in it
SQUASH, NEAR, BEND, RIM = 0.25, 10.0, 22.0, 18.0   # knee of the squash; mm over which the body bends the colours and the black, and the great orbit the black
ORBIT = 89.8                     # mm: the great orbit
WAIST = 34.0                     # mm: radius of the round that joins ghost and disk opening
TURN, DOT = np.radians(-36), 5.6
N_RED, N_BLUE = 18, 11            # loops in each petal, from the widest that closes on the sheet to the turning point
BLACKS = np.r_[-0.0042 * (np.arange(10) + 1.3), 0.0053 * (np.arange(12) + 1.1)]
CREST, WAVES = 1.9, 14           # mm between wave crests
ZERO = 0.007                      # |ln(1+z)| below this is drawn black: no shift


def circle(c, r, a0=0.0, a1=2 * np.pi):
    t = np.linspace(a0, a1, max(int(abs(a1 - a0) * r / 0.3), 60))
    return np.column_stack([c[0] + r * np.cos(t), c[1] + r * np.sin(t)])


TURNED = np.array([[np.cos(TILT), np.sin(TILT)], [-np.sin(TILT), np.cos(TILT)]])   # row vectors: disk frame -> page
squash = lambda s: s / (1 + np.abs(s) / SQUASH)


def shift_on_page(L, X, Y):
    """ln(1+z) of the direct image at every page point (inside the inner edge: continued from r = 6)."""
    al = np.linspace(0, 2 * np.pi, 1441); r = np.geomspace(6, 159.9, 900); bg = np.linspace(0, 70, 2801)
    tab = np.array([np.interp(bg, L.b(0, np.full_like(r, a), r), r) for a in al])
    x, y = np.tensordot(TURNED, np.stack([X - C[0], Y - C[1]]), 1) / S
    a = np.mod(np.arctan2(y, x) + np.pi / 2, 2 * np.pi)
    R = map_coordinates(tab, [a / (2 * np.pi) * 1440, np.hypot(x, y) / 70 * 2800], order=1)
    return np.log(np.maximum(one_plus_z(R, x, L.incl), 0.05))


def fade(mask, cell, reach):
    """1 on the mask, dying away from it like exp(-distance / reach) without a crease: reach^2 laplace(h) = h."""
    ny, nx = mask.shape; n = nx * ny; k = (reach / cell) ** 2; free = (~mask).ravel().astype(float)
    side = np.ones(n - 1); side[nx - 1::nx] = 0
    A = diags([1 + 4 * k * free, -k * free[:-1] * side, -k * free[1:] * side, -k * free[:-nx], -k * free[nx:]], [0, 1, -1, nx, -nx], format="csc")
    return splu(A).solve(mask.ravel().astype(float)).reshape(mask.shape)


def ghost(L, radii, ang, floor=0.56, reach=0.42):
    """Orbits of the disk in its second image, as (shift, closed line). At the foot they stand where the lens puts them. Over the top
    the lens presses all of them into a ring thinner than the pen, so there the gaps are held open to `floor` mm and only every
    third orbit goes round; the two between it and the next close into a crescent. ang runs from top to top through the foot."""
    B = np.array([S * L.b(1, ang, np.full_like(ang, r)) for r in radii]); step = ang[1] - ang[0]
    soft = lambda f, w: gaussian_filter1d(f, w / step, axis=-1, mode="wrap")
    slant = soft(np.sqrt(1 + (np.gradient(B, ang, axis=1) / B) ** 2), 0.06); th = np.abs(ang)
    tone = lambda i: np.log(one_plus_z(radii[i], B[i] * np.sin(ang) / S, L.incl))
    page = lambda rho, a: C + (rho[:, None] * np.column_stack([np.sin(a), -np.cos(a)])) @ TURNED
    low = (B[0] ** 8 + (BC * S + 0.35) ** 8) ** 0.125; out = [(tone(0), page(low, ang))]
    for n, k in enumerate(range(0, len(radii) - 3, 3)):
        g = np.maximum(np.diff(B[k:k + 4], axis=0), 0); pen = floor * slant[k + 1]; want = 3 * floor * [1.15, 0.8, 0.95][n % 3]
        tip = {}
        for side in (-1, 1):                                     # the crescent ends where three gaps no longer fit
            m = (ang * side > 0) & (th > 0.5) & (g.sum(0) / slant[k + 1] < want); tip[side] = th[m].min() if m.any() else 2.6
        end = np.where(ang < 0, tip[-1], tip[1])
        need = 2 - np.sin(np.pi / 2 * np.clip((th - end + 0.05) / reach, -1, 1))              # gaps wanted: 3, at the tip 2, then 1
        width = soft((g.sum(0) ** 4 + (need * pen) ** 4) ** 0.25, 0.03)
        e = 0.15 * pen; f1 = soft((g[0] + e) / (g.sum(0) + 3 * e), 0.05); f2 = soft((g[0] + g[1] + 2 * e) / (g.sum(0) + 3 * e), 0.05)
        m = th < end; u = np.clip((end - th) / reach, 0, 1); half = (f2 - f1) / 2 * (1 - (1 - u) ** 2) ** 0.5; mid = (f1 + f2) / 2
        a, b = (page(low + width * (mid + v * half), ang)[m] for v in (-1, 1))
        out.append((np.r_[tone(k + 1)[m], tone(k + 2)[m][::-1], tone(k + 1)[m][:1]], np.vstack([a, b[::-1], a[:1]])))
        low = low + width; out.append((tone(k + 3), page(low, ang)))
    return out


def by_shift(q, s, pens):
    """Give each stretch of a line the pen of its own shift: blue, black (none), red."""
    k = np.where(s > ZERO, 0, np.where(s < -ZERO, 1, 2)); cut = np.r_[0, np.flatnonzero(np.diff(k)) + 1, len(q)]
    if len(cut) == 2: pens[k[0]].append(q); return
    for a, b in zip(cut[:-1], cut[1:]): pens[k[a]].append(q[a:min(b + 1, len(q))])


def petal(F, X, Y, sign, n):
    """n closed loops round the extremum of the field, the widest one just inside the sheet; closer on the steep side."""
    top = np.nanmax(sign * F[(X > 0) & (X < 267) & (Y > 0) & (Y < 180)]); edge = (X < 0.5) | (X > 266.5) | (Y < 0.5) | (Y > 179.5)
    low = (sign * F)[edge].max(); low += 0.004 * (top - low)
    return [q for k in range(n - 2) for q in level_lines(F, X, Y, [sign * (top - (top - low) * ((n - k - 0.4) / (n - 0.4)) ** 1.35)], 6)
            if np.hypot(*(q[0] - q[-1])) < 1e-6 and q.min() > 0 and q[:, 0].max() < 267]


def tilted_lens(incl):
    """The lens map at any inclination up to 80 degrees. b depends on the image angle only through the angle gamma at the hole,
    cos(alpha) = cot(incl) cot(gamma), so the 80-degree tables hold every smaller inclination exactly."""
    L = ExactLens(80, wide=True); t = np.load(TABLES / "wide80_n1.npz"); pad = 8; al = t["alpha"]
    sp = RectBivariateSpline(np.r_[al[-pad:] - 2 * np.pi, al, al[:pad] + 2 * np.pi], np.log(t["r"]), np.vstack([t["b"][-pad:], t["b"], t["b"][:pad]]))
    direct, ratio = L.b, np.tan(np.radians(incl)) / np.tan(np.radians(80)); L.incl = np.radians(incl)
    def b(n, a, r):
        a = np.arccos(np.clip(ratio * np.cos(a), -1, 1))
        return sp.ev(a, np.log(r)) if n == 1 else direct(0, a, r)
    L.b = b
    return L


def piece():
    L = tilted_lens(INCL); ang = np.linspace(0, 2 * np.pi, 5761)      # alpha = 0 is the foot
    orbit = lambda r, n: C + S * L.image(n, ang, np.full_like(ang, r)) @ TURNED
    red, blue, black = pens = [], [], []
    X, Y = grid((-14, -14, 281, 194), 900); cell = X[0, 1] - X[0, 0]; Q = np.column_stack([X.ravel(), Y.ravel()])
    now = C + ORBIT * np.array([np.cos(TURN), np.sin(TURN)]); gap = (DOT + 2.2) / ORBIT
    rr = brentq(lambda r: float(L.b(0, np.array([np.pi / 2]), np.array([r]))[0]) * S - ORBIT, 7, 60); beta = rr ** -0.5

    # the body: the opening of the disk (r = 6, direct image) and the whole ghost, the waist between them rounded
    G2 = ghost(L, np.geomspace(6, R_OUT, NG), np.linspace(-np.pi, np.pi, 5761)); last = G2[-1][1]
    inside = (MPath(orbit(6.0, 0)).contains_points(Q) | MPath(last).contains_points(Q)).reshape(X.shape)
    room = distance_transform_edt(~inside) * cell
    inside |= distance_transform_edt(room < WAIST) * cell > WAIST
    inside = distance_transform_edt(~inside) * cell < 0.4                 # so the first black line keeps a pen gap to the ghost
    shift = shift_on_page(L, X, Y); F, F0 = [squash(shift) * (1 - fade(inside, cell, b)) for b in (NEAR, BEND)]

    # blue and red: closed loops
    blue += petal(F, X, Y, -1, N_BLUE); red += petal(F, X, Y, 1, N_RED)

    # black: the same field, held inside the great orbit and round the waves of the body on it
    d = np.hypot(X - C[0], Y - C[1]); a = TURN - WAVES * CREST * beta / ORBIT; far = circle(C, ORBIT, a, TURN)[0]
    shut = (d >= ORBIT - 0.55) | (np.hypot(X - far[0], Y - far[1]) < WAVES * CREST)
    G = np.where(shut, 0, F0) * (1 - fade(shut, cell, RIM)); rings = [circle(C, R, TURN + gap, TURN + 2 * np.pi - gap) for R in (ORBIT, ORBIT - 0.55)]
    lines = [q for v in BLACKS for q in level_lines(G, X, Y, [squash(v)], 150)]
    black += rings + lines

    for tone, q in G2: by_shift(q, tone, pens)
    black += graded_disc(C, BC * S - 0.5, 0.5, 0.75, focus=(0, -0.2))

    # the body on the great orbit and its waves: each crest is a circle round the place where the body was when it left
    black += graded_disc(now, DOT, 0.5, 0.6)
    for k in range(6, WAVES + 1):
        a = TURN - k * CREST * beta / ORBIT; c = circle(C, ORBIT, a, TURN)[0]; ahead = a + np.pi / 2
        th = ahead + np.linspace(0, 2 * np.pi, 721); q = c + k * CREST * np.column_stack([np.cos(th), np.sin(th)])
        by_shift(q, np.log((1 - beta * np.cos(th - ahead)) / np.sqrt(1 - beta ** 2)), pens)
    print("orbit r", rr, "beta", beta)
    return {"layers": [("receding", RED, red), ("approaching", BLUE, blue), ("unshifted", BLACK, black)], "bounds": SHEET}
