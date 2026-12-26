"""BAUHAUS SHIFT, r10 opus. The hole and its ghost are one body, and the light of the disk flows round it.

Schwarzschild, M = 1, seen 80 degrees from the disk axis. World units are millimetres on the 267 x 180 drawing area.
The petals and the blades are level lines of ONE field, F = ln(1+z) w: the shift of the disk's direct image, times a
factor w that is 1 in the open and falls to 0 on the outline of the body. So the outline is itself the unshifted line:
blades part and flow into it, petals turn along it. The body is the hole and, hanging from it, the
second image of the whole disk, orbit by orbit, Lens.image(1, alpha, r)."""
import sys
import numpy as np
from matplotlib.path import Path as MPath
from scipy.ndimage import distance_transform_edt, map_coordinates
from scipy.optimize import brentq
from scipy.interpolate import RectBivariateSpline
from scipy.sparse import diags
from scipy.sparse.linalg import splu
from lens import *
from field import *
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[4] / "isoredshift" / "data"))
from physics import ExactLens, one_plus_z

SHEET = (0.0, 0.0, 267.0, 180.0)
S = 4.6                          # mm per M
C = np.array([113.0, 90.0])      # the hole
R_OUT = 100.0                    # outer edge of the disk whose second image is drawn, in M
RATIO = 1.108                    # each orbit of the ghost is this much wider than the one before
BEND = 7.5                       # mm: how far the body bends the shift lines
RIM = 7.0                        # mm: how far the great orbit bends the blades
ORBIT = 89.8                     # mm: the great orbit
TILT = np.radians(-13)           # roll of the camera: the disk falls to the right, the ghost swings to the left
HUB = ORBIT - 0.55                # its second line
BLUES = -np.geomspace(0.128, 0.204, 7)
REDS = np.geomspace(0.163, 0.375, 19)
BLADE = np.r_[np.linspace(-0.046, -0.007, 16), np.linspace(0.007, 0.032, 10)]
GAP = 0.54                       # mm: lines closer than this flow into one
WAVE, TURN = 1.9, np.radians(41)  # mm between wave crests; where the body stands on its orbit


def circle(c, r, a0=0.0, a1=2 * np.pi):
    t = np.linspace(a0, a1, max(int(abs(a1 - a0) * r / 0.3), 60))
    return np.column_stack([c[0] + r * np.cos(t), c[1] + r * np.sin(t)])


TURNED = np.array([[np.cos(TILT), np.sin(TILT)], [-np.sin(TILT), np.cos(TILT)]])   # row vectors: disk frame -> page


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


def flow_together(lines, pool=(), gap=GAP, ease=7.0, stop=None, clear=1.6, least=6.0, step=0.15):
    """Lines in order of importance as (tag, line). Where a line comes within gap of an earlier one it eases onto it and
    ends in it, tangent; it is drawn again only where it opens to clear mm or more. pool: lines already on the sheet."""
    out, seen = [], [densify(np.asarray(q), step) for q in pool]
    for tag, q in lines:
        p = densify(np.asarray(q, float), step); closed = np.hypot(*(p[0] - p[-1])) < 2 * step
        pieces = [(p, False, False)]; halt = (lambda q: np.zeros(len(q), bool)) if stop is None else stop
        if seen:
            P = np.vstack(seen); tree = cKDTree(P); d = tree.query(p)[0]
            if d.min() < gap or halt(p).any():
                if closed: k = int(np.argmin(d)); p = np.vstack([p[k:-1], p[:k + 1]]); d = tree.query(p)[0]
                pieces = []
                for a, b in runs((d >= gap) & ~halt(p)):
                    if d[a:b].max() < clear or (b - a) * step < least: continue
                    c = p[a:b].copy()
                    for rev, cut in ((False, a > 0), (True, b < len(p))):
                        if not cut: continue
                        c = c[::-1] if rev else c
                        m = min(int(max(ease, 14 * tree.query(c[0])[0]) / step), len(c) // 2)
                        near = P[tree.query(c[:m])[1]]; w = 0.5 + 0.5 * np.cos(np.linspace(0, np.pi, m))
                        c[:m] += (near - c[:m]) * w[:, None]
                        c = c[int(np.argmax(np.hypot(*(c[:m] - near).T) > 0.05)):]      # the inks touch: no second pass
                        c = c[::-1] if rev else c
                    pieces.append((c, True, True))
        for c, *_ in pieces:
            c = smooth(c, 1.3) if len(c) > 40 else c
            out.append((tag, c)); seen.append(densify(c, step))
    return out


def by_shift(L, r, q, red, blue):
    """Give each stretch of a ghost orbit the pen of its true shift."""
    p = densify(q, 0.1); s = one_plus_z(r, (p - C) @ TURNED[0] / S, L.incl) > 1
    cut = np.r_[0, np.flatnonzero(np.diff(s.astype(int))) + 1, len(p)]
    for a, b in zip(cut[:-1], cut[1:]):
        if b - a > 8: (red if s[a] else blue).append(p[a:min(b + 1, len(p))])


def piece():
    L = ExactLens(80, wide=True); ang = np.linspace(0, 2 * np.pi, 2881)
    orbit = lambda r, n: C + S * L.image(n, ang, np.full_like(ang, r)) @ TURNED
    t = np.load(TABLES / "wide80_n1.npz"); pad = 8; al = t["alpha"]      # the ghost map, cubic instead of bilinear
    sp = RectBivariateSpline(np.r_[al[-pad:] - 2 * np.pi, al, al[:pad] + 2 * np.pi], np.log(t["r"]), np.vstack([t["b"][-pad:], t["b"], t["b"][:pad]]))
    flat, L.b = L.b, lambda n, a, r: sp.ev(np.mod(a, 2 * np.pi), np.log(r)) if n == 1 else flat(n, a, r)
    red, blue, black = [], [], []
    X, Y = grid((-12, -12, 279, 192), 780); cell = X[0, 1] - X[0, 0]; Q = np.column_stack([X.ravel(), Y.ravel()])

    # the body: the opening of the disk (r = 6, direct image) and the whole ghost
    inside = (MPath(orbit(6.0, 0)).contains_points(Q) | MPath(orbit(R_OUT, 1)).contains_points(Q)).reshape(X.shape)
    shift = shift_on_page(L, X, Y)
    room = distance_transform_edt(~inside) * cell                       # the waist between the two: rounded, 16 mm
    inside |= distance_transform_edt(room < 16) * cell > 16; h = fade(inside, cell, BEND); F = shift * (1 - h)
    skin = [smooth(q, 4.0) for q in level_lines(h, X, Y, [np.exp(-1.0 / BEND)])]              # the body's outline, 1 mm out

    # the blades run from the great orbit, round the body, and back into the orbit
    d = np.hypot(X - C[0], Y - C[1]); ring = circle(C, ORBIT)
    G = np.where(d < ORBIT, F * (1 - np.exp(-np.abs(ORBIT - d) / RIM)), np.nan)
    blades = [(v, q) for v in sorted(BLADE, key=abs) for q in level_lines(G, X, Y, [v], 20)]
    low = lambda q: ((q.mean(0) - C) @ TURNED[1]) < 0
    blades = [(v, q) for v, q in flow_together(blades, [ring, circle(C, HUB)] + skin, least=22.0, stop=lambda q: (np.hypot(*(q - C).T) > 0.9 * ORBIT) & (np.abs(np.angle(np.exp(1j * (np.arctan2(*(q - C).T[::-1]) - TURN)))) < 0.34 + 0.03 * (ORBIT - np.hypot(*(q - C).T))))]
    black += [ring] + skin + [q for v, q in blades if v <= 0 or not low(q)]

    # the petals: the same field, further from zero
    for pen, levels in ((blue, BLUES), (red, REDS)):
        pen += [q for _, q in flow_together([(0, q) for v in levels for q in level_lines(F, X, Y, [v], 8)], skin)]

    # the ghost: orbits of the disk in the second image, each RATIO times the last
    radii = 6.0 * (R_OUT / 6) ** np.linspace(0, 1, int(round(np.log(R_OUT / 6) / np.log(RATIO))) + 1)
    for r, q in flow_together([(r, orbit(r, 1)) for r in radii[::-1]], clear=0.9, least=25.0): by_shift(L, r, q, red, blue)
    black += graded_disc(C, BC * S - 0.35, 0.5, 0.75, focus=(0, -0.2))

    # the body on the great orbit and its waves: each crest is a circle round the place where the body was when it left
    rr = brentq(lambda r: float(L.b(0, np.array([np.pi / 2]), np.array([r]))[0]) * S - ORBIT, 7, 60); beta = rr ** -0.5
    now = circle(C, ORBIT, TURN, TURN + 1e-6)[0]; black[0] = circle(C, ORBIT, TURN + 5.2 / ORBIT, TURN + 2 * np.pi - 5.2 / ORBIT); black.append(circle(C, HUB, TURN + 5.2 / ORBIT, TURN + 2 * np.pi - 5.2 / ORBIT)); black += graded_disc(now, 5.2, 0.5, 0.6)
    for k in range(4, 14):
        c = circle(C, ORBIT, TURN - k * WAVE * beta / ORBIT, TURN)[0]; q = circle(c, k * WAVE)
        ahead = TURN - k * WAVE * beta / ORBIT + np.pi / 2; half = np.arccos((1 - np.sqrt(1 - beta ** 2)) / beta)
        blue.append(circle(c, k * WAVE, ahead - half, ahead + half)); red.append(circle(c, k * WAVE, ahead + half, ahead - half + 2 * np.pi))
    print("orbit r", rr, "beta", beta, "ghost orbits", len(radii))
    return {"layers": [("receding", RED, red), ("approaching", BLUE, blue), ("unshifted", BLACK, black)], "bounds": SHEET}
