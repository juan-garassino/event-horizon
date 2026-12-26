"""Checks on the delivered plate: physics against independent solvers, then every line read back from render.svg."""
import sys, re, json
from pathlib import Path
import numpy as np
D = Path(__file__).resolve().parent; sys.path[:0] = [str(D), str(D.parents[4] / "kit"), str(D.parents[5])]
import piece as P, near, lens
from horizon import Landing
from scipy.integrate import solve_ivp, quad
from scipy.spatial import cKDTree
from eventHorizon.physics.fast_geodesics import redshift_vec
e = near.Eye(P.R0, P.INCL); H = Landing(e); u0 = 1 / P.R0
# 1. photon orbits against scipy; redshift against the package; gas four-velocity
worst = 0
for psi, g in [(.2, .5), (.35, .8), (.5, 1.2), (.7, 2.0), (.9, 1.5), (.45, 2.2)]:
    b = e.b(psi); s = solve_ivp(lambda t, y: [y[1], (-y[0] + 3 * y[0] ** 2) * (y[0] < .9)], (0, g), [u0, np.sqrt(1 / b ** 2 - u0 ** 2 * (1 - 2 * u0))], rtol=1e-11, atol=1e-13)
    if s.y[0, -1] < .6: worst = max(worst, abs(float(e.su3.ev(psi, g)) - s.y[0, -1]))
print("photon orbit, u against scipy: worst", worst)
r = np.array([7., 8., 10., 20., 50.]); b = r * .9; al = np.full(5, .7); i = np.radians(60)
print("1+z against redshift_vec at r = 7, 8, 10, 20, 50:", near.one_plus_z(r, b * np.sin(al) * np.sin(i), b, 1.0) - redshift_vec(r, al, i, 1.0, b))
# 2. landing on the horizon: the turn against an independent quadrature; straight-at-the-hole limit
w = 0
for psi in np.radians([.5, 3, 8, 13, 17, 19.5]):
    b = e.b(psi); w = max(w, abs(float(H.f(psi)) - quad(lambda u: 1 / np.sqrt(1 / b ** 2 - u * u + 2 * u ** 3), u0, .5, epsabs=1e-12)[0]))
print("turn to the horizon against quadrature: worst", w, "rad;  largest turn inside the rim, deg", end=" ")
t = np.radians(P.ROLL)
import gate
layers = gate.read(D / "render.svg"); S = P.Sheet(); red, blue = S.contours(); win = S.frame([q for _, a in red + blue for q in a] + S.level(0.0))
def pane(q): x, y = q[:, 0] - 15 + win[0], 195 - q[:, 1] + win[1]; return np.cos(t) * x + np.sin(t) * y, -np.sin(t) * x + np.cos(t) * y
rim = min((q for q in layers[2][2]), key=lambda q: 1e9 if np.hypot(*(q[0] - q[-1])) > .3 else 0); X, Y = pane(rim)
print(round(np.degrees(float(H.f(np.arctan(np.hypot(X, Y).max() / P.FOCAL)))), 1))
n = H.point(X, Y, P.FOCAL); print("rim of the hole lands on the equator (disk plane): height above it at most", np.abs(n[:, 2]).max(), "of the radius; unit vector error", np.abs(np.linalg.norm(n, axis=1) - 1).max())
# 3. no sight line inside the rim meets the disk outside the horizon: the ghost image cannot appear there
f = np.arctan2(1 / np.tan(e.i), -S.Y / np.hypot(S.X, S.Y)); psi = np.arctan(np.hypot(S.X, S.Y) / P.FOCAL); inside = S.u >= .5
print("inside the rim the horizon is reached before the disk plane:", bool((H.f(psi[inside]) <= f[inside] + 2e-3).all()), " outside: first crossing is always the direct one, turn <= pi:", bool((f <= np.pi).all()))
# 4. read back from the svg
R = cKDTree(lens.densify(rim, .05)); tot = closed = loose = onrim = onframe = 0; spread = turn = 0; short = 999; levels = []
edge = lambda p: min(p[0] - 15, 282 - p[0], p[1] - 15, 195 - p[1])
for label, col, st in layers:
    for q in st:
        tot += 1; short = min(short, np.hypot(*np.diff(q, axis=0).T).sum())
        if np.hypot(*(q[0] - q[-1])) < .3: closed += 1
        else:
            for p in (q[0], q[-1]):
                a, c = edge(p) < .3, R.query(p)[0] < .06; onframe += a; onrim += c and not a; loose += not (a or c)
        X, Y = pane(q)
        if col != P.BLACK or q is layers[2][2][0]:
            d = np.diff(q, axis=0); d = d[np.hypot(*d.T) > .1]; turn = max(turn, np.degrees(np.abs(np.angle(np.exp(1j * np.diff(np.arctan2(d[:, 1], d[:, 0])))))).max())
            u, s = e.field(X, Y, P.FOCAL); s = s[u < .33]; spread = max(spread, np.ptp(s) if len(s) else 0)
        elif q is not rim: v = H.point(X, Y, P.FOCAL)[:, 0]; levels.append((v.mean(), np.ptp(v)))
print("strokes", tot, "closed", closed, "ends on the frame", onframe, "ends on the rim", onrim, "loose", loose, "| shortest stroke mm", round(short, 1))
print("ln(1+z) varies along a drawn line by at most", spread, "| sharpest turn per 0.5 mm, deg", round(turn, 1))
L = np.sort([a for a, _ in levels]); print("horizon lines", len(L), "steps of height along the front-back axis:", np.diff(L).min(), np.diff(L).max(), "expected", P.STRIP, "| variation along a line", max(b for _, b in levels))
def nearest(A, B, same=False):
    pa = np.vstack([lens.densify(q, .1) for q in A]); pb = np.vstack([lens.densify(q, .1) for q in B]); ia = np.concatenate([np.full(len(lens.densify(q, .1)), k) for k, q in enumerate(A)])
    ib = np.concatenate([np.full(len(lens.densify(q, .1)), k) for k, q in enumerate(B)]); d, j = cKDTree(pb).query(pa, k=16)
    return np.where((ia[:, None] != ib[j]) | (not same), d, 9).min()
Bl, Rd, Bk = [x[2] for x in layers]; hor = [q for q in Bk[1:] if q is not rim]
print("closest neighbours, mm: blue-blue", nearest(Bl, Bl, True).round(3), "red-red", nearest(Rd, Rd, True).round(3), "blue-black line", nearest(Bl, Bk[:1]).round(3), "red-black line", nearest(Rd, Bk[:1]).round(3), "red-rim", nearest(Rd, [rim]).round(3), "horizon lines", nearest(hor, hor, True).round(3))
near_rim = [q for q in Rd if np.hypot(*(q[0] - q[-1])) < .3 and R.query(q)[0].min() < 3]; print("red lines within 3 mm of the rim: closest pair", nearest(near_rim, near_rim, True).round(3))
