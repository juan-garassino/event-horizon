"""Checks on the delivered plate: physics against independent solvers, then every line read back from render.svg."""
import sys
from pathlib import Path
import numpy as np
D = Path(__file__).resolve().parent; sys.path[:0] = [str(D), str(D.parents[4] / "kit"), str(D.parents[5])]
import piece as P, near, lens, gate
from horizon import Landing
from scipy.integrate import solve_ivp, quad
from scipy.spatial import cKDTree
from eventHorizon.physics.fast_geodesics import redshift_vec
e = near.Eye(P.R0, P.INCL); H = Landing(e); u0 = 1 / P.R0
# 1. photon orbits against scipy; redshift against the package
worst = 0
for psi, g in [(.2, .5), (.35, .8), (.5, 1.2), (.7, 2.0), (.9, 1.5), (.45, 2.2)]:
    b = e.b(psi); s = solve_ivp(lambda t, y: [y[1], (-y[0] + 3 * y[0] ** 2) * (y[0] < .9)], (0, g), [u0, np.sqrt(1 / b ** 2 - u0 ** 2 * (1 - 2 * u0))], rtol=1e-11, atol=1e-13)
    if s.y[0, -1] < .6: worst = max(worst, abs(float(e.su3.ev(psi, g)) - s.y[0, -1]))
print("photon orbit, u against scipy: worst", worst)
r = np.array([7., 8., 10., 20., 50.]); b = r * .9; al = np.full(5, .7); i = np.radians(60)
print("1+z against redshift_vec at r = 7, 8, 10, 20, 50:", near.one_plus_z(r, b * np.sin(al) * np.sin(i), b, 1.0) - redshift_vec(r, al, i, 1.0, b))
# 2. landing on the horizon: the turn against an independent quadrature
w = max(abs(float(H.f(psi)) - quad(lambda u: 1 / np.sqrt(1 / e.b(psi) ** 2 - u * u + 2 * u ** 3), u0, .5, epsabs=1e-12)[0]) for psi in np.radians([.5, 3, 8, 13, 17, 19.5]))
print("turn to the horizon against quadrature: worst", w, "rad")
# 3. read back from the svg
t = np.radians(P.ROLL); win = np.array([-P.CX * 267, -P.CY * 180, (1 - P.CX) * 267, (1 - P.CY) * 180])
def pane(q): x, y = q[:, 0] - 15 + win[0], 195 - q[:, 1] + win[1]; return np.cos(t) * x + np.sin(t) * y, -np.sin(t) * x + np.cos(t) * y
Bl, Rd, Bk = [x[2] for x in gate.read(D / "render.svg")]; rim, Rd = Rd[-1], Rd[:-1]; zero, hor = Bk[0], Bk[1:]
X, Y = pane(rim); u, _ = e.field(X, Y, P.FOCAL); n = H.point(X, Y, P.FOCAL)
print("last red line = the rim: 1/r there", u.min(), u.max(), "(horizon 0.5); height above the disk plane at most", np.abs(n[:, 2]).max(), "of the radius; largest turn, deg",
      round(np.degrees(float(H.f(np.arctan(np.hypot(X, Y).max() / P.FOCAL)))), 1))
R = cKDTree(lens.densify(rim, .02)); shut = lambda q: np.hypot(*(q[0] - q[-1])) < .02
edge = lambda p: min(abs(p[0] - 15), abs(282 - p[0]), abs(p[1] - 15), abs(195 - p[1])); L = lambda q: np.hypot(*np.diff(q, axis=0).T).sum()
allq = Bl + Rd + [rim, zero] + hor; opened = [q for q in allq if not shut(q)]; ends = np.array([[edge(p), R.query(p)[0]] for q in opened for p in (q[0], q[-1])]); fr, ri = ends[:, 0] < .02, ends[:, 1] < .25
print("strokes", len(allq), "closed", len(allq) - len(opened), "| ends on the frame", fr.sum(), "at most", ends[fr, 0].max().round(3), "mm off it | ends on the rim", ri.sum(), "between", ends[ri, 1].min().round(3), "and", ends[ri, 1].max().round(3),
      "mm from its axis | loose", (~fr & ~ri).sum(), "| shortest coloured", round(min(map(L, Bl + Rd)), 1), "black", round(min(map(L, hor)), 1))
v = [pane(q) for q in Bl + Rd + [zero]]; sp = [np.ptp(s[u < .33]) for u, s in (e.field(x, y, P.FOCAL) for x, y in v) if (u < .33).sum() > 1]
print("ln(1+z) varies along a drawn line by at most", round(max(sp), 5), "| at the balance line", round(np.abs(e.field(*v[-1], P.FOCAL)[1]).max(), 5))
c = [np.radians(H.chi(*pane(q), P.FOCAL)) * 2 for q in hor]; m = np.sort([a.mean() for a in c]); d = np.diff(m)
k = int(np.argmax(d > 1.02 * 2 * np.pi / P.WALK)); print("black lines", len(m), ": distance walked from the front varies along a line by at most", round(max(np.ptp(a) for a in c), 4), "M; steps", d[:k].min().round(4), "to", d[:k].max().round(4),
      "M (law", round(2 * np.pi / P.WALK, 4), ") up to", m[k].round(2), "M of", round(2 * np.pi, 2), ", then growing to", d.max().round(4))
starts = np.array([q[0] for q in Bl + Rd + [rim] if shut(q)]); print("closest two starting points of closed lines, mm", cKDTree(starts).query(starts, k=2)[0][:, 1].min().round(1))
def nearest(A, B, same=False):
    a, b = [lens.densify(q, .1) for q in A], [lens.densify(q, .1) for q in B]; ia, ib = (np.concatenate([np.full(len(q), k) for k, q in enumerate(z)]) for z in (a, b))
    d, j = cKDTree(np.vstack(b)).query(np.vstack(a), k=16); return np.where((ia[:, None] != ib[j]) | (not same), d, 9).min().round(3)
waist = [q for q in Rd if e.field(*pane(q[:1]), P.FOCAL)[1][0] < .5]
print("closest neighbours, mm: blue", nearest(Bl, Bl, True), "blue-balance", nearest(Bl, [zero]), "red-balance", nearest(Rd, [zero]), "red at the waist (ln < 0.5)", nearest(waist, waist, True), "red", nearest(Rd, Rd, True), "red-rim", nearest(Rd, [rim]), "black", nearest(hor, hor, True))
# 4. pitch on the two sides of the rim, by place on the rim
q = lens.densify(rim, .5); X, Y = pane(q); n = H.point(X * .999, Y * .999, P.FOCAL); chi = np.degrees(np.arccos(np.clip(n[:, 0], -1, 1)))
red = [x for x in Rd if shut(x) and R.query(x)[0].max() < 60]; red.sort(key=lambda x: R.query(x)[0].min()); out = cKDTree(lens.densify(red[2], .05)).query(q)[0] / 3
g = 0.05; f = lambda x, y: H.chi(x, y, P.FOCAL); gx, gy = (f(X * .97 + g, Y * .97) - f(X * .97 - g, Y * .97)) / 2 / g, (f(X * .97, Y * .97 + g) - f(X * .97, Y * .97 - g)) / 2 / g
inn = np.interp(chi, np.degrees(m / 2)[:-1], np.degrees(d / 2)) / np.hypot(gx, gy)
for nm, s in (("left", n[:, 1] < 0), ("right", n[:, 1] > 0)):
    print(nm, "flank, front to back: red pitch outside / black pitch inside, mm:", *[f"{out[s & (chi >= a) & (chi < a + 30)].mean():.2f}/{inn[s & (chi >= a) & (chi < a + 30)].mean():.2f}" for a in range(0, 180, 30)])
