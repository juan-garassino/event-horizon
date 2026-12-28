"""Checks on the delivered plate: physics against independent solvers, and every open end / level read back from render.svg."""
import sys, re
from pathlib import Path
import numpy as np
D = Path(__file__).resolve().parent; sys.path[:0] = [str(D), str(D.parents[4] / "kit"), str(D.parents[5])]
import piece as P, near
from scipy.integrate import solve_ivp
from eventHorizon.physics.fast_geodesics import redshift_vec
e = near.Eye(P.R0, P.INCL)
for psi, g in [(.2, .5), (.35, .8), (.5, 1.2), (.7, 2.0), (.9, 1.5), (.45, 2.2)]:
    b = e.b(psi); u0 = 1 / P.R0
    s = solve_ivp(lambda t, y: [y[1], -y[0] + 3 * y[0] ** 2], (0, g), [u0, np.sqrt(1 / b ** 2 - u0 ** 2 * (1 - 2 * u0))], rtol=1e-11, atol=1e-13,
                  events=[]) if psi > .5 else solve_ivp(lambda t, y: [y[1], (-y[0] + 3 * y[0] ** 2) * (y[0] < .9)], (0, g), [u0, np.sqrt(1 / b ** 2 - u0 ** 2 * (1 - 2 * u0))], rtol=1e-11, atol=1e-13)
    print("u err", psi, g, round(s.y[0, -1], 4), float(e.su3.ev(psi, g)) - s.y[0, -1])
r = np.array([7., 8., 10., 20., 50.]); b = r * .9; al = np.full(5, .7); i = np.radians(60)
print("vs redshift_vec", near.one_plus_z(r, b * np.sin(al) * np.sin(i), b, 1.0) - redshift_vec(r, al, i, 1.0, b))
print("drift at r=6", near.flow(np.array([6., 7., 8.]))[2])
svg = (D / "render.svg").read_text(); T = np.radians(P.ROLL); tot = closed = loose = 0; worst = 0; wturn = 0
for lay in svg.split("<g ")[1:]:
    col = re.search(r'stroke="(#\w+)"', lay).group(1)
    for q in re.findall(r'points="([^"]+)"', lay):
        q = np.array([c.split(",") for c in q.split()], float); tot += 1
        if np.hypot(*(q[0] - q[-1])) < .3: closed += 1
        else:
            for p in (q[0], q[-1]): loose += min(p[0] - 15, 282 - p[0], p[1] - 15, 195 - p[1]) > .3
        d = np.diff(q, axis=0); d = d[np.hypot(*d.T) > .1]; a = np.degrees(np.abs(np.angle(np.exp(1j * np.diff(np.unwrap(np.arctan2(d[:, 1], d[:, 0])))))))
        x, y = q[:, 0] - 15 + P.WIN[0], 195 - q[:, 1] + P.WIN[1]
        X, Y = np.cos(T) * x + np.sin(T) * y, -np.sin(T) * x + np.cos(T) * y
        if col != "#111111":
            wturn = max(wturn, a.max()); u, s = e.field(X, Y, P.FOCAL); s = s[u < .33]
            if len(s): worst = max(worst, np.ptp(s))
print("strokes", tot, "closed", closed, "loose ends", loose, "level spread along a colour line", worst, "sharpest turn per 0.5 mm, deg", wturn)

from scipy.spatial import cKDTree
import lens
S = [lens.densify(np.array([c.split(",") for c in q.split()], float), .1) for q in re.findall(r'points="([^"]+)"', svg)]
idx = np.concatenate([np.full(len(q), k) for k, q in enumerate(S)]); A = np.vstack(S); d, j = cKDTree(A).query(A, k=16, distance_upper_bound=.7)
oth = np.isfinite(d) & (idx[np.minimum(j, len(A) - 1)] != idx[:, None]); m = np.where(oth, d, 9).min(1)
print("closest two different lines, mm", m.min(), "share of ink closer than 0.45:", (m < .45).mean())
