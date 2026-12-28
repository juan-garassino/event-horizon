"""Numeric checks of what round 10 adds.   OMP_NUM_THREADS=1 uv run python studio/plates/spiral/rounds/r10/opus-b/check.py"""
import sys; sys.dont_write_bytecode = True
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp, quad
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE)); import piece as Z; P = Z.P
sys.path.insert(0, str(HERE.parents[5] / "studio" / "kit")); import gate
I = np.radians(Z.CFG["incl"]); S = Z.CFG["S"]

# 1. the horizon's points: shoot each ray backwards from the camera in space (not in the plane of the orbit) and see where it meets r = 2
worst = 0
for lat, phi in ((0, .3), (0, 2.8), (.2, -2.), (.5, 1.), (.9, 3.), (1.2, -1.), (1.5, .4)):
    b, a = (float(np.squeeze(v)) for v in Z.globe(np.array([lat]), np.array([phi]), I))
    o = np.array([np.sin(I), 0, np.cos(I)]); down = np.array([np.cos(I), 0, -np.sin(I)]); e = np.cos(a) * down + np.sin(a) * np.array([0, 1, 0])
    s = solve_ivp(lambda t, y: [y[1], 3 * y[0] ** 2 - y[0]], (0, 4), [0, 1 / b], events=[lambda t, y: y[0] - .5], rtol=1e-11, atol=1e-13)
    psi = s.t_events[0][0]; hit = np.cos(psi) * o + np.sin(psi) * e
    worst = max(worst, np.abs(hit - [np.cos(lat) * np.cos(phi), np.cos(lat) * np.sin(phi), np.sin(lat)]).max())
print(f"1. rays land on the horizon point they stand for: worst error {worst:.1e} of the horizon's radius"); assert worst < 1e-3

# 2. its equator is the horizon curve the falling line reaches: no seam
f = np.linspace(0, 2 * np.pi, 721); b, a = Z.globe(0 * f, f, I); d = np.abs(b - P.b(0, a, 0 * f + 2., I)).max() * S
print(f"2. latitude 0 against the image of r = 2 in the disk plane: {d:.1e} mm"); assert d < .02

# 3. the red fall: free fall from rest at infinity (E = 1) with the angular momentum of the 6M orbit
v = P.inflow(Z.RED["p0"]); E2 = v ** 2 + (1 - 2 / 6) * (1 + 12 / 36)
sweep = quad(lambda u: 1 / np.sqrt(u / 6 - u ** 2 + 2 * u ** 3), 1 / 6, 1 / 2)[0]
print(f"3. red: E^2 = {E2:.4f}; 6M to 2M in {np.degrees(P.plunge(2., v)[0]):.1f} deg, geodesic integral {np.degrees(sweep):.1f} deg"); assert abs(E2 - 1) < 1e-3 and abs(sweep - P.plunge(2., v)[0]) < 1e-3

# 4. the finished plate: two strokes, where they start and end, spacing of the winding on the horizon, red under black
layers = {c: st for _, c, st in gate.read(HERE / "render.svg")}; k, r = layers["#111111"][0], layers["#c8102e"][0]
assert [len(s) for s in layers.values()] == [1, 1]
print(f"4. strokes 1 + 1; black starts {k[0]} on the frame, ends {k[-1]}, pole at {Z.page(*Z.globe(np.array([np.pi/2]), np.array([0.]), I), Z.CFG)[0].round(1)}; red starts {r[0]}, ends {r[-1]}")
q, _ = gate.densify(r); s = np.arange(len(q)) * .25; far = s < s[-1] - 20
print(f"   red's last point lies {np.hypot(*(q[far] - q[-1]).T).min():.2f} mm from its own line")
turns = Z.CFG["turns"]; ph = np.linspace(0, 2 * np.pi, 361); step = np.pi / 2 / turns
ring = lambda j: Z.page(*Z.globe(np.full(361, j * step), ph, I), Z.CFG); gaps = [np.hypot(*(ring(j + 1)[:, None] - ring(j)[None]).transpose(2, 0, 1)).min() for j in range(turns - 1)]
print(f"   steps of {np.degrees(step):.1f} deg of latitude lie {min(gaps):.2f} mm apart at the tightest")
from scipy.spatial import cKDTree
fine = lambda q, h=.05: (lambda s: np.column_stack([np.interp(np.arange(0, s[-1], h), s, z) for z in q.T]))(np.r_[0, np.cumsum(np.hypot(*np.diff(q, axis=0).T))])
rf = fine(r); cov = cKDTree(fine(k)).query(rf)[0] < .15; i = np.flatnonzero(np.diff(np.r_[0, cov.astype(int), 0])); runs = (i[1::2] - i[::2]) * .05
print(f"5. red with black ink on it: {cov.sum() * .05:.0f} mm of {len(rf) * .05:.0f}; longest single stretch {runs.max():.1f} mm")
