"""Numeric check of what piece.py draws, against the plate's tested physics (studio/plates/last-thread/data/physics.py), and an audit of every line end.
Run after a render: OMP_NUM_THREADS=1 uv run python -B studio/plates/last-thread/rounds/r07/opus-a/check.py"""
import sys
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent; REPO = HERE.parents[5]
sys.path[:0] = [str(REPO), str(REPO / "studio" / "kit"), str(HERE), str(HERE.parents[2] / "data")]
import physics as ph
import gate
import piece as p

rng = np.random.default_rng(0)
for i, (T, n, share, _, pitch) in enumerate(p.SHELLS):
    # 1. the profile used is the tube of the tested physics: hoop t = T at the moment r
    eta = rng.uniform(0.05, 3.0, 2000); r = ph.r_of_eta(eta); x = ph.tube(r, T, 0.0)[:, 0]
    assert np.abs(p.prof(x, T) - r).max() < 1e-9 and np.abs(p.slope(x, T) - (p.prof(x + 1e-6, T) - p.prof(x - 1e-6, T)) / 2e-6).max() < 1e-4 * np.abs(p.slope(x, T)).max()
    # 2. the ray cast surface: random cells, back to 3D, lie on that profile and project back to their own cell
    d = p.cast(T, i == 0, 200); j, k = np.nonzero(np.isfinite(d)); s = rng.integers(0, len(j), 4000); j, k = j[s], k[s]
    X = p.U[j, k] * p.C + d[j, k] * p.S; w = d[j, k] * p.C - p.U[j, k] * p.S; v = p.V[j, k]
    res = np.abs(np.hypot(w, v) - p.prof(X, T)); q, _, _ = p.paper(X, np.hypot(w, v), np.arctan2(v, w))
    back = np.hypot(q[:, 0] - p.XS[k], q[:, 1] - p.YS[j]); print(f"T={T}: ray cast residual {res.max():.1e} M, projection {back.max():.1e} mm, page covered {np.isfinite(d).mean():.3f}")
    assert res.max() < 1e-5 and back.max() < 1e-6
    # 3. a sheaf edge is a light ray: it has turned light_turn(r) since the horizon
    phi0 = 1.234; q, uv, d1, ok, xr, psi = p.ray(phi0, T, i > 0); m = xr > 1e-6
    assert np.abs((phi0 - psi[m]) - ph.light_turn(p.prof(xr[m], T))).max() < 1e-6

# 4. the red sheaf: from the far side of the horizon hoop to the near side of the thread, half a turn in all
T, n, share = p.SHELLS[0][:3]; D = 360 / n; a0 = 90 + p.RED_SHEAF * D; a1 = a0 + share * D
cusp, half = p.girth(T); a = np.linspace(60, 196, 200000); f = a[np.argmax(2 * half(a) < p.CLOSE)]
xs = np.linspace(0.05, 9, 400000); c = p.slope(xs, T) * p.S / p.C; g = (np.abs(c) <= 1) & (xs > 1.5 * T); uv = p.paper(xs[g], p.prof(xs[g], T), np.arccos(c[g]))[1]
xf = np.interp(f, uv[:, 0], xs[g]); turned = np.degrees(ph.light_turn(p.prof(xf, T))); tau = ph.tau_of_r(p.prof(xf, T))
far = np.cos(np.radians([a0, a1])); near = np.cos(np.radians(np.array([a0, a1]) - 180))
print(f"red leaves the hoop at {a0:.0f} to {a1:.1f} deg (far side: cos {far.round(2)}), would arrive at {a0 - 180:.0f} to {a1 - 180:.1f} deg (near side: cos {near.round(2)})")
print(f"the body closes over it where it is {p.CLOSE} mm wide, {f:.0f} mm along the axis: light has turned {turned:.1f} of 180 deg, the clock stands at {100 * tau / np.pi:.2f} % of its time")
assert (far < 0).all() and (near > 0).all() and turned < 180 and abs(ph.light_turn(0.0) - np.pi) < 1e-12
# 5. the right frame: half width of the five forms there, mm
end = (1 - p.CX) * 267 / p.CT
for T, *_ in p.SHELLS:
    x = np.linspace(0.05, 9, 90001); c = p.slope(x, T) * p.S / p.C; g = np.abs(c) < 1; u = (x * p.C - p.prof(x, T) * c * p.S)[g] * p.MM; h = (p.prof(x, T) * np.sqrt(1 - np.clip(c, -1, 1) ** 2))[g] * p.MM
    print(f"T={T}: width at the right frame {2 * np.interp(end, u, h):.2f} mm")

# 6. the plate as it is plotted (render.svg): the ink of the thread is as wide as the body really is, and where every line ends
strokes = [q for _, _, st in gate.read(HERE / "render.svg") for q in st]
ax = lambda q: p.on_axis(np.column_stack([q[:, 0] - 15 + p.LO[0], 195 - q[:, 1] + p.LO[1]]))
allp = [gate.densify(q)[0] for q in strokes]; A, Vv = ax(np.vstack(allp))
for at in (70, 90, 110, 130, 150, 170, 190):
    m = (np.abs(A - at) < 0.3) & (np.abs(Vv) < half(at) + 0.25); print(f"  {at} mm along the axis: body {2 * half(at):.2f} mm wide, ink {np.ptp(Vv[m]) + 0.3:.2f} mm")
    assert abs(np.ptp(Vv[m]) + 0.3 - 2 * half(at)) < 0.12
P = np.vstack(allp); I = np.concatenate([np.full(len(q), i) for i, q in enumerate(allp)]); tree = cKDTree(P); kinds = dict(frame=0, ink=0, near=0, gap=0, free=0); free = []
for i, q in enumerate(strokes):
    for e in (q[0], q[-1]):
        if min(e[0] - 15, 282 - e[0], e[1] - 15, 195 - e[1]) < 0.3: kinds["frame"] += 1; continue
        k = np.array(tree.query_ball_point(e, 2.0)); k = k[I[k] != i]; d = np.hypot(*(P[k] - e).T).min() if len(k) else 9.0
        kind = "ink" if d < 0.33 else "near" if d < 0.47 else "gap" if d < 1.6 else "free"; kinds[kind] += 1
        if kind == "free": free.append(e.round(1))
print("line ends:", kinds, "| ink: touching another line, near: under 0.17 mm of white, gap: the clear gap behind a nearer form (or the next line)", "| free:", free)
print("all checks passed")
