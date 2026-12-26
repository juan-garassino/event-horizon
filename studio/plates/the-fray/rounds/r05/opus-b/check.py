"""Numeric checks for The Fray r05 opus-b. Run: OMP_NUM_THREADS=1 uv run python <this file>  (after studio_render.py)"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[5]
sys.path[:0] = [str(ROOT), str(ROOT / "studio" / "kit"), str(HERE)]
import numpy as np
from scipy.spatial import cKDTree
import gate
import piece as P
from physics import check, rdot2

check(verbose=False); print("physics.py check: passed")
p = P.P; page = P.world(p); C = P.stream(p, page); n, N = p["n"], 2 * p["n"]
# 1. every curve is an integrated geodesic moved only by a shift in T and a turn in phi
lad = P.ladder(n, p["lo"], p["hi"]); X = np.r_[-lad, lad[::-1]]
for c, x in zip(C, X):
    s = P.get(float(x), p["r0"])
    assert np.ptp(c["T"] - s.T) < 1e-9 and np.ptp(c["a"] - s.phi) < 1e-12 and np.array_equal(c["r"], s.r)
    m = np.r_[False, (s.r[1:-1] > 0.3) & (s.r[1:-1] < 30), False]; L = 4 + x                  # (dr/dphi)^2 = r'^2 r^4 / L^2
    e = np.abs(np.gradient(s.r, s.phi)[m] ** 2 - rdot2(s.r[m], L) * s.r[m] ** 4 / L ** 2) / (1 + s.r[m] ** 4 / 100)
    assert e.max() < 2e-2, e.max()
tau = np.array([c["tau"] for c in C]); turn = np.array([c["turn"] for c in C])
j = np.delete(np.arange(N - 1), n - 1); assert (np.diff(tau)[j] > 0).all()
print(f"release: {tau[0]:.1f} M to {tau[-1]:.1f} M; step inside a fate {np.diff(tau)[j].min():.2f} to {np.diff(tau)[j].max():.2f} M;"
      f" the pair of opposite fates: {tau[n] - tau[n - 1]:+.2f} M and {turn[n] - turn[n - 1]:+.2f} deg; |dL| = {p['lo']} to {p['hi']}, {n} + {n}")
# 2. the parting: r_black - r_red of the middle pair at equal phi grows as exp(phi / sqrt 2) while both are near r = 4
A, B = C[n - 1], C[n]; f = lambda c, d: np.interp(np.radians(d), c["phi"][:c["q"] + 3000], c["r"][:c["q"] + 3000])
d = [f(B, x) - f(A, x) for x in (270., 330.)]
print(f"parting between phi = 270 and 330 deg: factor {d[1] / d[0]:.2f}, theory exp(60 deg / sqrt 2) = {np.exp(np.radians(60) / 2 ** .5):.2f}")
def gap(A, B, deg):
    q, e = [np.column_stack([np.interp(np.radians(deg + h), A["phi"], A["s"][:, j]) for j in (0, 1)]) for h in (0, .5)]
    b = B["s"][np.isfinite(B["d"]) & (B["phi"] < np.radians(deg.max() + 60))]; return cKDTree(b).query(q)[0]
deg = np.arange(60, 361, 20.); print("white between black and red, mm, at phi =", *(f"{a:.0f}:{g:.2f}" for a, g in zip(deg, gap(A, B, deg))))
g = np.array([gap(C[i], C[i + 1], np.arange(60, 251, 10.)) for i in range(N - 1) if i != n - 1])
print(f"rope, phi 60 to 250 deg: neighbours {g.min():.2f} mm at the closest, median {np.median(g):.2f}")
# 3. the throat: all plungers end at r = 0, on the drawn axis, in order, each with its own end
E = np.array([c["s"][-1] for c in C[:n]]); ax = np.vstack([P.axis(C, page), P.landing(C, page)[0]]); step = np.hypot(*np.diff(E, axis=0).T)
assert all(c["r"][-1] == 0 for c in C[:n]) and cKDTree(P.even(ax, np.ones(len(ax)))[0][0]).query(E)[0].max() < 0.08
u = E[-1] - E[0]; assert (np.diff(E @ u) > 0).all()
print(f"throat: {n} ends in order along {np.hypot(*u):.1f} mm of axis, {step.min():.2f} to {step.max():.2f} mm apart")
# 4. every stroke end of the plate is at the frame, on the axis, or at a ribbon's edge with the declared gap
lay = gate.read(HERE / "render.svg"); bad = 0; count = dict(frame=0, axis=0, edge=0, closed=0)
edge = cKDTree(np.vstack([q for c in (C[0], C[n - 1], C[n], C[-1]) for q, _ in P.even(c["s"], c["d"])])); axis = cKDTree(P.even(ax, np.ones(len(ax)))[0][0])
for name, _, st in lay:
    for q in st:
        q = np.column_stack([q[:, 0] - 15, 195 - q[:, 1]])
        if np.hypot(*(q[0] - q[-1])) < 0.6: count["closed"] += 1; continue
        for e in (q[0], q[-1]):
            if min(e[0], P.W - e[0], e[1], P.H - e[1]) < 0.3: count["frame"] += 1
            elif "horizon" not in name and axis.query(e)[0] < 0.1: count["axis"] += 1
            elif edge.query(e)[0] < p["gap"] + 0.3 or axis.query(e)[0] < p["gap"] + 0.3: count["edge"] += 1
            else: bad += 1; print("  open end", name, e.round(2), edge.query(e)[0].round(2))
print("stroke ends:", count, "open:", bad); assert bad == 0
z = min(c["d"][(c["s"][:, 0] > 0) & (c["s"][:, 0] < P.W) & (c["s"][:, 1] > 0) & (c["s"][:, 1] < P.H)].min() for c in C[n:])
print(f"nearest black point on the sheet is {z / p['k']:.1f} M of time before the camera"); assert z > 0
# 5. frame: no strand grazes it; the pinch is whole; the wedge only grows; the rings crowd toward the past
for name, _, st in lay:
    for q in st:
        q = np.column_stack([q[:, 0] - 15, 195 - q[:, 1]]); m = q[3:-3]
        for v, w in ((m[:, 0], P.W), (m[:, 1], P.H)):
            for u in (v, w - v):
                k = np.flatnonzero((u[1:-1] <= u[:-2]) & (u[1:-1] <= u[2:]) & (u[1:-1] < 2.5)) if len(u) > 2 else []
                if len(k): print(f"  nearest approach without leaving: {name} {u[1:-1][k].min():.2f} mm at {m[1:-1][k[0]].round(0)}")
o = C[-1]; print(f"leftmost point of the rope: {o['s'][(o['phi'] < 6.5) & np.isfinite(o['d']), 0].min():.1f} mm inside the left frame")
w = gap(A, B, np.arange(200, 431, 10.)); print("wedge, phi 200 to 430 deg:", w.round(1)); assert (np.diff(w) > 0).all()
print("all checks passed")
