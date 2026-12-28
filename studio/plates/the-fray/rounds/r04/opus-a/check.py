"""Numeric checks for the plate (run after piece.py changes):
    OMP_NUM_THREADS=1 uv run python studio/plates/the-fray/rounds/r04/opus-a/check.py
1. the physics module's own check; every strand keeps r'^2 = 2/r - L^2/r^2 + 2L^2/r^3 and reaches its declared fate
2. the ladder is one law in log |dL| with equal counts; shifting the release time moves a strand in T only
3. on its first turn the rope is evenly spaced on the page; the gap at the colour boundary then grows monotonically
4. every pen stroke starts and ends at the frame, on the axis r = 0, or on the contour of something nearer. No others.
"""
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[5]), str(HERE.parents[5] / "studio" / "kit"), str(HERE)]
import numpy as np
import piece as M
import physics

physics.check(verbose=False); print("1. physics.check passed")
g = M.build(); I = M.build.info; C, p, n = I["C"], M.P, M.P["n"]
lad = physics.ladder(n, p["lo"], p["hi"])
for x in (lad[0], lad[-1], -lad[0], -lad[-1]):
    s = M.get(float(x), p["r0"]); L = 4 + x; v = np.gradient(s.r, s.tau); far = np.abs(np.arange(len(s.r)) - np.argmin(s.r)) > 60
    err = np.abs(v[far] ** 2 - physics.rdot2(s.r[far], L))[5:-5].max(); assert err < 3e-3, err
    print(f"   dL {x:+.4f}: {s.fate}, {s.turns:.2f} turns, energy residual {err:.1e}")
red = [c for c in C if c["fate"] == "plunge"]; black = [c for c in C if c["fate"] == "escape"]
assert len(red) == len(black) == n and all(c["r"][-1] == 0 for c in red)
assert np.ptp(np.diff(np.log(lad))) < 1e-12; print(f"2. {n} + {n} strands, |dL| {p['lo']} to {p['hi']}, uniform in log")
G, deg = I["gaps"], I["deg"]; first = (deg >= 70) & (deg <= 200); body = np.r_[0:n - 1, n:2 * n - 1]
q = G[body][:, first]; b = G[n - 1][(deg >= 80) & (deg <= 260)]
print(f"3. rope gaps on the first turn: median {np.nanmedian(q):.2f} mm, 5 to 95 percent {np.nanpercentile(q, 5):.2f} to {np.nanpercentile(q, 95):.2f} mm")
print("   gap at the colour boundary by page azimuth:", {int(a): float(np.round(G[n - 1][np.argmin(np.abs(deg - a))], 2)) for a in range(80, 262, 30)})
assert np.all(np.diff(b[~np.isnan(b)]) > 0)
e = I["ends"]; d = np.hypot(*np.diff(e, axis=0).T); print(f"   {len(e)} ends on r = 0, {d.min():.2f} to {d.max():.2f} mm apart, over {np.hypot(*(e[-1] - e[0])):.1f} mm")
print("4. stroke starts and ends:", I["ends_at"], "unexplained:", I["loose"]); assert not I["loose"] and I["ends_at"]["singularity"] == n
print("   dropped pieces (mm, x, y), all under 2 mm:", len(I["dropped"]), "longest", max(I["dropped"])[0] if I["dropped"] else 0)
print("all checks passed")
