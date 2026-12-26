"""Numeric check of what piece.py draws, against the plate's tested physics (studio/plates/last-thread/data/physics.py).
Run: OMP_NUM_THREADS=1 uv run python -B studio/plates/last-thread/rounds/r06/opus-a/check.py"""
import sys
from pathlib import Path
import numpy as np
sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent; REPO = HERE.parents[5]
sys.path[:0] = [str(REPO), str(REPO / "studio" / "kit"), str(HERE), str(HERE.parents[2] / "data")]
import physics as ph
import piece as p

rng = np.random.default_rng(0)
for i, (T, n, share, _) in enumerate(p.SHELLS):
    # 1. the profile used is the tube of the tested physics: hoop t = T at the moment r
    eta = rng.uniform(0.05, 3.0, 2000); r = ph.r_of_eta(eta); x = ph.tube(r, T, 0.0)[:, 0]
    assert np.abs(p.prof(x, T) - r).max() < 1e-9 and np.abs(p.slope(x, T) - (p.prof(x + 1e-6, T) - p.prof(x - 1e-6, T)) / 2e-6).max() < 1e-4 * np.abs(p.slope(x, T)).max()
    # 2. the ray cast surface: random cells, back to 3D, lie on that profile and project back to their own cell
    d = p.cast(T, i == 0, 200 if i == 0 else 70); j, k = np.nonzero(np.isfinite(d)); s = rng.integers(0, len(j), 4000); j, k = j[s], k[s]
    X = p.U[j, k] * p.C + d[j, k] * p.S; w = d[j, k] * p.C - p.U[j, k] * p.S; v = p.V[j, k]
    res = np.abs(np.hypot(w, v) - p.prof(X, T)); q, _, _ = p.paper(X, np.hypot(w, v), np.arctan2(v, w))
    back = np.hypot(q[:, 0] - p.XS[k], q[:, 1] - p.YS[j]); print(f"T={T}: ray cast residual {res.max():.1e} M, projection {back.max():.1e} mm, page covered {np.isfinite(d).mean():.3f}")
    assert res.max() < 1e-5 and back.max() < 1e-6
    # 3. a sheaf edge is a light ray: it has turned light_turn(r) since the horizon
    phi0 = 1.234; q, uv, d1, ok, xr, psi = p.ray(phi0, T, i > 0); m = xr > 1e-6
    assert np.abs((phi0 - psi[m]) - ph.light_turn(p.prof(xr[m], T))).max() < 1e-6

# 4. the red: first ray from the top (90 deg) of the horizon hoop; where the body closes it is at the lower edge
T = p.SHELLS[0][0]; x = np.linspace(1, 9, 800001); wide = 2 * p.prof(x, T) * p.MM; f = x[np.argmax(wide < p.FUSE)]
eta = 2 * np.degrees(np.arctan(f / T)); tau = ph.tau_of_r(p.prof(f, T))
print(f"body {p.FUSE} mm wide at x = {f:.3f} M, {f * p.C * p.MM:.0f} mm along the axis: red has turned {eta:.1f} deg of 180, stands at {90 - eta:.1f} deg "
      f"({np.sin(np.radians(eta - 90)) * wide[np.argmax(wide < p.FUSE)] / 2:.3f} of {p.FUSE / 2} mm below the axis); clock {100 * tau / np.pi:.3f} % of its time")
assert abs(ph.light_turn(0.0) - np.pi) < 1e-12 and eta < 180
# 5. half widths of the five forms at the right frame, mm
end = (1 - p.CX) * 267 / p.CT
for T, *_ in p.SHELLS:
    x = np.linspace(0.05, 9, 90001); c = p.slope(x, T) * p.S / p.C; g = np.abs(c) < 1; u = (x * p.C - p.prof(x, T) * c * p.S)[g] * p.MM; h = (p.prof(x, T) * np.sqrt(1 - np.clip(c, -1, 1) ** 2))[g] * p.MM
    print(f"T={T}: half width at the right frame {np.interp(end, u, h):.2f} mm")
print("all checks passed")
