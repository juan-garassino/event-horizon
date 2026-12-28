"""Numeric checks of everything the plate draws (M = 1, G = c = 1). Run: uv run python check_physics.py"""
import numpy as np
from scipy.integrate import solve_ivp, quad

R0H = 8.69
C = R0H ** 1.5 - 2 ** 1.5
T = C / (1.5 * np.sqrt(2))                              # time since the lattice was let go

# 1. the fall. Schwarzschild radial geodesic from rest at infinity, E = 1, in its own clock: r'' = -M / r^2 (exact in GR)
err = 0
for r0 in np.linspace(R0H, 80, 40):
    s = solve_ivp(lambda t, y: [y[1], -1 / y[0] ** 2], (0, T), [r0, -np.sqrt(2 / r0)], rtol=1e-11, atol=1e-12)
    err = max(err, abs(s.y[0, -1] - (r0 ** 1.5 - C) ** (2 / 3)))
print("fall law, largest error (M):", f"{err:.1e}"); assert err < 1e-7

# 2. the slice of constant rain time is flat: g_rr = 1, so distance along a radius is r itself, through r = 2 and down to 0
f = lambda r: 1 - 2 / r
grr = lambda r: 1 / f(r) - f(r) * (np.sqrt(2 / r) / f(r)) ** 2      # ds^2 on dT = 0, with dt = -sqrt(2/r)/f dr
r = np.r_[np.linspace(.05, 1.95, 50), np.linspace(2.05, 40, 50)]
print("flat slice, largest |g_rr - 1|:", f"{np.abs(grr(r) - 1).max():.1e}"); assert np.abs(grr(r) - 1).max() < 1e-9

# 3. black arcs: v = sqrt(2/r) in steps of 0.01 c; r = 2/v^2; v = 1 at the horizon; spacing on paper at 15 mm per M
v = np.arange(1, .38, -.01); rr = 2 / v ** 2
print("spacing at the horizon (mm):", round((rr[1] - rr[0]) * 15, 3), "at r = 4:", round(4 / .7071 ** 3 * .01 * 15, 2), "at r = 10:", round(4 / .4472 ** 3 * .01 * 15, 2))
assert np.allclose(np.sqrt(2 / rr), v)

# 4. red rings: time left before r = 0. From r it is (2/3) r^1.5 / sqrt 2; from the horizon 4/3 M
left = lambda r: quad(lambda x: np.sqrt(x / 2), 0, r)[0]
print("time left at the horizon (M):", round(left(2), 6)); assert abs(left(2) - 4 / 3) < 1e-9
N = 24
for j in (1, 7, 20, 24): assert abs(left(2 * (j / N) ** (2 / 3)) - 4 / 3 * j / N) < 1e-9

# 5. squeeze and stretch of a bar: across r/r0 -> 0, along dr/dr0 = sqrt(r0/r) -> infinity at r = 0
for r0 in (9.0, 8.0, 20.0):
    h = 1e-5; g = lambda x: (x ** 1.5 - C) ** (2 / 3) if x ** 1.5 > C else 0
    if g(r0) > 0: assert abs((g(r0 + h) - g(r0 - h)) / 2 / h - np.sqrt(r0 / g(r0))) < 1e-4
print("already at r = 0 now: everything that started inside", round(C ** (2 / 3), 3), "M; fall so far", round(T, 2), "M")

# 6. how much is not drawn at the centre: the arms stop 0.95 mm from it on the page (15 mm per M); sixteen 0.3 mm pens side by side fill that circle
e = 0.95 / 15; print("undrawn at the centre (M):", round(e, 3), "= share of the time left:", round(left(e) / left(2), 4)); assert 2 * np.pi * .95 > 16 * .3

# 7. where each arm crosses r = 2M on the page (mm from the centre): there its outline changes from black to red
from pathlib import Path; import sys
sys.path[:0] = [str(Path(__file__).resolve().parents[6]), str(Path(__file__).parent), str(Path(__file__).resolve().parents[5] / "kit")]
import piece as p
x = []
for P, k in p.rods():
    if k.min() > 0: continue
    s, d, m = p.view(P); r = np.linalg.norm(P, axis=1); i = np.flatnonzero(np.diff((r < 2).astype(int)))
    x += [round(float(np.hypot(*(s[j] - p.HOLE))), 1) for j in i]
print(len(x), "arms; crossings, mm from the centre:", sorted(x))
