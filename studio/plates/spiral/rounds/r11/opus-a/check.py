"""Numeric checks of what is new in this round. Run: OMP_NUM_THREADS=1 uv run python <this file>"""
import numpy as np
import piece as Q
from scipy.integrate import solve_ivp
from scipy.spatial import cKDTree
H, P, TAU, I = Q.H, Q.P, Q.TAU, Q.INCL
H.check()

(kp, kr, ka, kF), (rp, rr, ra, rF) = (Q.resample(*g()) for g in (Q.black, Q.red))
# 1. both threads only ever fall
assert np.all(np.diff(kr) < 1e-9) and np.all(np.diff(rr) < 1e-9); print(f"r falls all the way: black {kr[0]:.0f}M, red {rr[0]:.0f}M at the frame, both to 2M")

# 2. black is nearer: at every place where the two centre lines cross, shoot that one light ray and see what it meets first
o, right, up = H.axes(I)
for i, j in [m for m in Q.meetings(rp, kp) if rr[m[0]] > 2.2]:
    x, y = (rp[i] - Q.AT) / Q.S; c, q = np.cos(Q.ROLL), np.sin(Q.ROLL); X, Y = c * x - q * y, -(q * x + c * y); b, al = np.hypot(X, Y), np.arctan2(X, -Y)
    t = np.sin(al) * right - np.cos(al) * up; z = lambda s: np.cos(s) * o[2] + np.sin(s) * t[2]
    s = solve_ivp(lambda s, v: [v[1], 3 * v[0] ** 2 - v[0]], (0, 6.1), [0, 1 / b], rtol=1e-10, atol=1e-12, dense_output=True, events=[lambda s, v: z(s), lambda s, v: v[0] - .5])
    e = s.t_events[0][:2]; r = 1 / s.sol(e)[0]; assert e[0] < e[1] and abs(r[0] / kr[j] - 1) < .02 and abs(r[1] / rr[i] - 1) < .06, (r, kr[j], rr[i])
    print(f"   ({rp[i][0]:.0f}, {rp[i][1]:.0f}): the ray meets the plane first at {r[0]:.1f}M (black {kr[j]:.1f}M), then at {r[1]:.1f}M (red {rr[i]:.1f}M)")

# 3. drawn height = TALL (F / Fmax)^POWER, measured on the drawn lines, away from crossings and tips
k, r = Q.lines()
for name, xy, p, F in (("black", k, kp, kF), ("red", r, rp, rF)):
    t = Q.tangent(p); n = np.column_stack([np.sin(t), -np.cos(t)]); d, m = cKDTree(p).query(xy); h = np.abs(((xy - p[m]) * n[m]).sum(1)); want = Q.TALL * F ** Q.POWER; out = []
    for a in range(400, len(p) - 400, 300):
        if want[a] < 1.2: continue
        w = np.abs(m - a) < 60
        if w.sum() > 60: out.append(2 * h[w].max() / want[a])
    print(f"{name}: drawn height over the law, middle {np.median(out):.3f}, 5 to 95 % of places {np.percentile(out, 5):.2f} to {np.percentile(out, 95):.2f}")

# 4. the turns on the hole: inside the oval, never closer than 0.45 mm, and true parallels near the pole
N, at = Q.winding(); f = np.linspace(0, TAU * (N - .12), 120000); w = at(f / TAU, f); s = Q.arc(w); e = np.arange(0, s[-1], .1); z = np.column_stack([np.interp(e, s, c) for c in w.T])
pr = cKDTree(z).query_pairs(.8, output_type="ndarray"); pr = pr[np.abs(pr[:, 0] - pr[:, 1]) > 30]; g = np.hypot(*(z[pr[:, 0]] - z[pr[:, 1]]).T)
print(f"{N:.1f} turns, {s[-1] / 1000:.2f} m, least gap {g.min():.2f} mm"); assert g.min() > .45
for part in (.5, .7, .85):
    u = np.full(400, part); ph = np.linspace(0, TAU, 400); a, b = H.seen(ph, np.pi / 2 * u, np.full(400, 2.), I); print(f"   {part:.0%} of the way up: at most {np.hypot(*(at(N * u, ph) - Q.page(b, a)).T).max():.2f} mm from the true parallel {90 * part:.0f} degrees")
gap = [np.hypot(*(at(np.full(4, x + 1.), q) - at(np.full(4, float(x)), q)).T).round(2) for x in (0, 3, 8, 14) for q in [np.radians([0, 90, 180, 270])]]
print("   gap along four meridians (near, right, far, left) after turn 0, 3, 8, 14:", *gap)
