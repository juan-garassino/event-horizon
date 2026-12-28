"""Numeric checks of every claim the plate makes. Run: OMP_NUM_THREADS=1 uv run python <this file>. Reads render.svg for the last one."""
import sys
from pathlib import Path
import numpy as np
D = Path(__file__).resolve().parent; sys.path[:0] = [str(D), str(D.parents[5]), str(D.parents[4] / "kit")]
from scipy.integrate import solve_ivp
from scipy.spatial import cKDTree
import ripples
from cone import rays
from physics import G_out
from piece import P, escape_angle

rb, rr = P["rb"], P["rr"]
LE = lambda r0, a: r0 * np.sin(a) / (1 - np.sqrt(2 / r0) * np.cos(a))


def ray(r0, a, T1):
    """independent integrator (scipy, tight tolerance): r along one ray"""
    ev = lambda t, z: np.hypot(z[0], z[1]) - 0.01
    ev.terminal = True
    return solve_ivp(lambda t, z: ripples.rhs(*z), (0, T1), [r0, 0, np.cos(a), np.sin(a)], rtol=1e-11, atol=1e-13, events=ev, dense_output=True)


# 1 black: the two edge rays of the white are L/E = 3 sqrt 3; a hair inside escapes, a hair outside falls in
ab = escape_angle(rb); print(f"escape angle at r={rb}: {np.degrees(ab):.3f} deg, L/E = {LE(rb, ab):.6f}, 3 sqrt 3 = {27 ** .5:.6f}")
for f in (0.999, 1.001):
    z = ray(rb, ab * f, 90.0); r = np.hypot(z.y[0, -1], z.y[1, -1]); print(f"  {f} x that angle: r = {r:.2f} at T = {z.t[-1]:.1f}", "escapes" if r > 6 else "falls in")
    assert (r > 6) == (f < 1)

# 2 red: every ray of the inner flash goes to r = 0; the last one at the closed form -G_out(rr)
a = np.r_[0, np.geomspace(1e-4, np.pi, 300)]; end = np.array([(lambda z: (z.t[-1], np.hypot(z.y[0, -1], z.y[1, -1]), np.hypot(z.y[0], z.y[1]).max()))(ray(rr, q, 60.0)) for q in a])
life = -G_out(rr); print(f"inner flash r={rr}: {len(a)} directions, largest final r = {end[:, 1].max():.4f}, largest r ever = {end[:, 2].max():.4f}, last arrival T = {end[:, 0].max():.4f}, closed form {life:.4f}")
assert end[:, 1].max() < 0.0101 and end[:, 2].max() < 2 and abs(end[:, 0].max() - life) < 0.02

# 3 how the code's own rays stop: at r = 0, or on the axis behind the hole
w = rays(rr, a, life + 1); xe = np.array([q[-1, 0] for q in w]); te = np.array([q[-1, 2] for q in w])
print(f"rays(): stop off r = 0 by more than 0.01 M: {np.mean(np.abs(xe) > 0.01):.3f} of the directions, most {np.abs(xe).max():.3f} M ({np.abs(xe).max() * P['k']:.1f} mm), between {np.degrees(a[np.abs(xe) > 0.01]).min() if (np.abs(xe) > 0.01).any() else 0:.1f} and {np.degrees(a[np.abs(xe) > 0.01]).max() if (np.abs(xe) > 0.01).any() else 0:.1f} deg")

# 4 separation near the horizon grows as e^(T/4): two neighbouring outward rays, and the gap r - 2 itself
z0, z1 = ray(2 + 1e-5, 0, 40), ray(2 + 1.001e-5, 0, 40); T = np.linspace(2, 20, 50); s = np.abs(z1.sol(T)[0] - z0.sol(T)[0]); k = np.polyfit(T, np.log(s), 1)[0]
print(f"growth rate of separation at the horizon: {k:.4f} per M (surface gravity 1/4), doubling every {np.log(2) / k:.3f} M (4 ln 2 = {4 * np.log(2):.3f})"); assert abs(k - .25) < 2e-3
b0, b1 = ray(rb, 0, 40), ray(rb, ab / 50, 40); T = np.array([1, 3, 6, 9, 12, 16, 20.]); s = np.hypot(*(b1.sol(T)[:2] - b0.sol(T)[:2])); print("  on the black sheet itself, local doubling time:", dict(zip(T[1:].tolist(), np.round(np.log(2) * np.diff(T) / np.diff(np.log(s)), 2).tolist())), "at r =", np.round(np.hypot(*b0.sol(T)[:2]), 2)[1:])

# 5 the two flashes: how close they start
print(f"flashes {rb - rr:.3f} M apart = {(rb - rr) * P['k']:.1f} mm on paper, r = 2 between them")

ripples.check() if hasattr(ripples, "check") else None

# 6 ends of the lines on the finished sheet
if (D / "render.svg").exists():
    import gate as G
    S = [np.asarray(q) for _, _, st in G.read(D / "render.svg") for q in st]; X = []
    for q in S: l = np.r_[0, np.cumsum(np.hypot(*np.diff(q, axis=0).T))]; e = np.arange(0, l[-1], .05); X.append(np.column_stack([np.interp(e, l, q[:, i]) for i in (0, 1)]))
    A = np.vstack(X); who = np.concatenate([np.full(len(x), i) for i, x in enumerate(X)]); pos = np.concatenate([np.arange(len(x)) for x in X]); t = cKDTree(A); n = [0, 0, 0]
    for i, q in enumerate(S):
        for p, e in ((q[0], 0), (q[-1], len(X[i]) - 1)):
            if min(p[0] - 15, 282 - p[0], p[1] - 15, 195 - p[1]) < 0.6: n[0] += 1
            elif any(who[j] != i or abs(pos[j] - e) > 60 for j in t.query_ball_point(p, 0.36)): n[1] += 1
            else: n[2] += 1; print("  loose end", p.round(1))
    print(f"line ends: {n[0]} on the frame, {n[1]} on another line, {n[2]} loose"); assert n[2] == 0

# 7 where r = 2 falls on the sheet: light aimed straight out from r = 2 stays there and is the vertical line x = x2; ink on either side of it
if (D / "render.svg").exists():
    a, e, k = np.radians(P["azim"]), np.radians(P["elev"]), P["k"]; x2 = 15 + 2 * np.cos(a) * k + P["ox"]; L = {c: [np.asarray(q) for q in st] for _, c, st in G.read(D / "render.svg")}
    print(f"r = 2 (straight out) is the page line x = {x2:.1f} mm, from y = {195 - (2 * np.sin(a) * np.sin(e) * k + P['oy']):.1f} mm upward")
    for y in (162.003, 160.003, 150.003, 140.003, 130.003, 120.003, 110.003, 100.003, 95.003):      # off the grid of the vertices
        X = {}
        for c, st in L.items(): X[c] = np.array(sorted(q[j, 0] + (y - q[j, 1]) * (q[j + 1, 0] - q[j, 0]) / (q[j + 1, 1] - q[j, 1]) for q in st for j in np.flatnonzero((q[:-1, 1] - y) * (q[1:, 1] - y) < 0)))
        (red,), (blk,) = [[v for c, v in X.items() if (c == "#c8102e") == s] for s in (True, False)]; r = red.max(); b = blk[blk > r].min(); print(f"  y = {y:.0f}: red ends {r:.1f}, black starts {b:.1f}, bare paper {b - r:.1f} mm")
print("ok")
