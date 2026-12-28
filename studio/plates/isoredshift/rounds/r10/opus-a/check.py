"""Checks on the delivered plate, read back from render.svg against solvers that share no code with the drawing.
Run: OMP_NUM_THREADS=1 uv run python studio/plates/isoredshift/rounds/r10/opus-a/check.py"""
import re, sys
from pathlib import Path
import numpy as np
D = Path(__file__).resolve().parent; sys.path[:0] = [str(D), str(D.parents[4] / "kit"), str(D.parents[5])]
import piece as P, field
from scipy.integrate import solve_ivp, quad
from scipy.spatial import cKDTree
from eventHorizon.physics.fast_geodesics import redshift_vec

I = np.radians(P.INCL); O, EX, EY = np.array([0, np.sin(I), np.cos(I)]), np.array([1., 0, 0]), np.array([0, -np.cos(I), np.sin(I)])
rng = np.random.default_rng(3)


def trace(x, y):
    """Sight line at image point (x, y), followed as a path in space from the eye: where it first meets the disk plane or r = 2M."""
    b = np.hypot(x, y); e = (x * EX + y * EY) / b; pos = lambda t: np.cos(t) * O + np.sin(t) * e
    hor = lambda t, w: w[0] - 0.5; hor.terminal = True
    disk = lambda t, w: pos(t)[2]; disk.terminal = True; disk.direction = -1
    s = solve_ivp(lambda t, w: [w[1], -w[0] + 3 * w[0] ** 2], (0, 7), [0, 1 / b], events=[hor, disk], rtol=1e-11, atol=1e-13)
    t, u = s.t[-1], s.y[0, -1]
    return ("horizon" if len(s.t_events[0]) else "disk"), pos(t) / u, u, s.y[1, -1], b


def shift(p, u, du, x, b):
    r = np.array([1 / u]); return float(np.log(field.one_plus_z(r, np.array([x]), np.array([b]), np.array([np.sign(du)]), I))[0])


# 1. turn of a captured ray before it reaches the horizon: the formula in STUDIO.md against the drawing's table
f = P.Field()
err = [float(f.land.turn(b)) - quad(lambda u: 1 / np.sqrt(1 / b ** 2 - u * u * (1 - 2 * u)), 0, .5, epsabs=1e-12)[0] for b in (.3, 1, 2, 3, 3.8, 4.5)]
print("turn before the horizon, table minus integral (rad):", np.max(np.abs(err)))
r = np.array([7., 10., 20., 50.]); x = r * .6
print("ln(1+z) minus package redshift_vec at r = 7, 10, 20, 50:", np.log(field.one_plus_z(r, x, r * .9, 1.0, I)) - np.log(redshift_vec(r, np.arcsin(.6 / .9), I, 1.0, r * .9)))

# 2. the drawing itself
svg = (D / "render.svg").read_text(); strokes = []
for lay in svg.split("<g ")[1:]:
    col = re.search(r'stroke="(#\w+)"', lay).group(1)
    strokes += [(col, np.array([c.split(",") for c in q.split()], float)) for q in re.findall(r'points="([^"]+)"', lay)]
world = lambda q: (np.column_stack([q[:, 0] - 15, 195 - q[:, 1]]) / P.K + P.WIN[:2]) @ P.TURN.T
rim = cKDTree(np.vstack([P.densify(q, .002) for q in f.rim]) @ P.TURN.T)
page = lambda q: np.minimum(np.minimum(q[:, 0] - 15, 282 - q[:, 0]), np.minimum(q[:, 1] - 15, 195 - q[:, 1]))
closed = [np.hypot(*(q[0] - q[-1])) < .02 for _, q in strokes]; miss = []; cuts, colour, end = [], [], dict(frame=0, rim=0, loose=0)
for (c, q), cl in zip(strokes, closed):
    if cl: continue
    e = q[[0, -1]]; a, h = page(e), rim.query(world(e))[0] * P.K; miss += list(np.minimum(a, h))
    end["frame"] += int((a < .05).sum()); end["rim"] += int(((h < .05) & (a >= .05)).sum()); end["loose"] += int((np.minimum(a, h) >= .05).sum())
    if (h < .05).all(): cuts.append(q)
print("strokes", len(strokes), "closed", sum(closed), "open ends", end, "largest miss mm", round(max(miss), 3), "| shortest open stroke mm", round(min(P.length([q]) for (_, q), cl in zip(strokes, closed) if not cl), 1))
spread = []; at = []
for q in cuts:
    w = world(q); w = w[[len(w) // 6, len(w) // 2, 5 * len(w) // 6]]; g = [trace(*p) for p in w]
    assert all(k[0] == "horizon" for k in g); v = [k[1][1] for k in g]; spread.append(np.ptp(v)); at.append(np.mean(v))
print(len(cuts), "cuts of the horizon; distance towards us varies along a cut by at most", round(max(spread), 5), "M; steps from", round(np.diff(np.sort(at)).min(), 4), "to", round(np.diff(np.sort(at)).max(), 4), "M")
worst = []
for c, q in strokes:
    if c == P.BLACK: continue
    w = world(q); w = w[(rng.random(3) * len(w)).astype(int)]; v = []
    for p in w:
        k, pt, u, du, b = trace(*p); assert k == "disk"
        if u < .45: v.append(shift(pt, u, du, p[0], b))
    if len(v) > 1: worst.append(np.ptp(v)); assert all((t > 0) == (c == P.RED) for t in v)
print("coloured lines: ln(1+z) varies along a line by at most", round(max(worst), 5), "median", round(float(np.median(worst)), 6))
S = [P.densify(q, .1) for _, q in strokes]; n = np.concatenate([np.full(len(q), i) for i, q in enumerate(S)]); A = np.vstack(S)
isrim = n == next(i for i, ((c, q), cl) in enumerate(zip(strokes, closed)) if cl and c == P.BLACK)
for name, m in (("coloured lines and rim", np.isin(n, [i for i, (c, _) in enumerate(strokes) if c != P.BLACK]) | isrim), ("cuts among themselves", np.isin(n, [i for i, (_, q) in enumerate(strokes) if any(q is k for k in cuts)]))):
    B, k = A[m], n[m]; d, j = cKDTree(B).query(B, k=14, distance_upper_bound=1.2); o = np.isfinite(d) & (k[np.minimum(j, len(B) - 1)] != k[:, None])
    print("closest approach,", name, round(float(np.where(o, d, 9).min()), 3), "mm")

# 3. where the ghost image is, and what covers it (image angle from straight down, unrolled)
d = f.d; b = np.linspace(.05, 9, 30001)
for deg in (0, 90, 180):
    a = np.full_like(b, np.radians(deg)); u1, _ = d.field(0, b, a); u2, _ = d.field(1, b, a); k = (u1 < .5) & (u2 < .5) & (u2 > 1 / 150)
    print(f"ghost at {deg:3d} deg: b = {b[k].min():.2f} to {b[k].max():.2f} M (rim at {b[np.argmax(u1 < .5)]:.2f} M), behind gas at r = {1 / u1[k].max():.1f} to {1 / u1[k].min():.1f} M")
