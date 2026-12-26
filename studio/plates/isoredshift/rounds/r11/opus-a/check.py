"""Checks on the delivered plate, read back from render.svg with solvers that share no code with the drawing.
Run: OMP_NUM_THREADS=1 uv run python studio/plates/isoredshift/rounds/r11/opus-a/check.py"""
import re, sys
from pathlib import Path
import numpy as np
D = Path(__file__).resolve().parent; sys.path[:0] = [str(D), str(D.parents[4] / "kit"), str(D.parents[5])]
import piece as P, field
from scipy.integrate import solve_ivp, quad
from scipy.spatial import cKDTree
from eventHorizon.physics.fast_geodesics import redshift_vec

I = np.radians(P.INCL); O, EX, EY = np.array([0, np.sin(I), np.cos(I)]), np.array([1., 0, 0]), np.array([0, -np.cos(I), np.sin(I)])
rng = np.random.default_rng(3); o = field.Orbits(); disk = field.Disk(P.INCL)


def trace(x, y):
    """Sight line at image point (x, y), followed from far away as a path in space: where it first meets the disk plane or r = 2."""
    b = np.hypot(x, y); e = (x * EX + y * EY) / b; pos = lambda t: np.cos(t) * O + np.sin(t) * e
    hor = lambda t, w: w[0] - 0.5; hor.terminal = True
    dsk = lambda t, w: pos(t)[2]; dsk.terminal = True; dsk.direction = -1
    s = solve_ivp(lambda t, w: [w[1], -w[0] + 3 * w[0] ** 2], (0, 7), [0, 1 / b], events=[hor, dsk], rtol=1e-11, atol=1e-13)
    return ("horizon" if len(s.t_events[0]) else "disk"), pos(s.t[-1]) / s.y[0, -1], s.y[0, -1], s.y[1, -1], b


# 1. physics before drawing
w3 = lambda w, b: 2 / np.sqrt(w ** 6 / b ** 2 - w * w + 2)                               # d(angle)/d(sqrt r) on a captured line, counted from r = 0
total = lambda b: quad(w3, 0, 1.5, args=(b,), epsabs=1e-12)[0] + quad(lambda u: 1 / np.sqrt(1 / b ** 2 - u * u + 2 * u ** 3), 0, 1 / 2.25, epsabs=1e-12)[0]
B = (.05, .3, 1., 2., 3., 3.9)
print("r on captured lines, table / quadrature - 1:", max(abs(o.near(np.array([b]), np.array([total(b) - quad(w3, 0, r ** .5, args=(b,), epsabs=1e-12)[0]]))[0] / r - 1) for b in B for r in (.05, .5, 1.5, 2.1)))
turn = lambda b: quad(lambda u: 1 / np.sqrt(1 / b ** 2 - u * u * (1 - 2 * u)), 0, .5, epsabs=1e-12)[0]
near, up = disk.landing(np.zeros(6), np.array(B)); print("landing at x = 0, y > 0 (M), against the integral in STUDIO.md:", max(abs(near - 2 * np.sin(I - np.array([turn(b) for b in B])))))
r = np.array([7., 10., 20., 50.]); x = r * .6
print("ln(1+z) minus the package's redshift_vec at r = 7, 10, 20, 50:", -np.log(field.energy(r, x, r * .9, 1.0, I)) - np.log(redshift_vec(r, np.arcsin(.6 / .9), I, 1.0, r * .9)))
e = np.array([1e-4, 1e-5]); print("g just outside / inside the horizon, per distance (one slope: it goes smoothly through 0):", field.energy(2 + e, 1., 3., 1., I) / e, field.energy(2 - e, 1., 3., 1., I) / e)

# 2. the drawing itself
svg = (D / "render.svg").read_text(); strokes = []
for lay in svg.split("<g ")[1:]:
    col = re.search(r'stroke="(#\w+)"', lay).group(1)
    strokes += [(col, np.array([c.split(",") for c in q.split()], float)) for q in re.findall(r'points="([^"]+)"', lay)]
world = lambda q: (np.column_stack([q[:, 0] - 15, 195 - q[:, 1]]) / P.K + P.WIN[:2]) @ P.TURN.T
closed = [np.hypot(*(q[0] - q[-1])) < .02 for _, q in strokes]
g = lambda q: disk.field(*world(q).T)[0]
rims = [i for i, ((c, q), cl) in enumerate(zip(strokes, closed)) if cl and c == P.RED and np.abs(g(q)).max() < 2e-3]; assert len(rims) == 1
rim = cKDTree(P.densify(strokes[rims[0]][1], .02)); page = lambda q: np.minimum(np.minimum(q[:, 0] - 15, 282 - q[:, 0]), np.minimum(q[:, 1] - 15, 195 - q[:, 1]))
end, cuts, tip = dict(frame=0, rim=0, loose=0), [], []
for i, ((c, q), cl) in enumerate(zip(strokes, closed)):
    if cl: continue
    e = q[[0, -1]]; a, h = page(e), rim.query(e)[0]; end["frame"] += int((a < .03).sum()); end["rim"] += int((h < .32).sum()); end["loose"] += int((np.minimum(a, h) >= .32).sum())
    if (h < .32).all(): cuts.append(i); tip += list(h)
lens = sorted((round(P.length([q]), 1), c) for (c, q), cl in zip(strokes, closed) if not cl)
print("strokes", len(strokes), "| closed", sum(closed), "| open ends", end, "| black tips stop", round(min(tip), 2), "to", round(max(tip), 2), "mm from the middle of the red rim line (pen 0.3)")
print("shortest coloured pieces, mm:", [l for l in lens if l[1] != P.BLACK][:3], "| shortest black:", [l for l in lens if l[1] == P.BLACK][:2])
spread, lean = [], []
for i in cuts:
    q = world(strokes[i][1]); v = [trace(*q[k]) for k in (len(q) // 6, len(q) // 2, 5 * len(q) // 6)]; assert all(k[0] == "horizon" for k in v)
    v = [np.degrees(np.arctan2(k[1][1], k[1][2] + P.HINGE)) for k in v]; spread.append(np.ptp(v)); lean.append(np.mean(v))
print(len(cuts), "cuts of the horizon: the lean of the sheet varies along one line by at most", round(max(spread), 4), "deg; steps", round(np.diff(np.sort(lean)).min(), 3), "to", round(np.diff(np.sort(lean)).max(), 3), "deg")
worst = []
for i, (c, q) in enumerate(strokes):
    if c == P.BLACK or i == rims[0]: continue
    v = []
    for p in world(q)[(rng.random(3) * len(q)).astype(int)]:
        k, pt, u, du, b = trace(*p); assert k == "disk"
        if u < .45: v.append(-np.log(field.energy(np.array([1 / u]), p[0], b, np.sign(du), I))[0])
    if len(v) > 1: worst.append(np.ptp(v)); assert all((t > 0) == (c == P.RED) for t in v)
print("coloured lines: ln(1+z) varies along a line by at most", round(max(worst), 5), "median", round(float(np.median(worst)), 6), "| red", sum(c == P.RED for c, _ in strokes), "blue", sum(c == P.BLUE for c, _ in strokes))
S = [P.densify(q, .1) for _, q in strokes]; n = np.concatenate([np.full(len(q), i) for i, q in enumerate(S)]); A = np.vstack(S)
for name, m in (("coloured lines", np.array([c != P.BLACK for c, _ in strokes])[n]), ("cuts among themselves", np.isin(n, cuts))):
    Q, k = A[m], n[m]; d, j = cKDTree(Q).query(Q, k=14, distance_upper_bound=1.2); ok = np.isfinite(d) & (k[np.minimum(j, len(Q) - 1)] != k[:, None])
    print("closest approach,", name, round(float(np.where(ok, d, 9).min()), 3), "mm")
last = sorted((i for i, (c, q) in enumerate(strokes) if c == P.RED and closed[i] and i != rims[0]), key=lambda i: rim.query(strokes[i][1])[0].min())[0]; d = rim.query(P.densify(strokes[last][1], .1))[0]
print("last red line to the red rim:", round(d.min(), 2), "to", round(d.max(), 2), "mm")
