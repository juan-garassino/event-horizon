"""Numeric checks of what round 11 adds.   OMP_NUM_THREADS=1 uv run python studio/plates/spiral/rounds/r11/opus-b/check.py"""
import sys; sys.dont_write_bytecode = True
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.spatial import cKDTree
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE)); import piece as Z; P = Z.P
sys.path.insert(0, str(HERE.parents[5] / "studio" / "kit")); import gate
C = Z.CFG; I = np.radians(C["incl"]); S = C["S"]
o = np.array([np.sin(I), 0, np.cos(I)]); down = np.array([np.cos(I), 0, -np.sin(I)]); right = np.array([0, 1, 0])


def shoot(b, a):
    """Integrate one light ray backwards from the camera; the point of r = 2 it lands on, and how often it crossed the disk plane outside."""
    s = solve_ivp(lambda t, y: [y[1], 3 * y[0] ** 2 - y[0]], (0, 7), [0, 1 / b], events=[lambda t, y: y[0] - .5], rtol=1e-11, atol=1e-13, dense_output=True)
    psi = s.t_events[0][0]; e = np.cos(a) * down + np.sin(a) * right; ray = lambda x: np.outer(np.cos(x), o) + np.outer(np.sin(x), e)
    return psi, ray([psi])[0], int((np.diff(np.sign(ray(np.linspace(0, psi, 4001))[:, 2])) != 0).sum())


# 1. black on the hole: rays land on the horizon point they stand for, and its equator is the curve the falling line reaches
worst = 0
for lat, phi in ((0, .3), (0, 2.8), (.2, -2.), (.5, 1.), (.9, 3.), (1.2, -1.), (1.5, .4)):
    b, a = (float(np.squeeze(v)) for v in Z.globe(np.array([lat]), np.array([phi]), I)); hit = shoot(b, a)[1]
    worst = max(worst, np.abs(hit - [np.cos(lat) * np.cos(phi), np.cos(lat) * np.sin(phi), np.sin(lat)]).max())
f = np.linspace(0, 2 * np.pi, 721); b, a = Z.globe(0 * f, f, I); d = np.abs(b - P.b(0, a, 0 * f + 2., I)).max() * S
print(f"1. black on the horizon: worst landing error {worst:.1e} of its radius; equator against the falling line's end {d:.1e} mm"); assert worst < 1e-3 and d < .02

# 2. the falls inside 6M: against the tested P.plunge (black) and an independent quadrature of the matter geodesic (red, E = 1)
r, sw = Z.fall(Z.BLACK["E2"], Z.BLACK["L"]); e0 = abs(sw[-1] - P.plunge(2., P.inflow(3.0))[0]); L = Z.RED["L"]
r, sw = Z.fall(1., L); q = quad(lambda u: 1 / np.sqrt(2 * u / L ** 2 - u ** 2 + 2 * u ** 3), 1 / 6, 1 / 2)[0]
u0 = np.sqrt(2 / 6 / L ** 2 - 1 / 36 + 2 / 216); g = solve_ivp(lambda t, y: [y[1], 1 / L ** 2 - y[0] + 3 * y[0] ** 2], (0, sw[-1]), [1 / 6, u0], rtol=1e-11, atol=1e-13)
print(f"2. fall: black differs from P.plunge by {e0:.1e} rad; red (rest far away, L = {L}) sweeps {np.degrees(sw[-1]):.1f} deg, quadrature {np.degrees(q):.1f}, equation of motion ends at r = {1/g.y[0,-1]:.4f}")
assert e0 < 1e-3 and abs(sw[-1] - q) < 1e-4 and abs(1 / g.y[0, -1] - 2) < 1e-3 and L < 4

# 3. red on the hole: every point is a ray that crosses the disk plane once and lands on the half of the horizon that faces away
k, rr, info = Z.lines(report=False); e, b, share = info["ashore"]; crossings, lats = [], []; err = 0
for i in np.linspace(3, len(e) - 4, 60).astype(int):
    psi, hit, n = shoot(b[i], e[i]); crossings.append(n); lats.append(np.degrees(np.arcsin(hit[2]))); err = max(err, abs(psi - P.sweep_angle(e[i], I) - np.pi * share[i]))
print(f"3. red on the horizon, 60 rays: crossed the disk plane {set(crossings)} time(s); latitude {min(lats):.1f} to {max(lats):.1f} deg (never above the equator); "
      f"extra half turn left {share[0]:.3f} -> {share[-1]:.3f}, falling in {100 * (np.diff(share) < 0).mean():.1f}% of steps; angle error {err:.1e} rad; {np.degrees(e[-1]-e[0]):.0f} deg round the sky")
assert set(crossings) == {1} and max(lats) < 1e-3 and (np.diff(share) < 1e-9).all() and err < 5e-3

# 4. one tone law, no muting: the drawn size against CREST sqrt(F / Fmax)
for R in (info["K"], info["R"]):
    j = np.flatnonzero((R["r"] > 6.6))[::500]; want = C["crest"] * np.sqrt(P.flux(R["n"], R["a"][j], R["r"][j], I)[0] / P.flux_peak(I)); m = want > 1.2
    print(f"4. {'black red'.split()[R['n']]}: size / law between {(R['size'][j] / want)[m].min():.3f} and {(R['size'][j] / want)[m].max():.3f}"); assert np.abs(R["size"][j] / want - 1)[m].max() < .03

# 5. the finished plate
layers = {c: st for _, c, st in gate.read(HERE / "render.svg")}; assert [len(s) for s in layers.values()] == [1, 1]
k, r = layers["#111111"][0], layers["#c8102e"][0]; pole = Z.page(*Z.globe(np.array([np.pi / 2]), np.array([0.]), I), C)[0]
print(f"5. strokes 1 + 1; black starts {k[0]} on the frame, ends {k[-1]}, pole {pole.round(1)}; red starts {r[0]}, ends {r[-1]}")
fine = lambda q, h=.05: (lambda s: np.column_stack([np.interp(np.arange(0, s[-1], h), s, z) for z in q.T]))(np.r_[0, np.cumsum(np.hypot(*np.diff(q, axis=0).T))])
rf, kf = fine(r), cKDTree(fine(k)); near = kf.query(rf)[0]; end = near[::-1]
print("   red to black, distance before the end: " + ", ".join(f"{x} mm {near[-int(x / .05) - 1]:.2f}" for x in (0, 5, 10, 20, 30, 40)))
run = lambda x: (lambda i: (i[1::2] - i[::2]) * .05)(np.flatnonzero(np.diff(np.r_[0, x.astype(int), 0])))
body = near[:-int(25 / .05)] < .15; print(f"   red with black ink on it before the merge: {body.sum() * .05:.0f} mm of {len(rf) * .05:.0f}, longest stretch {run(body).max():.1f} mm")
R = info["R"]; p, z = R["p"], R["size"]; i = np.flatnonzero(R["r"] < 6)[0]; first = np.flatnonzero(z > 1)[0]
top = (p[:i, 1] < 128) & (p[:i, 0] > 150); d, j = cKDTree(p[i:]).query(p[:i][top]); print(f"   paper between the trembling red and the still red over the hole: {(d - z[:i][top] / 2).min():.2f} mm at the tightest, {np.median(d - z[:i][top] / 2):.2f} median")
last = p[i:]; t = np.arange(len(last)) * .03; pr = cKDTree(last).query_pairs(4., output_type="ndarray"); pr = pr[np.abs(t[pr[:, 0]] - t[pr[:, 1]]) > 30]
if len(pr): print(f"   the two still red turns come no closer than {np.hypot(*(last[pr[:, 0]] - last[pr[:, 1]]).T).min():.2f} mm")
