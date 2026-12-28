"""Numeric check of what r07 opus-b draws: the geometry against studio/plates/last-thread/data/physics.py, the thread against render.svg.
Run: OMP_NUM_THREADS=1 PYTHONPATH=studio/kit:. uv run python studio/plates/last-thread/rounds/r07/opus-b/check.py"""
import re
import sys
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE)); sys.dont_write_bytecode = True
import piece as P
ph = P.ph; d = np.diff(P.SEC, axis=0)
assert abs(np.hypot(*d.T).sum() - 2 * np.pi) < 1e-12                                    # the star has the girth of the unit circle
e = np.linspace(.01, 3.1, 4000); q = P.place(e, P.SEC[0] * np.ones((len(e), 1))) - P.ROOT
b = q @ P.V / P.SC; a = (q @ P.U - np.sin(P._t) * P.SC * P.T * ph.stretch(ph.r_of_eta(e))) / (P.SC * P.CS)     # take the axial part out
r, r0 = np.hypot(a, b), np.hypot(*P.SEC[0])
assert np.abs(r / r0 - ph.r_of_eta(e)).max() < 1e-9                                     # girth 2 pi r at every moment
turn = np.unwrap(np.arctan2(b, a)) - P.PH0
assert np.abs(turn - ph.light_turn(ph.r_of_eta(e))).max() < 1e-6                         # each crease turns with the light, pi in all
print("light turns %.1f degrees in all" % np.degrees(ph.light_turn(0.0)))
frame = (P.W2 + P.ROOT[0]) / -P.U[0]
for name, L in (("body = one line", P.ONE_L), ("left frame", frame)):
    r = 2 * P.A ** 2 / (P.A ** 2 + L ** 2); eta = float(ph.eta_of_r(r)); x = P.ROOT + L * P.U
    print("%-15s page (%.0f, %.0f): r = %.5f M, body truly %.2f mm wide, light has turned %.1f deg, time left %.2g M, stretch %.1f"
          % (name, x[0] + 148.5, 105 - x[1], r, P.girth_mm(L), np.degrees(eta), np.pi - ph.tau_of_r(r), ph.stretch(r)))
f = P.place(P.E, P.on_face(P.RED_FACE, .5) * np.ones((len(P.E), 1))); on = (np.abs(f) <= P.IN).all(1); on[:np.flatnonzero(~on)[-1] if on[-1] else np.flatnonzero(~on[:np.flatnonzero(on)[-1]])[-1]] = False
print("red comes onto the sheet when light has turned %.0f deg and leaves it at %.1f deg" % (np.degrees(P.E[on][0]), np.degrees(P.E[on][-1])))

# the thread as drawn: cut it square at 1 mm steps, list the ink there, read the bare paper on both sides
see = P.Seen(); c = f - P.ROOT; k = (c @ P.U > 20) & (P.E > np.pi / 2); see.core = (c @ P.U)[k], (c @ P.V)[k]
S = []
for m in re.finditer(r'<(?:polyline|path)[^>]*?(?:points|d)="([^"]+)"', (HERE / "render.svg").read_text()):
    v = np.array(re.findall(r"-?\d+\.?\d*(?:e-?\d+)?", m[1]), float).reshape(-1, 2)
    if len(v) > 1: S.append(np.stack([v[:-1], v[1:]], 1))
S = np.concatenate(S); S = np.stack([S[..., 0] - 148.5, 105 - S[..., 1]], -1) - P.ROOT
sL, sb = S @ P.U, S @ P.V; gaps = []; last = None
for L in np.arange(40, frame - 3, 1.0):
    h = (sL.min(1) <= L) & (sL.max(1) > L); t = (L - sL[h, 0]) / (sL[h, 1] - sL[h, 0]); y = np.sort(sb[h, 0] + t * (sb[h, 1] - sb[h, 0]))
    lo, hi = sorted(float(v[0]) for v in see.body(np.array([L]))); inside = y[(y > lo - .2) & (y < hi + .2)]
    n = 1 + int((np.diff(inside) > .15).sum()) if len(inside) else 0
    below, above = y[y < lo - .2], y[y > hi + .2]
    if L > 70 and len(below) and len(above) and n: gaps.append((inside[0] - below[-1], above[0] - inside[-1]))
    if n != last: x = P.ROOT + L * P.U; print("  from page x %5.1f: %d lines in the thread" % (x[0] + 148.5, n)); last = n
g = np.array(gaps).ravel(); print("bare paper beside the thread, each side, page x < %.0f: median %.2f mm, least %.2f mm" % ((P.ROOT + 70 * P.U)[0] + 148.5, np.median(g), g.min()))
print("checks passed")
