"""Numeric check of what r06 opus-b draws, against studio/plates/last-thread/data/physics.py.
Run: OMP_NUM_THREADS=1 PYTHONPATH=studio/kit:. uv run python studio/plates/last-thread/rounds/r06/opus-b/check.py"""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent)); sys.dont_write_bytecode = True
import piece as P
ph = P.ph; d = np.diff(P.SEC, axis=0)
assert abs(np.hypot(*d.T).sum() - 2 * np.pi) < 1e-12                                    # the star has the girth of the unit circle
e = np.linspace(.01, 3.1, 4000); p = P.SEC[0] * np.ones((len(e), 1)); q = P.place(e, p) - P.ROOT
b = q @ P.V / P.SC; a = (q @ P.U - np.sin(P._t) * P.SC * P.T * ph.stretch(ph.r_of_eta(e))) / (P.SC * P.CS)     # take the axial part out
r, r0 = np.hypot(a, b), np.hypot(*P.SEC[0])
assert np.abs(r / r0 - ph.r_of_eta(e)).max() < 1e-9                                     # girth 2 pi r at every moment
turn = np.unwrap(np.arctan2(b, a)) - P.PH0
assert np.abs(turn - ph.light_turn(ph.r_of_eta(e))).max() < 1e-6                         # each crease turns with the light, pi in all
frame = (P.W2 + P.ROOT[0]) / -P.U[0]
print("light turns %.1f degrees in all" % np.degrees(ph.light_turn(0.0)))
for name, L in (("channel opens", P.VOID_L), ("left frame", frame)):
    r = 2 * P.A ** 2 / (P.A ** 2 + L ** 2); eta = float(ph.eta_of_r(r))
    print("%-14s %5.1f mm down the axis: r = %.5f M, strand %.2f mm wide, light has turned %.1f deg, time left %.2g M, stretch %.1f"
          % (name, L, r, P.girth_mm(L), np.degrees(eta), np.pi - ph.tau_of_r(r), ph.stretch(r)))
f = P.place(P.E, (P.SEC[P.RED_FACE] + P.SEC[P.RED_FACE + 1]) / 2 * np.ones((len(P.E), 1))); on = (np.abs(f) <= P.IN).all(1)
print("red comes onto the sheet when light has turned %.0f deg and leaves it at %.1f deg" % (np.degrees(P.E[on][0]), np.degrees(P.E[on][-1])))
print("checks passed")
