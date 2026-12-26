"""Wide lensing table b(alpha, r) out to r = 160M. Same solver as the package, but the periastron
scan follows r (the package scan stops at P = 50M, too short for a disk this large)."""
import sys, numpy as np
from sympy import lambdify
from eventHorizon.physics.geodesics import fast_root, lambda_objective, expr_ellipse, expr_b
n = int(sys.argv[1]); incl = np.radians(float(sys.argv[2])); out = sys.argv[3]   # usage: build_table.py ORDER INCL_DEG OUT.npz
alpha = np.linspace(0, 2 * np.pi, 360, endpoint=False); rgrid = np.geomspace(6.0, 160.0, 96)
obj = lambda_objective(); ell = lambdify(["r", "alpha", "theta_0"], expr_ellipse()); bf = lambdify(["P", "M"], expr_b())
a_solve = (alpha + np.pi) % (2 * np.pi) if n % 2 else alpha
tab = np.empty((len(alpha), len(rgrid)))
for j, r in enumerate(rgrid):
    p = fast_root(obj, np.linspace(2.1, max(50.0, 1.02 * r), 1400), a_solve, (incl, r, n, 1.0))
    tab[:, j] = np.where(np.isnan(p), ell(r, a_solve, incl), bf(p, 1.0))
    if j % 16 == 0: print(n, j, flush=True)
np.savez(out, b=tab, alpha=alpha, r=rgrid); print("done", n, np.isnan(tab).mean(), flush=True)
