"""Numeric check of the two laws the plate draws. Run: uv run python check.py  (prints the worst differences, fails loudly)."""
import numpy as np
from scipy.integrate import solve_ivp
from lattice import Cfg, fall


def geodesic(r0, T):
    """Radial timelike geodesic with E = 1 (at rest far away), integrated in proper time tau as d2r/dtau2 = -1/r^2 from the exact
    speed at r0. For these clocks tau is the rain time T. Returns r(T), or 0 when the clock has reached r = 0 before T."""
    stop = lambda t, y: y[0] - 1e-3; stop.terminal = True
    s = solve_ivp(lambda t, y: [y[1], -1 / y[0] ** 2], (0, T), [r0, -np.sqrt(2 / r0)], rtol=1e-12, atol=1e-13, method="DOP853", events=stop)
    return 0.0 if len(s.t_events[0]) else s.y[0, -1]


def check(g=None):
    g = g or Cfg(); r0 = np.r_[g.R0S * 1.02, np.linspace(g.R0S * 1.06, g.R0H, 12), np.linspace(g.R0H, 60, 30)]
    P = np.zeros((len(r0), 3)); P[:, 1] = r0 * .6; P[:, 2] = r0 * .8; law = np.linalg.norm(fall(P, g.C)[0], axis=1)
    e1 = np.abs(law - [geodesic(r, g.T) for r in r0]).max()
    assert e1 < 1e-7, e1
    gone = [geodesic(r, g.T) for r in np.linspace(.3, .97, 8) * g.R0S]; assert max(gone) == 0           # inside R0S everything has reached r = 0
    # tide: the squeeze between two neighbours falling side by side, d2(xi)/dtau2 = -(1/r^3) xi, from the fall law itself
    e2 = 0
    for r in (3.0, 2.0, 1.0, .3):
        C = lambda t: (r ** 1.5 - 1.5 * np.sqrt(2) * t) ** (2 / 3); h = 1e-4 * r ** 1.5      # xi is proportional to r: same directions
        e2 = max(e2, abs((C(h) - 2 * C(0) + C(-h)) / h ** 2 / C(0) * r ** 3 + 1))
    assert e2 < 1e-5, e2
    from piece import ring_radii, TIDE, CLOSE
    out, inn = ring_radii(g); r = np.array(out + inn) / g.S; r = r[r * (1 - TIDE ** (-1 / 3)) * g.S * TIDE ** (1 / 3) > CLOSE + 1e-4]; f = (r[:-1] / r[1:]) ** 3     # rings under the law
    assert abs(f - TIDE).max() < 1e-9, f
    print("rings under the law:", len(r), "from r =", round(r[0], 2), "to", round(r[-1], 3), "M; closest-pitch rings inside:", len(inn) + len(out) - len(r))
    return dict(fall_error_M=float(e1), tide_error=float(e2), started_at_singularity=float(g.R0S), started_at_horizon=float(g.R0H))


if __name__ == "__main__": print(check())
