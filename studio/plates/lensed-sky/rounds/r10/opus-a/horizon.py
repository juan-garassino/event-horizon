"""Where the captured rays land. Companion of data/physics.py for the inside of the shadow (Schwarzschild, M = 1).

A static observer at radius ro looks along a ray of impact parameter b < 3 sqrt 3. The ray falls in and crosses r = 2M after
turning round the hole's centre by
        L(b) = integral from u = 1/ro to 1/2 of du / sqrt(1/b^2 - u^2 (1 - 2u)),          u = 1/r,
zero at the middle of the shadow and unbounded at its edge. Outside the shadow the same angle, run out to infinity, is Phi
(data/physics.py). So one rule covers the whole view: a ray that has turned by Phi at page azimuth psi ends in the direction
        B = pi - Phi at psi (less than half a turn), B = Phi - pi at psi + pi (half to one turn), and so on,
measured from the point behind the hole: on the far sky if it misses the hole, on the horizon if it does not.
Run this file to run check()."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
from physics import BC, Sky, theta_of_b

_X, _W = np.polynomial.legendre.leggauss(400)


def landing(b, ro):
    """L(b). 1/27 - u^2 (1 - 2u) = 2 (u - 1/3)^2 (u + 1/6), so u = 1/3 + e sinh(s) with e^2 = 1/b^2 - 1/27 removes the peak."""
    b = np.atleast_1d(np.asarray(b, float)); e = np.sqrt((BC - b) * (BC + b) / (27 * b * b))
    lo, hi = np.arcsinh((1 / ro - 1 / 3) / e), np.arcsinh((1 / 6) / e)
    s = (hi - lo)[:, None] / 2 * _X + (hi + lo)[:, None] / 2; h = np.sinh(s); u = 1 / 3 + e[:, None] * h
    return (np.cosh(s) / np.sqrt(1 + 2 * h * h * (u + 1 / 6)) * _W).sum(1) * (hi - lo) / 2


class Horizon(Sky):
    """Same calls as Sky, for the horizon seen inside the shadow: image(vectors, order) -> (theta, psi)."""

    def __init__(self, ro):
        super().__init__(ro)
        b = BC * (1 - np.r_[np.linspace(1 - 1e-6, .02, 4000), np.geomspace(.02, 1e-9, 4000)[1:]])
        self.hPhi, self.htheta = np.r_[0, landing(b, ro)], np.r_[0, theta_of_b(b, ro)]

    def view(self, Phi):
        return np.interp(Phi, self.hPhi, self.htheta)


def check():
    from scipy.integrate import quad, solve_ivp
    rep = {}; ro = 11.5; H = Horizon(ro); S = Sky(ro)
    b = np.array([.05, 1, 2.5, 4, 5, 5.15, 5.19, 5.196])
    q = [quad(lambda u: 1 / np.sqrt(1 / x ** 2 - u * u * (1 - 2 * u)), 1 / ro, .5, points=[1 / 3], limit=800, epsabs=1e-12)[0] for x in b]
    rep["L(b) against direct quadrature"] = np.abs(landing(b, ro) - q).max()
    e = 0                                                     # second-order orbit equation from the observer's eye to u = 1/2
    for x in b:
        th = theta_of_b(x, ro); ev = lambda p, y: y[0] - .5
        ev.terminal = True
        sol = solve_ivp(lambda p, y: [y[1], -y[0] + 3 * y[0] ** 2], (0, 40), [1 / ro, np.sqrt(1 - 2 / ro) / (ro * np.tan(th))], events=ev, rtol=1e-12, atol=1e-14)
        e = max(e, abs(sol.t_events[0][0] - landing(x, ro)[0]))
    rep["L(b) against u'' = -u + 3u^2"] = e
    rep["straight-in limit, L/b -> 1/2 - 1/ro"] = abs(landing(1e-3, ro)[0] / 1e-3 - (.5 - 1 / ro))
    P = np.linspace(.05, 2 * np.pi, 400); back = ro * np.sin(H.view(P)) / np.sqrt(1 - 2 / ro)
    rep["round trip over the first full turn, L(b(view(Phi))) - Phi"] = np.abs(landing(back, ro) - P).max()
    v = np.random.default_rng(1).normal(size=(200, 3)); v /= np.linalg.norm(v, axis=1)[:, None]      # points of the horizon
    for k in (0, 1):                                          # seen at (theta, psi), traced back through L: the same point
        th, ps = H.image(v, k); B = np.pi - landing(ro * np.sin(th) / np.sqrt(1 - 2 / ro), ro)
        w = np.column_stack([np.sin(B) * np.cos(ps), np.sin(B) * np.sin(ps), np.cos(B)])
        rep[f"horizon point -> image {k} -> horizon point"] = np.abs(w - v).max()
    rep["shadow angle minus last ray (rad)"] = S.shadow - H.htheta[-1]
    assert max(list(rep.values())[:6]) < 1e-4 and (np.diff(H.hPhi) > 0).all() and (H.htheta < S.shadow).all(), rep
    return rep


if __name__ == "__main__":
    for k, v in check().items(): print(f"{k}: {v:.1e}")
