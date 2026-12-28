"""Where a captured ray lands. New physics for this plate (M = 1, static observer at radius ro), with its numeric check.

A line of sight with impact parameter b < 3 sqrt 3 never turns back: it crosses the horizon r = 2 after sweeping, about the
hole and counted from the observer's own direction,
    Phi_in(b) = integral from 1/ro to 1/2 of du / sqrt(1/b^2 - u^2 + 2 u^3).
It is 0 for the ray aimed at the centre and grows without limit at the shadow edge, exactly as the sweep Phi of the sky's
rays does from the other side. So the horizon, like the sky, is seen whole again and again, each time closer to that edge.
With e = 1/b^2 - 1/27 the root is sqrt(e + 2 (u - 1/3)^2 (u + 1/6)); u - 1/3 = sqrt(e) sinh t makes the integrand smooth.
Run this file to run check()."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
from physics import BC, Sky, theta_of_b

_x, _w = np.polynomial.legendre.leggauss(400)


def landing(b, ro):
    """Phi_in(b), radians, for 0 < b < BC."""
    b = np.atleast_1d(np.asarray(b, float)); e = (BC - b) * (BC + b) / (27 * b ** 2); s = np.sqrt(e)
    t0, t1 = np.arcsinh((1 / ro - 1 / 3) / s), np.arcsinh((1 / 6) / s)
    t = t0[:, None] + (t1 - t0)[:, None] * (_x + 1) / 2; v = s[:, None] * np.sinh(t)
    return (np.cosh(t) / np.sqrt(1 + 2 * (v + .5) * np.sinh(t) ** 2) * _w).sum(1) * (t1 - t0) / 2


class Horizon:
    """The hole's own surface as the observer sees it. image() has the same conventions as physics.Sky.image: a unit vector
    from the hole's centre (+z = straight behind the hole) goes to (theta, psi); order 0, 1, 2 ... = first, second, third image."""

    def __init__(self, ro):
        d = np.r_[np.geomspace(1e-9, 1, 5000), np.linspace(1, BC - 1e-7, 3000)[1:]][::-1]   # BC - b, from the centre outwards
        self.b = BC - d; self.theta = theta_of_b(self.b, ro); self.Phi = landing(self.b, ro)

    def view(self, Phi):
        return np.interp(Phi, self.Phi, self.theta)

    def image(self, v, order=0):
        B = np.arctan2(np.hypot(v[:, 0], v[:, 1]), v[:, 2]); psi = np.arctan2(v[:, 1], v[:, 0]); k = (2 * (order // 2) + 1) * np.pi
        return (self.view(k + B), psi + np.pi) if order % 2 else (self.view(k - B), psi)


def check(ro=6.0):
    from scipy.integrate import solve_ivp
    H = Horizon(ro); S = Sky(ro); err = 0
    # 1. orbit equation u'' = -u + 3 u^2 from the observer to u = 1/2, independent of the quadrature
    for b in np.r_[.01, .5, 1, 2, 3, 4, 4.8, 5.1, BC - 1e-2, BC - 1e-3, BC - 1e-5]:
        th = theta_of_b(b, ro); y0 = [1 / ro, np.sqrt(1 - 2 / ro) / (ro * np.tan(th))]
        ev = lambda p, y: y[0] - .5
        ev.terminal = True
        sol = solve_ivp(lambda p, y: [y[1], -y[0] + 3 * y[0] ** 2], (0, 40), y0, events=ev, rtol=1e-12, atol=1e-14)
        err = max(err, abs(sol.t_events[0][0] - landing(b, ro)[0]))
    assert err < 1e-5, err
    # 2. aimed near the centre: Phi_in -> b (1/2 - 1/ro)
    e0 = abs(landing(1e-3, ro)[0] / (1e-3 * (.5 - 1 / ro)) - 1); assert e0 < 1e-6
    # 3. same pile-up on both sides of the edge: one e-fold closer costs one more radian of sweep
    r_in = np.diff(landing(BC - np.array([1e-6, 1e-7]), ro))[0] / np.log(10); assert abs(r_in - 1) < 1e-3, r_in
    k = np.tan(S.shadow / 2); f = lambda t: np.tan(t / 2) / k
    print(f"max |Phi_in - ODE| = {err:.1e} rad; centre limit {e0:.1e}; radians per e-fold at the edge {r_in:.5f}; monotonic {bool((np.diff(H.Phi) > 0).all())}")
    print("borders between images, exact radius / shadow radius")
    print("  sky    ", [round(float(f(S.view(n * np.pi))), 5) for n in (1, 2, 3, 4)])
    print("  horizon", [round(float(f(H.view(n * np.pi))), 5) for n in (1, 2, 3, 4)])


if __name__ == "__main__":
    for ro in (5.0, 6.0, 9.0): print("ro", ro); check(ro)
