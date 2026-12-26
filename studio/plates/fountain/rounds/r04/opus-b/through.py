"""Light from the lamp at r = 2.1, carried THROUGH the horizon to r = 0. M = 1. New for round 4 (line opus-b).

One radial coordinate x covers both sides:
    outside   r = 1 + cosh x,  x > 0      metric of a moment of space:  (r)^2 ( dx^2 + dphi^2)
    inside    r = 1 + cos x,  -pi <= x < 0   metric of the same slice:  (r)^2 (-dx^2 + dphi^2)     (r is a time in there)
x is ln(2 rho) of the isotropic chart used by r03/fable; x -> i x carries one formula into the other. x = 0 is the horizon,
x = -pi is r = 0. On both sides angles in the (x, phi) plane are true.

A ray of impact parameter b:  outside dphi/ds = sin a, dx/ds = cos a, da/ds = sin a (2 - cosh x)/sinh x  (that is u'' + u = 3u^2),
inside dphi/dx = q/sqrt(1 + q^2), q = b sqrt(2/r - 1)/r. dphi/dx = 0 on both sides of x = 0: rays cross the horizon smoothly.

True shape of the equatorial slice: outside Flamm, z = +sqrt(8 (r - 2)) in Euclidean space; inside z = -sqrt(8 (2 - r)) in
Minkowski space, where z is a time. Together r = 2 + z|z|/8: one smooth surface, vertical at the horizon, tip at z = -4.
Run this file to run check().
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
from physics import R0, BC, impact, escape_angle, dense_fan

X0 = float(np.arccosh(R0 - 1))
r_of = lambda x: np.where(x >= 0, 1 + np.cosh(np.maximum(x, 0)), 1 + np.cos(np.clip(x, -np.pi, 0)))


def trace(psi, h=0.004, xmax=4.0, phimax=None, nin=700):
    """List of (phi, x) polylines, one per launch angle psi in (0, pi): from the lamp to r = 0 or to xmax."""
    psi = np.atleast_1d(np.asarray(psi, float)); b = impact(psi); n = len(psi)
    a, x, f = psi.copy(), np.full(n, X0), np.zeros(n); X, F = [x.copy()], [f.copy()]; alive = np.ones(n, bool); stop = np.full(n, -1)
    lim = phimax or 9.0
    def rhs(a, x):
        x = np.maximum(x, 1e-9); return np.sin(a) * (2 - np.cosh(x)) / np.sinh(x), np.cos(a), np.sin(a)
    for k in range(1, 6000):
        hh = np.where(alive, np.minimum(h, np.where(np.cos(a) < 0, np.maximum(x * 0.2, 1e-5), h)), 0.0)   # small steps onto the horizon
        k1 = rhs(a, x); k2 = rhs(a + hh / 2 * k1[0], x + hh / 2 * k1[1]); k3 = rhs(a + hh / 2 * k2[0], x + hh / 2 * k2[1]); k4 = rhs(a + hh * k3[0], x + hh * k3[1])
        a, x, f = (y + hh / 6 * (c1 + 2 * c2 + 2 * c3 + c4) for y, c1, c2, c3, c4 in zip((a, x, f), k1, k2, k3, k4))
        X.append(x.copy()); F.append(f.copy())
        done = alive & ((x < 1e-4) | (x > xmax) | (f > lim)); stop[done] = k; alive &= ~done
        if not alive.any(): break
    X, F = np.array(X), np.array(F); out = []
    xi = -np.pi * np.linspace(0, 1, nin); xm = (xi[1:] + xi[:-1]) / 2; rm = 1 + np.cos(xm)
    for i in range(n):
        k = stop[i] if stop[i] > 0 else len(X) - 1; xo, fo = X[:k + 1, i].copy(), F[:k + 1, i].copy()
        if xo[-1] < 2e-4:                                  # crosses: go on inside
            xo[-1] = 0.0; q = b[i] * np.sqrt(np.maximum(2 / rm - 1, 0)) / rm
            fi = fo[-1] + np.r_[0, np.cumsum(q / np.sqrt(1 + q * q) * (np.pi / (nin - 1)))]
            xo, fo = np.r_[xo, xi[1:]], np.r_[fo, fi[1:]]
        out.append((fo, xo))
    return out


class First:
    """psi(phi, x): the launch angle of the light that reaches each place first (0 <= phi <= pi). Rays are its level lines."""

    def __init__(self, nphi=1441, nx=1800, xmax=4.0, fan=2400):
        p = dense_fan(fan); p = p[(p > 2e-4) & (p < np.pi - 2e-4)]; self.phi = np.linspace(0, np.pi, nphi); self.x = np.linspace(-np.pi, xmax, nx); self.xmax = xmax
        Q = np.empty((nphi, len(p)))
        for j, (f, x) in enumerate(trace(p, xmax=xmax + 0.5, phimax=np.pi + 0.05)):
            top = x[-1] > 0.5 * xmax
            Q[:, j] = np.interp(self.phi, f, x, right=np.nan); late = self.phi > f[-1]
            Q[late, j] = xmax + 1 + 0 * j if top else -np.pi - 1e-3 * (1 + j / len(p))
        self.T = np.empty((nphi, nx)); self.cross = 0.0
        for i in range(nphi):
            q = Q[i][::-1]; m = np.maximum.accumulate(q); self.cross = max(self.cross, float((m - q)[q > -np.pi].max(initial=0)))
            ok = np.r_[True, np.diff(m) > 1e-10]; self.T[i] = np.interp(self.x, m[ok], p[::-1][ok])
        self.T[0] = np.where(self.x > X0, 1e-4, np.pi)             # on the axis itself: straight out above the lamp, straight in below it

    def __call__(self, phi, x):
        from scipy.ndimage import map_coordinates
        c = [np.clip(np.ravel(phi) / np.pi, 0, 1) * (len(self.phi) - 1), np.clip((np.ravel(x) + np.pi) / (self.xmax + np.pi), 0, 1) * (len(self.x) - 1)]
        return map_coordinates(self.T, c, order=1).reshape(np.shape(x))


def check():
    from scipy.integrate import solve_ivp, quad
    rep = {}; deg = [5, 20, 32, 33, 34, 40, 60, 90, 120, 150, 175]; psi = np.radians(deg); R = trace(psi); err = 0
    # 1. against u'' + u = 3u^2 integrated straight through u = 1/2 (that equation does not notice the horizon)
    for q, (f, x) in zip(psi, R):
        b = impact(q); u0 = 1 / R0; s = solve_ivp(lambda t, y: [y[1], 3 * y[0] ** 2 - y[0]], (0, 12), [u0, -np.cos(q) / b], rtol=1e-11, atol=1e-13, dense_output=True, events=[_big])
        r = r_of(x); k = (r > 0.02) & (r < 20) & (f < s.t[-1]); du = np.abs(s.sol(f[k])[0] * r[k] - 1); err = max(err, du.max())
    rep["max relative error of r(phi), r from 20 to 0.02"] = float(err); assert err < 2e-2, err
    # 2. swept angle inside, against the quadrature in u
    for q, (f, x) in zip(psi, R):
        if q <= escape_angle(): assert x[-1] > 3.9; continue
        b = impact(q); w = quad(lambda y: 2 * y / np.sqrt(1 / b ** 2 + (0.5 + y * y) ** 2 * 2 * y * y), 0, np.inf)[0]
        got = f[-1] - f[np.flatnonzero(x == 0)[0]]; err = max(abs(got - w), 0); assert err < 2e-3, (q, got, w)
    rep["swept angle inside, error"] = float(err)
    # 3. every ray meets the horizon with dphi/dx = 0 on both sides (no corner)
    c = [abs(np.interp(-0.01, x[::-1], f[::-1]) - np.interp(0.0, x[::-1], f[::-1])) / 0.01 for q, (f, x) in zip(psi, R) if q > np.radians(95)]
    rep["corner at the horizon"] = float(max(c)); assert max(c) < 0.03
    # 4. the surface r = 2 + z|z|/8: length along a meridian squared = metric, outside +dr^2/(1 - 2/r), inside -dr^2/(2/r - 1)
    r = np.linspace(2.05, 9, 9); d = 1e-5; z = lambda r: np.sign(r - 2) * np.sqrt(8 * abs(r - 2)); dz = (z(r + d) - z(r - d)) / 2 / d
    e1 = abs(1 + dz ** 2 - 1 / (1 - 2 / r)).max(); r = np.linspace(0.05, 1.95, 9); dz = (z(r + d) - z(r - d)) / 2 / d; e2 = abs(1 - dz ** 2 + 1 / (2 / r - 1)).max()
    rep["embedding errors (outside, inside)"] = (float(e1), float(e2)); assert max(e1, e2) < 1e-5
    # 5. first light does not cross itself, so its level lines are the rays
    F = First(); rep["order violations in x"] = F.cross; assert F.cross < 2e-3
    g = [abs(np.median(F(f[k], x[k])) - q) for q, (f, x) in zip(psi, R) for k in [(f > .02) & (f < 3.1) & (x < 3.9)] if k.sum() > 9]
    rep["psi read back from the table, error"] = float(max(g)); assert max(g) < 2e-3
    return rep


def _big(t, y): return y[0] - 60
_big.terminal = True

if __name__ == "__main__":
    for k, v in check().items(): print(f"{k}: {v}")
