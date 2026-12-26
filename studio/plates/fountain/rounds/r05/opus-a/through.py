"""One chart for the outside AND the inside of the hole, and the light rays that cross from one to the other. M = 1.

Paper radius  R = e^x / 2.
  outside (x >= 0):  r = 1 + cosh x        R is the isotropic radius of the anchor plate; horizon R = 0.5
  inside  (x <= 0):  r = 1 + cos x         the same function continued through x = 0;       r = 0 at x = -pi, R = 0.0216

The rule of the map is the same on both sides:   (step along the radius) / (step round the circle) on paper
   = (proper length along r) / (proper length round) outside,      because  dr / sqrt(1 - 2/r) = r dx
   = (proper TIME   along r) / (proper length round) inside,       because  dr / sqrt(2/r - 1) = r |dx|
So outside every angle is true, and inside 45 degrees is the light cone: no ray can lean more than 45 degrees from the radius.

Rays:  (dx/dphi)^2 = r^2 / (b^2 (1 - 2/r)) - 1  outside,   (dx/dphi)^2 = r^3 / (b^2 (2 - r)) + 1  inside.
Both are infinite at r = 2: every ray crosses the horizon head on, with no corner. Inside it bends towards 45 degrees and ends at r = 0.

Run this file for the numeric checks.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
from physics import R0, impact, escape_angle       # noqa: E402

XS = -np.pi                       # the singularity
RS = 0.5 * np.exp(XS)             # its radius on paper, in units of R
_eta = np.linspace(0, np.pi, 1601)


def r_of_x(x):
    x = np.asarray(x, float); return 1 + np.where(x >= 0, np.cosh(np.maximum(x, 0)), np.cos(np.minimum(x, 0)))


def x_of_r(r):
    r = np.asarray(r, float); return np.where(r >= 2, np.arccosh(np.maximum(r - 1, 1)), -np.arccos(np.clip(r - 1, -1, 1)))


def ray(psi, xmax=6.0, h=5e-4):
    """(phi, x) of one ray from the lamp (phi = 0) to r = 0, or to x = xmax if it escapes, in the plane of the ray. psi > 0."""
    b = float(impact(psi)); u, w, phi = 1 / R0, -np.cos(psi) / b, 0.0; U, F = [u], [0.0]; f = lambda u: 3 * u * u - u
    umin = 1 / float(r_of_x(xmax))
    while umin < u < 0.5 and phi < 12:
        a1, b1 = w, f(u); a2, b2 = w + h / 2 * b1, f(u + h / 2 * a1); a3, b3 = w + h / 2 * b2, f(u + h / 2 * a2); a4, b4 = w + h * b3, f(u + h * a3)
        u += h / 6 * (a1 + 2 * a2 + 2 * a3 + a4); w += h / 6 * (b1 + 2 * b2 + 2 * b3 + b4); phi += h; U.append(u); F.append(phi)
    U, F = np.array(U), np.array(F)
    if u < 0.5: return F, x_of_r(1 / U)
    ph = F[-2] + h * (0.5 - U[-2]) / (U[-1] - U[-2])                    # where it crosses r = 2
    # last stretch before the horizon: even steps in x, because x falls like sqrt(phi_h - phi) there
    turn = int(np.argmin(U)); x1 = float(x_of_r(1 / U[max(turn, len(U) - 400)])); x1 = min(x1, 0.4)
    k = np.flatnonzero(x_of_r(1 / np.minimum(U, 0.5)) > x1); k = k[-1] if len(k) else 0
    xe = np.linspace(x1, 0, 80)[1:]; fe = np.interp(1 / r_of_x(xe), np.r_[U[k:-1], 0.5], np.r_[F[k:-1], ph])
    r = 1 + np.cos(_eta); g = b * np.sqrt(np.maximum(2 - r, 0)) / np.sqrt(b * b * np.maximum(2 - r, 0) + r ** 3)   # dphi/d eta inside
    fi = ph + np.r_[0, np.cumsum((g[1:] + g[:-1]) / 2 * np.diff(_eta))]
    return np.r_[F[:k + 1], fe, fi[1:]], np.r_[x_of_r(1 / U[:k + 1]), xe, -_eta[1:]]


def many(psis, xmax=5.5, h=1e-3, fmax=5.6):
    """ray() for many launch angles at once: list of (phi, x). Same equation, same last stretch before r = 2."""
    psis = np.asarray(psis, float); out = []
    for part in np.array_split(psis, max(1, len(psis) // 400)):
        b = np.asarray(impact(part), float); u = np.full(len(part), 1 / R0); w = -np.cos(part) / b; f = lambda u: 3 * u * u - u; H = [u.copy()]; umin = 1 / float(r_of_x(xmax))
        live = np.ones(len(part), bool)
        for _ in range(int(fmax / h)):
            a1, b1 = w, f(u); a2, b2 = w + h / 2 * b1, f(u + h / 2 * a1); a3, b3 = w + h / 2 * b2, f(u + h / 2 * a2); a4, b4 = w + h * b3, f(u + h * a3)
            u = np.where(live, u + h / 6 * (a1 + 2 * a2 + 2 * a3 + a4), u); w = np.where(live, w + h / 6 * (b1 + 2 * b2 + 2 * b3 + b4), w); H.append(u.copy()); live &= (u > umin) & (u < 0.5)
            if not live.any(): break
        H = np.array(H)
        for i in range(len(part)):
            U = H[:, i]; done = np.flatnonzero((U >= 0.5) | (U <= umin)); n = done[0] + 1 if len(done) else len(U); U = U[:n]; F = np.arange(n) * h
            if U[-1] < 0.5: out.append((F, x_of_r(1 / U))); continue
            ph = F[-2] + h * (0.5 - U[-2]) / (U[-1] - U[-2]); turn = int(np.argmin(U)); x1 = min(float(x_of_r(1 / U[max(turn, n - 200)])), 0.4)
            k = np.flatnonzero(x_of_r(1 / np.minimum(U, 0.5)) > x1); k = k[-1] if len(k) else 0
            xe = np.linspace(x1, 0, 80)[1:]; fe = np.interp(1 / r_of_x(xe), np.r_[U[k:-1], 0.5], np.r_[F[k:-1], ph]); r = 1 + np.cos(_eta)
            g = b[i] * np.sqrt(np.maximum(2 - r, 0)) / np.sqrt(b[i] ** 2 * np.maximum(2 - r, 0) + r ** 3); fi = ph + np.r_[0, np.cumsum((g[1:] + g[:-1]) / 2 * np.diff(_eta))]
            out.append((np.r_[F[:k + 1], fe, fi[1:]], np.r_[x_of_r(1 / U[:k + 1]), xe, -_eta[1:]]))
    return out


def check():
    from scipy.integrate import solve_ivp, quad
    for r0, r1 in ((2.0001, 2.7), (3.0, 9.0)):
        d = quad(lambda r: 1 / np.sqrt(1 - 2 / r) / r, r0, r1)[0]; assert abs(d - (x_of_r(r1) - x_of_r(r0))) < 1e-7
    for r0, r1 in ((0.01, 1.0), (0.5, 1.999)):
        d = quad(lambda r: 1 / np.sqrt(2 / r - 1) / r, r0, r1)[0]; assert abs(d - (x_of_r(r1) - x_of_r(r0))) < 1e-7
    print("chart: r dx is proper length outside and proper time inside                                      ok")
    worst = 0
    for deg in (34, 40, 60, 90, 120, 150, 175):                       # independent route: ingoing Eddington-Finkelstein, regular at r = 2
        psi = np.radians(deg); b = float(impact(psi))
        rhs = lambda s, y: [y[1], b * b * (y[0] - 3) / y[0] ** 4, b / y[0] ** 2]    # r'' = b^2 (r - 3)/r^4, phi' = b/r^2: no 1/(1-2/r) anywhere
        ev = lambda s, y: y[0] - 2e-3; ev.terminal = True
        sol = solve_ivp(rhs, (0, 500), [R0, np.cos(psi), 0.0], rtol=1e-11, atol=1e-13, events=ev, max_step=0.02)
        F, X = ray(psi); r = r_of_x(X); down = int(np.argmax(r)); k = int(np.argmax(sol.y[0]))
        rr = np.linspace(0.01, min(r[down], sol.y[0][k]) * 0.999, 400)
        e = np.abs(np.interp(rr, r[down:][::-1], F[down:][::-1]) - np.interp(rr, sol.y[0][k:][::-1], sol.y[2][k:][::-1])).max(); worst = max(worst, e)
        lean = np.degrees(np.arctan(np.abs(np.diff(F[X <= 0]) / np.diff(X[X <= 0]))))
        assert lean.max() <= 45 + 1e-6 and lean[0] < 6
        print(f"psi {deg:3d}: b {b:5.2f}  crosses r=2 at {np.degrees(np.interp(0, -X[down:], F[down:])):6.1f} deg, reaches r=0 at {np.degrees(F[-1]):6.1f} deg; lean at r=2 {lean[0]:.2f}, greatest inside {lean.max():.1f}")
    for deg, (F, X) in zip((36, 60, 120), many(np.radians([36, 60, 120]))):
        f, x = ray(np.radians(deg)); assert abs(F[-1] - f[-1]) < 1e-3 and np.abs(np.interp(F[X < 0], f, x) - X[X < 0]).max() < 5e-2, deg
    print("many() gives the same rays as ray()                                                                     ok")
    assert worst < 1e-3; print(f"rays through the horizon agree with the affine geodesic to {worst:.1e} rad                           ok")


if __name__ == "__main__":
    check()
