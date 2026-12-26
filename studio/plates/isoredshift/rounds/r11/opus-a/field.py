"""The redshift field of an opaque thin disk seen from far away at inclination i, followed THROUGH the horizon to r = 0 (M = 1).

Every sight line is the orbit u(phi) = 1/r with (du/dphi)^2 = 1/b^2 - u^2 + 2u^3, which is regular at r = 2. It meets the disk plane at
phi = gamma. Where that point is outside the horizon the gas there sends us light, received at g = E/w = 1/(1+z) of the energy it left with.
Where it is inside, light sent outward along the same line has g < 0 (negative energy as counted from far away): it falls, and never leaves.
g is one smooth function of the image point: 1 at no shift, 0 on the rim of the hole, below 0 inside, and 0 again where the line runs into r = 0
before it meets the gas: that inner edge is the singularity.
Gas: circular orbits for r >= 6 (Luminet eq. 19), the plunge from 6 (E = sqrt(8/9), L = sqrt 12) on the way in, with r10's soft onset."""
import numpy as np
from scipy.integrate import simpson
from scipy.interpolate import CubicSpline
from scipy.ndimage import map_coordinates

L6, SOFT = np.sqrt(12.0), 0.12


def gas(r):
    """(E, L, u^r) of the gas; E from u.u = -1, so this is an exact four-velocity at every r > 0."""
    q = 6 / r - 1; k = 1 - 2 / r; p = SOFT * np.logaddexp(0, np.clip(q / SOFT, -60, None)); ur = -p ** 1.5 / 3
    L = np.where(r >= 6, np.sqrt(r / np.maximum(1 - 3 / r, 1e-9)), L6)
    e2 = k * (1 + L * L / r ** 2) + ur ** 2                                        # below r = 0.5 the terms cancel to the last digits:
    return np.sqrt(np.where(r < 0.5, 8 / 9, np.abs(e2))), L, ur                       # the plunge is exact there, E^2 = 8/9


def energy(r, x, b, away, incl):
    """g = 1/(1+z) of light on a sight line of impact parameter b and image abscissa x, leaving the gas at r. `away`: +1 where the line runs
    outward from the gas to us, -1 where it first dips. Written so that nothing divides by 1 - 2/r."""
    k = 1 - 2 / r; E, L, ur = gas(r)
    return k / (E - away * ur * np.sqrt(np.maximum(1 - k * b * b / r ** 2, 0)) + k * x * np.sin(incl) * L / r ** 2)


class Orbits:
    """r(phi; b): outside by Runge-Kutta from the observer, near and inside the horizon by quadrature of phi(u; b)."""
    def __init__(self, bmax=60.0, nb=1500, nphi=6400):
        self.c = np.arcsinh(0.005 - 5.2), np.arcsinh(bmax - 5.2); self.nb, self.h = nb, 2 * np.pi / nphi
        b = 5.2 + np.sinh(np.linspace(*self.c, nb)); u, v, h = np.zeros(nb), 1 / b, self.h; U, V = [u], [v]
        f = lambda u: np.where(u < 0.75, -u + 3 * u * u, 0.0)
        for _ in range(nphi):
            k1u, k1v = v, f(u); k2u, k2v = v + h / 2 * k1v, f(u + h / 2 * k1u); k3u, k3v = v + h / 2 * k2v, f(u + h / 2 * k2u); k4u, k4v = v + h * k3v, f(u + h * k3u)
            on = u < 0.75; u, v = np.where(on, u + h / 6 * (k1u + 2 * k2u + 2 * k3u + k4u), u), np.where(on, v + h / 6 * (k1v + 2 * k2v + 2 * k3v + k4v), v)
            U.append(u); V.append(v)
        self.U, self.V = np.array(U).T, np.array(V).T
        # captured lines: phi from the singularity, q = Phi(b) - phi; r = q^2/2 there, so sqrt(r)/q is tabulated against q / Phi
        self.lb = np.linspace(np.log(0.002), np.log(5.05), 900); self.q = np.linspace(1e-4, 1, 1400); self.Phi = np.zeros(900); self.S = np.zeros((900, 1400))
        w = np.r_[np.linspace(0, 1.5, 4001)[1:], np.geomspace(1.5, 60, 6000)[1:]]                      # w = sqrt(r); u = 1/w^2
        for n, B in enumerate(np.exp(self.lb)):
            dq = lambda w: 2 / np.sqrt(w ** 6 / B ** 2 - w ** 2 + 2)                                      # d phi / d w = 2 w^-3 / sqrt(1/b^2 - u^2 + 2u^3), times w^3 / w^3
            m = np.r_[0, w]; mid = (m[1:] + m[:-1]) / 2; q = np.cumsum((dq(m[:-1]) + 4 * dq(mid) + dq(m[1:])) / 6 * np.diff(m))
            self.Phi[n] = q[-1] + B / w[-1] ** 2; self.S[n] = np.interp(self.q * self.Phi[n], np.r_[0, q], np.r_[2 ** -.5, w / q], right=0)

    def far(self, b, phi):
        i = (np.arcsinh(b - 5.2) - self.c[0]) / (self.c[1] - self.c[0]) * (self.nb - 1); c = [i, phi / self.h]
        return map_coordinates(self.U, c, order=1), map_coordinates(self.V, c, order=1)

    def near(self, b, phi):
        """r at angle phi on a captured line; negative (the angle by which it misses, in rad) where the line has ended at r = 0 before phi."""
        j = (np.log(np.maximum(b, 0.0021)) - self.lb[0]) / (self.lb[1] - self.lb[0]); Phi = map_coordinates(self.Phi, [j], order=3); q = Phi - phi
        S = map_coordinates(self.S, [j, (np.clip(q / Phi, 0, 1) - self.q[0]) / (self.q[1] - self.q[0])], order=1, mode="nearest")
        return np.where(q > 0, (S * q) ** 2, q)


class Disk:
    def __init__(self, incl_deg): self.i, self.o = np.radians(incl_deg), Orbits()

    def field(self, X, Y):
        """(g, r) at image points; r < 0 marks the singularity's edge and beyond, where no gas is met."""
        b = np.maximum(np.hypot(X, Y), 0.0025); a = np.arctan2(X, -Y); gam = np.arctan2(1 / np.tan(self.i), np.cos(a)); u, v = self.o.far(np.maximum(b, .006), gam)
        r = 1 / np.maximum(u, 1e-9); away = np.where(v > 0, 1.0, -1.0); m = (u > 0.40) & (b < 5.0); r[m] = self.o.near(b[m], gam[m]); away[m] = 1.0
        g = np.zeros_like(r); on = r > 0; g[on] = energy(np.maximum(r[on], 1e-7), X[on], b[on], away[on], self.i)
        return g, r

    def landing(self, X, Y):
        """Where a swallowed sight line meets the horizon, after a turn of phi_h(b) = integral from 0 to 1/2 of du / sqrt(1/b^2 - u^2 + 2u^3):
        its distance towards us along the disk plane (M, from the centre), and a function giving its height above that plane (M)."""
        o = self.o; B = np.exp(o.lb); w = np.linspace(0, 2 ** .5, 2001); dq = lambda w: 2 / np.sqrt(w[:, None] ** 6 / B ** 2 - w[:, None] ** 2 + 2)
        turn = CubicSpline(np.r_[0, B], np.r_[0, o.Phi - simpson(dq(w), x=w, axis=0)])
        def at(x, y):
            b = np.maximum(np.hypot(x, y), 1e-9); f = np.where(b < 4.9, turn(np.minimum(b, 4.9)), np.nan); return f, np.sin(f) * y / b
        def height(x, y): f, v = at(x, y); return 2 * (np.cos(f) * np.cos(self.i) + v * np.sin(self.i))
        f, v = at(X, Y); return 2 * (np.cos(f) * np.sin(self.i) - v * np.cos(self.i)), height
