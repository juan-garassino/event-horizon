"""Exact first-hit redshift field of an opaque thin disk, 2M < r < R, seen at inclination i (M = 1).

Every image point is traced back: u(phi) = 1/r solves u'' = -u + 3u^2, u(0) = 0, u'(0) = 1/b. The ray meets the
disk plane at phi = gamma (direct image) and phi = gamma + pi (ghost). Gas: circular orbits for r >= 6 (Luminet
eq. 19); inside 6 the free fall from the last stable orbit (E = sqrt(8/9), L = sqrt 12), so the shift is
continuous at r = 6 and goes to infinity at the horizon."""
import numpy as np
from scipy.ndimage import map_coordinates

E6, L6 = np.sqrt(8 / 9), np.sqrt(12.0)


class Rays:
    def __init__(self, bmax=60.0, nb=1500, nphi=6400):
        t = np.linspace(-1, 1, nb)                                   # b samples, packed near 5.2
        self.c = np.arcsinh((0.005 - 5.2) / 1.0), np.arcsinh((bmax - 5.2) / 1.0)
        self.b = 5.2 + np.sinh(np.linspace(*self.c, nb)); self.nb = nb
        self.h = 2 * np.pi / nphi
        u = np.zeros(nb); v = 1 / self.b; U, V = [u], [v]
        f = lambda u: np.where(u < 0.75, -u + 3 * u * u, 0.0)
        h = self.h
        for _ in range(nphi):
            k1u, k1v = v, f(u); k2u, k2v = v + h / 2 * k1v, f(u + h / 2 * k1u)
            k3u, k3v = v + h / 2 * k2v, f(u + h / 2 * k2u); k4u, k4v = v + h * k3v, f(u + h * k3u)
            dead = u >= 0.75
            u = np.where(dead, u, u + h / 6 * (k1u + 2 * k2u + 2 * k3u + k4u))
            v = np.where(dead, v, v + h / 6 * (k1v + 2 * k2v + 2 * k3v + k4v))
            U.append(u); V.append(v)
        self.U, self.V = np.array(U).T, np.array(V).T                # (b, phi)

    def __call__(self, b, phi):
        i = (np.arcsinh(b - 5.2) - self.c[0]) / (self.c[1] - self.c[0]) * (self.nb - 1)
        c = [np.broadcast_to(i, phi.shape), phi / self.h]
        return map_coordinates(self.U, c, order=1), map_coordinates(self.V, c, order=1)


SOFT = 0.12


def gas(r, soft=None):
    """Four-velocity of the gas as (E, L, u^r). Outside r = 6: the angular momentum of the circular orbit; inside: the one
    it had at r = 6. The infall speed is the exact plunge from r = 6, except that its onset is not a corner: pressure in
    a real disk makes the gas drift across the last stable orbit (soft = 0 gives the ideal pressureless case).
    E follows from normalisation, u.u = -1, so this is an exact four-velocity everywhere."""
    w = SOFT if soft is None else soft; q = 6 / r - 1; k = 1 - 2 / r
    p = np.maximum(q, 0) if w == 0 else w * np.logaddexp(0, np.clip(q / w, -60, 600))
    ur = -p ** 1.5 / 3
    L = np.where(r >= 6, np.sqrt(r / np.maximum(1 - 3 / r, 1e-9)), L6)
    return np.sqrt(k * (1 + L * L / r ** 2) + ur ** 2), L, ur


def one_plus_z(r, x, b, vsign, incl, soft=None):
    """x = b sin(alpha), image abscissa; vsign = sign of du/dphi at the disk (+ : photon LEAVES outward)."""
    r = np.maximum(r, 2 + 1e-9); k = 1 - 2 / r; E, L, ur = gas(r, soft)
    pr = vsign * np.sqrt(np.maximum(1 - k * b * b / r ** 2, 0)) / k
    return E / k + x * np.sin(incl) * L / r ** 2 - pr * ur


class Disk:
    """gamma(alpha), and r, 1+z of image order n at image point (b, alpha); alpha = 0 is straight down."""
    def __init__(self, incl_deg, R, rays=None):
        self.i, self.R, self.rays = np.radians(incl_deg), R, rays or Rays()

    def gamma(self, a):
        return np.arctan2(1 / np.tan(self.i), np.cos(a))             # angle observer -> disk plane, in the ray plane

    def field(self, n, b, a):
        u, v = self.rays(b, self.gamma(a) + n * np.pi)
        # tracing from the observer, du/dphi > 0 is inward, so the real photon travels OUTWARD there
        r = 1 / np.maximum(u, 1e-9)
        z = one_plus_z(r, b * np.sin(a), b, np.where(v > 0, 1.0, -1.0), self.i)
        return u, np.where(u >= 0.4999, 1e4, z)
