"""What an observer hovering CLOSE to the hole sees of the disk: exact first-hit field on the picture plane (M = 1).

The observer hangs at radius r0, at angle i from the disk axis, and looks through a flat pane at `focal` mm (true
rectilinear perspective). A ray leaving the eye at angle psi from the direction of the hole has impact parameter
b = r0 sin(psi) / sqrt(1 - 2/r0). u = 1/r obeys u'' = -u + 3u^2 from u(0) = 1/r0; the ray meets the disk plane after
the turn gamma(alpha). The disk is opaque and goes from the horizon outward without end, so every ray that comes down
to the plane gives exactly one value, and rays that reach u = 1/2 first see the horizon itself.
Gas: circular orbits for r >= 6 (Luminet eq. 19), fall from the last stable orbit (L = sqrt 12) below; see flow().
The shift at the eye is the far-away value times sqrt(1 - 2/r0): the observer's own clock runs slow."""
import numpy as np
from scipy.interpolate import RectBivariateSpline

L6 = np.sqrt(12.0)


SOFT = 0.10                                               # softness of the onset of the fall, in units of 6/r - 1


def flow(r):
    """Gas four-velocity: (energy, angular momentum, u^r). Circular orbits outside 6, plunge with L = sqrt 12 inside.
    A pressureless plunge starts with infinite acceleration of the drift at exactly r = 6. Real gas drifts through that radius:
    the drift sets in over a width SOFT (0.6 M), 0.006 of light speed at r = 6. Energy follows from u.u = -1, so 1+z stays exact for this flow."""
    k = 1 - 2 / r; x = 6 / r - 1; soft = SOFT * np.logaddexp(0, x / SOFT)
    ur = -soft ** 1.5 / 3
    L = np.where(r >= 6, np.sqrt(np.maximum(r, 6)) / np.sqrt(1 - 3 / np.maximum(r, 6)), L6)
    return np.sqrt(k * (1 + (L / r) ** 2) + ur ** 2), L, ur


def one_plus_z(r, lz, b, vsign):
    """Seen from far away. lz = photon angular momentum about the disk axis / energy (+ on the receding side)."""
    r = np.maximum(r, 2 + 1e-9); k = 1 - 2 / r; E, L, ur = flow(r)
    pr = vsign * np.sqrt(np.maximum(1 - k * b * b / r ** 2, 0)) / k
    return E / k + lz * L / r ** 2 - pr * ur


class Eye:
    def __init__(self, r0, incl, npsi=1800, nphi=2400, psimax=88.0):
        self.r0, self.i = r0, np.radians(incl); self.clock = np.sqrt(1 - 2 / r0)
        self.psi = np.radians(np.linspace(0.02, psimax, npsi)); self.phi = np.linspace(0, np.pi, nphi + 1)
        b = self.b(self.psi); h = np.pi / nphi
        u = np.full(npsi, 1 / r0); v = np.sqrt(np.maximum(1 / b ** 2 - u * u * (1 - 2 * u), 0)); U, V = [u], [v]
        f = lambda u: -u + 3 * u * u
        for _ in range(nphi):
            k1u, k1v = v, f(u); k2u, k2v = v + h / 2 * k1v, f(u + h / 2 * k1u)
            k3u, k3v = v + h / 2 * k2v, f(u + h / 2 * k2u); k4u, k4v = v + h * k3v, f(u + h * k3u)
            du, dv = h / 6 * (k1u + 2 * k2u + 2 * k3u + k4u), h / 6 * (k1v + 2 * k2v + 2 * k3v + k4v)
            hit = u > 0.7; out = u < -0.3                     # frozen well beyond the horizon / past infinity
            u = np.where(hit, np.minimum(u + 0.7 * h * 5, 6), np.where(out, u - 0.3 * h, u + du)); v = np.where(hit | out, v, v + dv)
            U.append(u); V.append(v)
        self.U, self.V = np.array(U).T, np.array(V).T
        self.su = RectBivariateSpline(self.psi, self.phi, self.U, kx=1, ky=1)
        self.su3 = RectBivariateSpline(self.psi, self.phi, np.clip(self.U, -0.3, 0.7), kx=3, ky=3)
        self.sv = RectBivariateSpline(self.psi, self.phi, self.V, kx=1, ky=1)

    def b(self, psi): return self.r0 * np.sin(psi) / self.clock

    def field(self, X, Y, focal):
        """X right, Y up (mm on the pane, the hole's direction at 0, 0). Returns u and ln(1+z) at the eye."""
        R = np.hypot(X, Y); psi = np.clip(np.arctan(R / focal), self.psi[0], self.psi[-1])
        c, s = -Y / np.maximum(R, 1e-9), X / np.maximum(R, 1e-9)      # alpha = 0 straight down
        g = np.arctan2(1 / np.tan(self.i), c)
        u = self.su3.ev(psi, g); v = self.sv.ev(psi, g); b = self.b(psi)
        z = one_plus_z(1 / np.maximum(u, 1e-6), b * s * np.sin(self.i), b, np.where(v > 0, 1.0, -1.0)) * self.clock
        return u, np.where(u < 0.4999, np.log(np.maximum(z, 1e-9)), 12.0)
