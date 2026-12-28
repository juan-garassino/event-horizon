"""The redshift of a thin disk seen exactly edge-on, as a landscape (M = 1).

At inclination 90 degrees the line of sight lies in the disk plane, so every ray that rounds the hole meets the far
half of the disk after exactly half a turn: r depends on the impact parameter b alone. u'' = -u + 3u^2, u(0) = 0,
u'(0) = 1/b, r(b) = 1/u(pi). The upper half of the sky shows the top face (direct image), the lower half the
underside (ghost); on y = 0 they have the same r and the same 1+z, so the two images join without a seam.
Gas: circular orbits for r >= 6 (Luminet eq. 19), below that free fall from r = 6 (E = sqrt(8/9), L = sqrt 12)
to the horizon. Both laws are linear in x: 1+z = A(b) + B(b) x.
Height = -HS ln(1+z), i.e. the log of the photon energy received: blue is high ground, the horizon a bottomless shaft."""
import numpy as np
from scipy.interpolate import CubicSpline
from contourpy import contour_generator

E6, L6 = np.sqrt(8 / 9), np.sqrt(12.0)


def u_at_pi(b, n=3200):
    h = np.pi / n; u = np.zeros_like(b); v = 1 / b
    f = lambda u: -u + 3 * u * u
    for _ in range(n):
        k1u, k1v = v, f(u); k2u, k2v = v + h / 2 * k1v, f(u + h / 2 * k1u)
        k3u, k3v = v + h / 2 * k2v, f(u + h / 2 * k2u); k4u, k4v = v + h * k3v, f(u + h * k3u)
        dead = u > 0.8
        u = np.where(dead, u, u + h / 6 * (k1u + 2 * k2u + 2 * k3u + k4u))
        v = np.where(dead, v, v + h / 6 * (k1v + 2 * k2v + 2 * k3v + k4v))
    return u, v


def horizon_ring():
    lo, hi = 4.0, 5.0
    for _ in range(9):
        t = np.linspace(lo, hi, 60); j = np.flatnonzero(u_at_pi(t)[0] < 0.5)[0]; lo, hi = t[j - 1], t[j]
    return hi


class Surface:
    def __init__(self, hs, q0=-9.0, bmax=70.0, nq=1800):
        self.hs, self.br = hs, horizon_ring()
        self.q = np.linspace(q0, np.log(bmax - self.br), nq); self.b = self.br + np.exp(self.q)
        u, v = u_at_pi(self.b); r = 1 / u; self.r = r
        k = 1 - 2 / r; ur = -np.maximum(6 / r - 1, 0) ** 1.5 / 3
        pr = np.sign(v) * np.sqrt(np.maximum(1 - k * self.b ** 2 / r ** 2, 0)) / k     # v > 0: photon leaves outward
        g = 1 / np.sqrt(np.maximum(1 - 3 / r, 1e-9))
        self.A = np.where(r >= 6, g, E6 / k - pr * ur); self.B = np.where(r >= 6, g / r ** 1.5, L6 / r ** 2)
        self._a = CubicSpline(self.q, np.log(self.A)); self._b = CubicSpline(self.q, self.B / self.A)

    def s(self, x, y):
        """ln(1+z); +inf inside the image of the horizon."""
        b = np.hypot(x, y); q = np.log(np.maximum(b - self.br, 1e-12))
        qc = np.clip(q, self.q[0], self.q[-1])
        return np.where(q <= self.q[0], np.inf, self._a(qc) + np.log1p(self._b(qc) * x))

    def tracer(self, nth=1441, nq=1500):
        th = np.linspace(0, 2 * np.pi, nth); q = np.linspace(self.q[0], self.q[-1], nq)
        b = self.br + np.exp(np.meshgrid(th, q)[1])
        S = self._a(q)[:, None] + np.log1p(self._b(q)[:, None] * b * np.cos(th)); self.deep = S[0].min()
        self._cg = contour_generator(th, q, S); self._ring = np.column_stack([np.cos(th), np.sin(th)]) * self.br

    def level(self, s):
        """Curves ln(1+z) = s in the sky plane, traced in (theta, ln(b - b_ring)); the seam in theta is welded. Deeper
        than the table (b - b_ring < 1.3e-4 M) the curve IS the horizon ring to a thousandth of a millimetre."""
        if not hasattr(self, "_cg"): self.tracer()
        if s >= self.deep: return [self._ring]
        rho = lambda c: (self.br + np.exp(c[:, 1]))[:, None]
        return weld([np.column_stack([np.cos(c[:, 0]), np.sin(c[:, 0])]) * rho(c) for c in self._cg.lines(s)])


def weld(ps, tol=1e-6):
    ps = [p for p in ps if len(p) > 1]; done = []
    while ps:
        p = ps.pop(); grown = True
        while grown and np.hypot(*(p[0] - p[-1])) > tol:
            grown = False
            for i, q in enumerate(ps):
                for a in (q, q[::-1]):
                    if np.hypot(*(p[-1] - a[0])) < tol: p = np.vstack([p, a[1:]]); grown = True; break
                    if np.hypot(*(p[0] - a[-1])) < tol: p = np.vstack([a[:-1], p]); grown = True; break
                if grown: ps.pop(i); break
        done.append(p)
    return done


class Eye:
    """Perspective camera at (cx, cy, height) over the landscape, looking down at `pitch` degrees toward azimuth azim."""
    def __init__(self, surf, at, height, azim, pitch):
        self.f = surf; self.c = np.array([*at, height], float); a, e = np.radians(azim), np.radians(pitch)
        self.fwd = np.array([np.cos(a) * np.cos(e), np.sin(a) * np.cos(e), -np.sin(e)])
        self.right = np.array([np.sin(a), -np.cos(a), 0.0]); self.up = np.cross(self.right, self.fwd)

    def project(self, xy, h):
        p = np.column_stack([xy, np.broadcast_to(h, len(xy))]) - self.c; z = p @ self.fwd
        z = np.where(z > 1e-3, z, np.nan)
        return np.column_stack([p @ self.right / z, p @ self.up / z])

    def facing(self, x, y, e=1e-4):
        """> 0 where the ground faces the eye. If that holds everywhere, no part of the landscape hides another."""
        h = lambda x, y: -self.f.hs * self.f.s(x, y)
        hx, hy = (h(x + e, y) - h(x - e, y)) / (2 * e), (h(x, y + e) - h(x, y - e)) / (2 * e)
        return (-(self.c[0] - x) * hx - (self.c[1] - y) * hy + self.c[2] - h(x, y)) / np.sqrt(1 + hx ** 2 + hy ** 2)
