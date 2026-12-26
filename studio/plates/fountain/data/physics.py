"""Light from a lamp held still at r0 just outside a Schwarzschild horizon, in the equatorial plane. M = 1, r > 2.

psi : launch angle in the lamp's own rest frame, from straight out (0) through sideways (pi/2) to straight in (pi).
      Negative psi is the mirror ray. A lamp that shines equally in all directions = EQUAL steps of psi.
b   : impact parameter, b = r0 sin(psi)/sqrt(1 - 2/r0). BC = 3 sqrt 3 separates escape from capture.
t   : Schwarzschild time (far-away clocks) since the flash. Light needs infinite t to reach r = 2.

Rays are integrated in t, so one array gives both drawings: a row at fixed psi is a RAY, a column at fixed t is a
WAVEFRONT (where the flash is at that moment).

Use:  psi = fan(360); L = Light(psi, t_max=40); L.ray(i) -> (r, phi); L.front(t) -> (r, phi) for all psi
      flamm(r, phi, sign=+1) -> (N, 3) points on the Flamm surface;  surface(rmax, sign) -> grid for HiddenLine
Run this file to run check().
"""
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[4]
BC = 3 * np.sqrt(3)
R0 = 2.1


def impact(psi, r0=R0):
    return r0 * np.sin(psi) / np.sqrt(1 - 2 / r0)


def escape_angle(r0=R0):
    """Half-angle (rad) of the cone, around straight out, whose light escapes. Under 90 deg for r0 < 3, over it for r0 > 3."""
    a = np.arcsin(np.clip(BC * np.sqrt(1 - 2 / r0) / r0, 0, 1))
    return a if r0 <= 3 else np.pi - a


def escape_share(r0=R0):
    """(share of equally spaced rays in the drawn plane, share of all light over the full sphere of directions)."""
    a = escape_angle(r0); return a / np.pi, (1 - np.cos(a)) / 2


def turning_radius(psi, r0=R0):
    """Greatest r reached by a captured ray that starts outward (escape_angle < |psi| <= pi/2, r0 < 3)."""
    b = np.abs(impact(np.asarray(psi, float), r0))          # middle root of r^3 - b^2 r + 2 b^2 = 0
    return 2 * b / np.sqrt(3) * np.cos((np.arccos(-BC / b) + 4 * np.pi) / 3) if r0 < 3 else np.nan


def fan(n):
    """n launch angles in EQUAL steps over the full turn, straddling 0 and pi so the drawing is mirror symmetric."""
    return -np.pi + 2 * np.pi * (np.arange(n) + 0.5) / n


def _rhs(r, p, b):
    f = 1 - 2 / r
    return f * p, f * b ** 2 * (r - 3) / r ** 4, f * b / r ** 2     # dr/dt, dp/dt, dphi/dt with p = dr/d(affine), E = 1


class Light:
    def __init__(self, psi, r0=R0, t_max=40.0, dt=0.02):
        self.psi = np.asarray(psi, float); self.r0 = r0; b = self.b = impact(self.psi, r0)
        n = int(round(t_max / dt)); self.t = np.arange(n + 1) * dt
        self.r = np.empty((len(b), n + 1)); self.phi = np.zeros_like(self.r); self.p = np.empty_like(self.r)
        r, p, a = np.full_like(b, r0), np.cos(self.psi), np.zeros_like(b)
        self.r[:, 0], self.p[:, 0] = r, p
        for k in range(1, n + 1):
            k1 = _rhs(r, p, b); k2 = _rhs(r + dt / 2 * k1[0], p + dt / 2 * k1[1], b)
            k3 = _rhs(r + dt / 2 * k2[0], p + dt / 2 * k2[1], b); k4 = _rhs(r + dt * k3[0], p + dt * k3[1], b)
            r, p, a = (y + dt / 6 * (c1 + 2 * c2 + 2 * c3 + c4) for y, c1, c2, c3, c4 in zip((r, p, a), k1, k2, k3, k4))
            r = np.maximum(r, 2 + 1e-13)
            self.r[:, k], self.p[:, k], self.phi[:, k] = r, p, a
        self.escapes = np.abs(self.psi) < escape_angle(r0)

    def ray(self, i, rmax=np.inf, eps=1e-7):
        """(r, phi) of ray i from the lamp to the horizon (closed exactly on r = 2) or to rmax."""
        r, a = self.r[i], self.phi[i]; stop = np.flatnonzero((r < 2 + eps) | (r > rmax))
        k = stop[0] + 1 if len(stop) else len(r)
        r, a = r[:k].copy(), a[:k]
        if r[-1] < 2 + eps: r[-1] = 2.0
        return r, a

    def front(self, t):
        """(r, phi) of the whole flash at time t, ordered by psi. Use psi = dense_fan() for a smooth curve."""
        k = np.clip(t / (self.t[1]), 0, len(self.t) - 1); i = min(int(k), len(self.t) - 2); w = k - i
        return self.r[:, i] * (1 - w) + self.r[:, i + 1] * w, self.phi[:, i] * (1 - w) + self.phi[:, i + 1] * w


def dense_fan(n=1200, r0=R0):
    """Launch angles for smooth WAVEFRONTS: refined geometrically at +/- the escape angle, where rays separate exponentially.
    Not equal steps: never draw these as rays."""
    c = escape_angle(r0); g = np.geomspace(1e-10, 0.2, n // 4)
    h = np.unique(np.r_[np.linspace(0, np.pi, n), c - g, c + g]); return np.r_[-h[:0:-1], h]


def flamm(r, phi, sign=1.0, phi0=0.0):
    """Points on the Flamm paraboloid z = sign sqrt(8 (r - 2)). sign is a free choice of drawing, not physics."""
    r = np.asarray(r, float); a = np.asarray(phi, float) + phi0
    return np.stack(np.broadcast_arrays(r * np.cos(a), r * np.sin(a), sign * np.sqrt(8 * np.clip(r - 2, 0, None))), -1)


def surface(rmax, sign=1.0, nr=120, nphi=361):
    """(nr, nphi, 3) grid for HiddenLine.add_surface; even steps in z, so the steep throat is well sampled."""
    r = 2 + np.linspace(0, np.sqrt(rmax - 2), nr) ** 2
    return flamm(r[:, None], np.linspace(0, 2 * np.pi, nphi)[None], sign)


def visible(points, cam, sign=1.0, lid=True, chunk=200000):
    """Exact hidden-line test for points ON the full Flamm surface (one sheet, r >= 2, sign as in flamm), seen by
    an orthographic forms.Camera. True where the sight line to the camera meets neither the surface again nor, with lid=True,
    the horizon disc (r < 2 in the plane z = 0), which is treated as opaque blank paper. No depth buffer, so no speckle at
    the silhouette. The sight line X + s v (s > 0) against (z^2/8 + 2)^2 = x^2 + y^2: a quartic in s with the known root
    s = 0, so a cubic is left."""
    P = np.asarray(points, float); v = -cam.fwd; out = []
    for X in np.array_split(P, max(1, len(P) // chunk)):
        z, c = X[:, 2], v[2]
        q0, q1, q2 = z ** 2 / 8 + 2, z * c / 4, c ** 2 / 8                       # z(s)^2/8 + 2 = q0 + q1 s + q2 s^2
        co = [np.full(len(X), q2 ** 2), 2 * q1 * q2, q1 ** 2 + 2 * q0 * q2 - v[0] ** 2 - v[1] ** 2,
              2 * q0 * q1 - 2 * (X[:, 0] * v[0] + X[:, 1] * v[1])]
        M = np.zeros((len(X), 3, 3)); M[:, 1, 0] = M[:, 2, 1] = 1
        for j in range(3): M[:, 0, j] = -co[j + 1] / co[0]
        s = np.linalg.eigvals(M); real = np.abs(s.imag) < 1e-7; s = s.real
        hit = real & (s > 1e-6) & (sign * (z[:, None] + s * c) > 1e-9)
        ok = ~hit.any(1)
        if lid and abs(c) > 1e-12:
            s = -z / c; ok &= ~((s > 1e-6) & (np.hypot(X[:, 0] + s * v[0], X[:, 1] + s * v[1]) < 2 - 1e-9))
        out.append(ok)
    return np.concatenate(out)


def octave_order(psi):
    """Drawing order for a full fan of 2^k rays: every 2^m-th ray first, then the ones halfway between, and so on.
    With a minimum pen spacing the later rays then leave the lamp's glare in even rings instead of a ragged knot."""
    n = len(psi); i = np.arange(n); low = np.where(i == 0, n, i & -i)
    return np.lexsort((np.abs(psi), -low))


def check():
    from scipy.integrate import quad, solve_ivp
    import importlib.util
    rep = {}
    s = importlib.util.spec_from_file_location("fall_physics", ROOT / "studio/plates/the-fall/data/physics.py")
    fall = importlib.util.module_from_spec(s); s.loader.exec_module(fall)
    # 1. escape cone against the wave 1 shadow formula (dark half-angle around straight in = static shadow)
    for r0 in (2.001, 2.1, 2.5, 2.999, 3.5, 6.0):
        want = np.pi - float(fall.shadow_static(r0)); got = float(escape_angle(r0))
        assert abs(got - want) < 1e-9, (r0, got, want)
    rep["escape half-angle deg at 2.1"] = float(np.degrees(escape_angle())); assert abs(rep["escape half-angle deg at 2.1"] - 32.68) < 0.01
    rep["escape share (plane, sphere)"] = tuple(round(float(x), 4) for x in escape_share())
    # 2. every ray of the drawn fan escapes or falls exactly as the cone says
    L = Light(fan(720), t_max=60); end = L.r[:, -1]
    assert ((end > 5) == L.escapes).all() and (end[~L.escapes] < 2.01).all()
    rep["rays of 720 that escape"] = int(L.escapes.sum())
    # 3. conserved null condition p^2 + b^2 (1 - 2/r)/r^2 = 1 along all rays
    rep["max null error"] = float(abs(L.p ** 2 + L.b[:, None] ** 2 * (1 - 2 / L.r) / L.r ** 2 - 1).max()); assert rep["max null error"] < 1e-5
    # 4. against u'' = -u + 3u^2 integrated in phi (no t, other integrator)
    err = 0
    for d in (5, 20, 31, 32, 34, 40, 60, 90, 130, 170):
        q = np.radians(d); one = Light([q], t_max=40); r, a = one.r[0], one.phi[0]
        k = np.flatnonzero((r > 2.0001) & (r < 30)); u0 = 1 / R0
        sol = solve_ivp(lambda x, y: [y[1], -y[0] + 3 * y[0] ** 2], (0, a[k[-1]]), [u0, -u0 * np.sqrt(1 - 2 / R0) / np.tan(q)], rtol=1e-11, atol=1e-13, dense_output=True)
        err = max(err, abs(sol.sol(a[k])[0] - 1 / r[k]).max())
    rep["max |u - u(phi) ODE|"] = float(err); assert err < 1e-5, err
    # 5. swept azimuth to infinity: quadrature, as in tests/conftest.py
    q = np.radians(25.0); one = Light([q], t_max=400, dt=0.02); b = one.b[0]; r = one.r[0, -1]
    Phi = quad(lambda u: 1 / np.sqrt(1 / b ** 2 - u * u + 2 * u ** 3), 1 / r, 1 / R0)[0]
    rep["|phi - quadrature|"] = float(abs(Phi - one.phi[0, -1])); assert rep["|phi - quadrature|"] < 1e-6
    # 6. arrival time of the straight-out ray: t = r* - r0*, r* = r + 2 ln(r/2 - 1)
    one = Light([1e-9, np.pi - 1e-9], t_max=30); star = lambda r: r + 2 * np.log(r / 2 - 1)
    rep["|t - tortoise|"] = float(max(abs(star(one.r[0, -1]) - star(R0) - 30), abs(star(one.r[1, 500]) - star(R0) + 10))); assert rep["|t - tortoise|"] < 1e-5
    # 7. turning radius against the integrated maximum; it tends to 3 at the edge of the cone and never passes it
    pp = np.radians([32.7, 33, 34, 36, 40, 50, 70, 89]); m = Light(pp, t_max=80).r.max(1)
    rep["turning r at psi 32.7,33,34,36,40,50,70,89"] = np.round(turning_radius(pp), 3).tolist()
    assert abs(m - turning_radius(pp)).max() < 1e-4 and (m < 3).all()
    # 8. the surface: length along a meridian of the drawing = proper radial distance int dr/sqrt(1 - 2/r)
    x = flamm(2 + np.linspace(0, 2, 20001) ** 2, 0.0); mine = np.linalg.norm(np.diff(x, axis=0), axis=1).sum()
    want = np.sqrt(6 * 4) + 2 * np.arctanh(np.sqrt(4 / 6)); rep["|Flamm length - proper distance|"] = float(abs(mine - want)); assert abs(mine - want) < 1e-6
    # 9. the exact hidden-line test against brute force marching along the sight line
    sys.path.insert(0, str(ROOT / "studio/kit"))
    from forms import Camera
    rng = np.random.default_rng(1); bad = 0; S = np.linspace(1e-3, 60, 60000)
    for sign, el in ((1, 60), (1, 30), (-1, 30), (-1, 12)):
        cam = Camera(-90, el); X = flamm(2.05 + 8 * rng.random(60) ** 2, rng.random(60) * 2 * np.pi, sign); vis = visible(X, cam, sign, lid=False)
        for x, w in zip(X, vis):
            q = x - S[:, None] * cam.fwd; g = (q[:, 2] ** 2 / 8 + 2) - np.hypot(q[:, 0], q[:, 1]); g = g[q[:, 2] * sign > 0]
            bad += bool(w) == bool((np.diff(np.sign(g)) != 0).any())
    rep["hidden-line mismatches of 240"] = int(bad); assert bad == 0
    return rep


if __name__ == "__main__":
    for k, v in check().items(): print(f"{k}: {v}")
