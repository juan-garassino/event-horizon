"""Exact lens map for a sheet of graph paper lying in the equatorial plane of a Schwarzschild hole (M = 1),
seen by a distant observer. Covers what the kit tables do not: every radius from the horizon (r = 2) to
infinity, rays that plunge (b < 3 sqrt 3, where Luminet's eq.13 has no periastron and the package falls
back to a flat-space ellipse), any inclination, direct image and ghost.

Plane coordinates (X, Y): X runs to the right on the page, Y runs AWAY from the observer; r = hypot(X, Y).
Inclination i is measured from the disk normal (0 = face-on, 80 = Luminet's view).
Screen coordinates (x, y): x right, y up, hole at the origin, same scale as the plane (M = 1).

    from physics import Sheet            # put this folder on sys.path first, see the brief
    S = Sheet(80)
    xy = S.image(X, Y)                   # direct image, N x 2, NaN where r <= 2
    xy = S.image(X, Y, order=1)          # ghost (the underside of the sheet, light that went round the hole)

Method: the orbit equation u'' = 3 u^2 - u (u = 1/r, as a function of the swept angle psi) is integrated
for a fan of rays u(0) = 0, u'(0) = 1/b with RK4, then inverted to b(psi, r). No elliptic integrals,
so it is independent of eq.13. Run this file to run check().
"""
import sys
from pathlib import Path

import numpy as np
from scipy.interpolate import RegularGridInterpolator as RGI

BC = 3 * np.sqrt(3)
HERE = Path(__file__).resolve().parent
CACHE = HERE / "sweep_table.npz"
NPSI, NU = 1200, 1500                     # psi step 2 pi / 1200; u grid 0 .. 0.5
_T = {}


def _build():
    wc = 1 / BC
    w = np.unique(np.r_[6.0 * np.linspace(0, 1, 5000) ** 2,
                        wc + np.geomspace(1e-9, 0.03, 500), wc - np.geomspace(1e-9, 0.03, 500)])
    sub = 2; h = 2 * np.pi / (NPSI * sub)
    u = np.zeros_like(w); v = w.copy(); state = np.zeros(len(w), int)      # 0 alive, 1 captured, 2 lost
    U = np.empty((NPSI + 1, len(w))); U[0] = 0.0
    f = lambda u: 3 * u * u - u
    for k in range(1, NPSI * sub + 1):
        a = state == 0
        ua, va = u[a], v[a]
        k1u, k1v = va, f(ua)
        k2u, k2v = va + h / 2 * k1v, f(ua + h / 2 * k1u)
        k3u, k3v = va + h / 2 * k2v, f(ua + h / 2 * k2u)
        k4u, k4v = va + h * k3v, f(ua + h * k3u)
        u[a] = ua + h / 6 * (k1u + 2 * k2u + 2 * k3u + k4u); v[a] = va + h / 6 * (k1v + 2 * k2v + 2 * k3v + k4v)
        state[(state == 0) & (u > 1.0)] = 1                 # far inside the horizon: stop
        state[(state == 0) & (u < 0) & (v > 0)] = 2         # escaped and the continuation has turned: stop
        if k % sub == 0:
            U[k // sub] = np.where(state == 1, 2 + w, np.where(state == 2, -1.0, u))
    psi = np.linspace(0, 2 * np.pi, NPSI + 1); ug = np.linspace(0, 0.5, NU + 1)
    Wt = np.full((NPSI + 1, NU + 1), np.nan)
    for k in range(1, NPSI):
        col = U[k]; neg = np.flatnonzero(col <= 0)
        j = neg[-1] if len(neg) else 0
        xp, fp = col[j:], w[j:]
        if col[j] == -1.0: xp, fp = xp[1:], fp[1:]
        assert np.all(np.diff(xp) > 0), k                    # rays of one image order never cross
        Wt[k] = np.interp(ug, xp, fp, left=np.nan)
    np.savez_compressed(CACHE, psi=psi, u=ug, w=Wt.astype(np.float32))
    return psi, ug, Wt


def _table():
    if not _T:
        if CACHE.exists():
            t = np.load(CACHE); psi, ug, Wt = t["psi"], t["u"], t["w"].astype(float)
        else:
            psi, ug, Wt = _build()
        half = NPSI // 2
        with np.errstate(divide="ignore", invalid="ignore"):
            G = Wt[1:half] * np.sin(psi[1:half, None]) / ug[None]   # direct: sin(psi) / (b u) is smooth, -> 1 as u -> 0
        G[:, 0] = 1.0
        _T["direct"] = RGI((psi[1:half], ug), G, bounds_error=False, fill_value=np.nan)
        _T["ghost"] = RGI((psi[half + 1:NPSI], ug), Wt[half + 1:NPSI], bounds_error=False, fill_value=np.nan)
    return _T


def b_of(psi, r):
    """Impact parameter of the ray that has swept the angle psi (rad, measured at the hole from the direction of
    the observer) when it is at radius r >= 2. psi < pi: direct image; pi < psi < 2 pi: ghost. r may be np.inf
    for the ghost (the image of the sheet's far edge). NaN outside the table (psi within 0.3 deg of 0, pi, 2 pi)."""
    T = _table(); psi = np.asarray(psi, float); r = np.broadcast_to(np.asarray(r, float), psi.shape)
    with np.errstate(divide="ignore", invalid="ignore"):
        u = np.where(r >= 2.0 - 1e-9, np.minimum(1.0 / r, 0.5), np.nan)
        q = np.column_stack([psi.ravel(), u.ravel()])
        d = psi.ravel() < np.pi
        out = np.full(len(q), np.nan)
        out[d] = np.sin(q[d, 0]) / (T["direct"](q[d]) * q[d, 1])
        out[~d] = 1.0 / T["ghost"](q[~d])
    return out.reshape(psi.shape)


class Sheet:
    """Graph paper in the equatorial plane, seen at inclination incl_deg from the normal (0 < incl < 89)."""

    def __init__(self, incl_deg):
        self.i = np.radians(float(incl_deg)); self.si, self.ci = np.sin(self.i), np.cos(self.i)

    def flat(self, X, Y):
        """Where the point would be drawn with no gravity: a plain parallel projection. Straight lines stay straight."""
        return np.column_stack([np.asarray(X, float), np.asarray(Y, float) * self.ci])

    def gamma(self, X, Y):
        """Angle at the hole between the direction of the observer and the sheet point (rad)."""
        X, Y = np.asarray(X, float), np.asarray(Y, float)
        return np.arccos(np.clip(-Y / np.hypot(X, Y) * self.si, -1, 1))

    def image(self, X, Y, order=0):
        """Screen position of the sheet point (X, Y). order 0: direct. order 1: ghost, drawn on the opposite side
        of the hole. NaN for r < 2."""
        X, Y = np.atleast_1d(np.asarray(X, float)), np.atleast_1d(np.asarray(Y, float)); r = np.hypot(X, Y); g = self.gamma(X, Y)
        d = self.flat(X, Y); d = d / np.hypot(d[:, 0], d[:, 1])[:, None]
        b = b_of(g, r) if order == 0 else b_of(2 * np.pi - g, r)
        return (d if order == 0 else -d) * b[:, None]

    def polar(self, r, phi, order=0):
        """Same, for a point given by radius and azimuth phi in the sheet (phi = 0 along +X, pi/2 = far side)."""
        r, phi = np.broadcast_arrays(np.asarray(r, float), np.asarray(phi, float))
        return self.image(r * np.cos(phi), r * np.sin(phi), order)

    def horizon(self, order=0, n=721):
        """Image of the ring where the sheet meets the horizon (r = 2): the edge of the true black region."""
        return self.polar(2.0, np.linspace(0, 2 * np.pi, n) + np.pi / 2, order)

    def infinity(self, n=721):
        """Ghost image of the sheet's edge at infinity: the closed curve every ghost line runs to."""
        phi = np.linspace(0, 2 * np.pi, n) + np.pi / 2; X, Y = np.cos(phi), np.sin(phi)
        d = self.flat(X, Y); d = d / np.hypot(d[:, 0], d[:, 1])[:, None]
        return -d * b_of(2 * np.pi - self.gamma(X, Y), np.inf)[:, None]

    def kit_alpha(self, X, Y):
        """The kit's screen angle alpha (Lens.image(n, alpha, r)) for the DIRECT image of the sheet point (X, Y).
        It is not the azimuth in the sheet: alpha = atan2(Y cos i, X) + pi/2."""
        return np.mod(np.arctan2(np.asarray(Y, float) * self.ci, np.asarray(X, float)) + np.pi / 2, 2 * np.pi)


def check(verbose=True):
    from scipy.integrate import solve_ivp, quad
    sys.path.append(str(HERE.parents[3]))
    from eventHorizon.physics.geodesics import impact_parameter
    rep = {}
    # 1. independent ODE solver (adaptive, scipy): the b that reaches radius r after sweeping psi, by root finding
    from scipy.optimize import brentq
    rng = np.random.default_rng(1); err = 0.0
    psi = np.r_[rng.uniform(0.1, 3.0, 40), rng.uniform(3.3, 6.1, 40)]; r = np.r_[rng.uniform(2.0, 8, 40), rng.uniform(8, 300, 20), rng.uniform(2.0, 60, 20)]
    b = b_of(psi, r); assert np.isfinite(b).all()
    def u_end(bb, p):
        return solve_ivp(lambda t, y: [y[1], 3 * y[0] ** 2 - y[0]], (0, p), [0.0, 1 / bb], rtol=1e-12, atol=1e-14).y[0, -1]
    for p, rr, bb in zip(psi, r, b):
        err = max(err, abs(brentq(lambda x: u_end(x, p) - 1 / rr, bb * 0.99, bb * 1.01, xtol=1e-12) - bb))
    rep["max |b - scipy ODE root| (M), 80 random rays, r 2..300, both orders"] = err; assert err < 5e-4, err
    # 2. quadrature of the plunging branch: psi = int_0^{1/r} du / sqrt(1/b^2 - u^2 (1 - 2u)), b < b_c
    err = 0.0
    for bb, rr in ((1.0, 6.0), (3.0, 2.0), (5.0, 2.5), (5.19, 3.2), (0.5, 40.0)):
        p = quad(lambda u: 1 / np.sqrt(1 / bb ** 2 - u * u * (1 - 2 * u)), 0, 1 / rr, epsabs=1e-12)[0]
        err = max(err, abs(float(b_of(np.array([p]), rr)[0]) - bb)); rep[f"plunging b = {bb}, r = {rr}"] = float(b_of(np.array([p]), rr)[0])
    rep["max |b - quadrature| (plunging rays)"] = err; assert err < 2e-4, err
    # 3. the package's tested eq.13 solver, where it applies (b > b_c): direct and ghost, three inclinations
    err = 0.0
    for inc in (30, 60, 80):
        S = Sheet(inc); al = np.radians(np.arange(5, 360, 10.0))
        for rr in (6.0, 10.0, 20.0, 45.0):
            for n in (0, 1):
                ref = impact_parameter(al, rr, S.i, n, 1.0)
                cg = np.cos(al if n == 0 else al + np.pi) / np.sqrt(np.cos(al) ** 2 + 1 / np.tan(S.i) ** 2)
                g = np.arccos(cg); mine = b_of(g if n == 0 else 2 * np.pi - g, rr)
                ok = ref > BC + 1e-3 if n == 0 else np.ones_like(ref, bool)      # below b_c the package returns its ellipse fallback
                err = max(err, np.abs(mine - ref)[ok].max())
    rep["max |b - impact_parameter| (eq.13 domain)"] = err; assert err < 5e-3, err
    # 4. limits: flat far field, face-on circles, shadow edge
    # weak-field law: b = r sin(g) + M (1 - cos g)^2 / sin(g) + O(M^2 / r). The shift does NOT die out with distance.
    S = Sheet(80); g = np.radians([20.0, 60.0, 90.0, 120.0, 150.0]); rr = 3000.0
    d = np.abs(b_of(g, rr) - rr * np.sin(g) - (1 - np.cos(g)) ** 2 / np.sin(g)).max()
    rep["max |b - weak-field law| at r = 3000 (M)"] = float(d); assert d < 0.05, d
    F = Sheet(1e-4).polar(10.0, np.linspace(0, 6, 7)); rad = np.hypot(*F.T); assert np.ptp(rad) < 1e-3
    rep["face-on image radius of r = 10 / 6 / 3 / 2"] = [float(np.hypot(*Sheet(1e-4).polar(q, 0.3)[0])) for q in (10.0, 6.0, 3.0, 2.0)]
    rep["face-on ghost radius of r = 2 / 6 / inf"] = [float(b_of(np.array([1.5 * np.pi]), q)[0]) for q in (2.0, 6.0, np.inf)]
    assert abs(float(b_of(np.array([np.pi / 2]), 1e6)[0]) / 1e6 - 1) < 1e-3
    # 5. a straight sheet line through the far field stays straight; one passing the hole does not
    u = np.linspace(-150, 150, 4001); P = S.image(np.full_like(u, 120.0), u); c = np.polyfit(P[:, 1], P[:, 0], 1)
    rep["bow of the line X = 120 (M)"] = float(np.abs(np.polyval(c, P[:, 1]) - P[:, 0]).max())
    P = S.image(np.full_like(u, 8.0), u); c = np.polyfit(P[:, 1], P[:, 0], 1)
    rep["bow of the line X = 8 (M)"] = float(np.abs(np.polyval(c, P[:, 1]) - P[:, 0]).max())
    if verbose:
        for k, v in rep.items(): print(f"{k}: {v}")
    return rep


if __name__ == "__main__":
    check()
