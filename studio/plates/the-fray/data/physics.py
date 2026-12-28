"""The Fray: matter falling from rest at infinity past the knife edge at r = 4M. Schwarzschild, M = 1.

Timelike geodesics with energy E = 1 (at rest at infinity) and angular momentum L = 4 + dL, in the plane
theta = pi/2, parametrised by proper time tau:

    r'^2 = 1 - (1 - 2/r)(1 + L^2/r^2) = 2/r - L^2/r^2 + 2 L^2/r^3
    r''  = -1/r^2 + L^2/r^3 - 3 L^2/r^4
    phi' = L/r^2

L = 4 exactly is the separatrix: r'^2 = (2/r)(1 - 4/r)^2, the orbit winds onto the unstable circle r = 4
for ever.  dL > 0: turns round just outside r = 4 and goes back to infinity.  dL < 0: slides through r = 4,
crosses the horizon r = 2 and ends at r = 0.

Height is Painleve-Gullstrand ("rain") time T, the clock of observers falling radially from rest at infinity.
T = t + 2 sqrt(2r) + 2 ln|(sqrt r - sqrt 2)/(sqrt r + sqrt 2)|, and with s = sqrt(2/r):

    outgoing (r' > 0, r > 2):  T' = (1 + s r') / (1 - 2/r)
    ingoing  (r' <= 0, any r): T' = (1 + s^2 (1 + L^2/r^2)) / (1 - s r')        regular at r = 2

Use:
    S = strand(dL)                 # one worldline from the common start event (r0, phi = 0, T = 0)
    B = bundle(dLs)                # list of strands;  ladder(n, lo, hi) gives log-spaced |dL|
    S.r, S.phi, S.T, S.tau         # samples, evenly spaced along the spatial path
    S.fate                         # "escape" (ends at r_out) or "plunge" (ends at r = 0 exactly)
    S.turns                        # total azimuth swept / 2 pi
    S.xyz(k)                       # (N, 3) points x = r cos phi, y = r sin phi, z = k T
    hair(r)                        # the dL = 0 worldline itself: phi(r), T(r) for r > 4 (same start event)
Run this file to run check().
"""
import numpy as np
from scipy.integrate import solve_ivp, quad

LC = 4.0                                   # critical angular momentum for E = 1
R_KNIFE, R_HORIZON = 4.0, 2.0
E_FOLD = 1 / np.sqrt(2)                    # growth rate per radian of whirl
PER_WHIRL = np.exp(2 * np.pi * E_FOLD)     # 85.02: factor by which a difference grows in one turn
TURNS_PER_DECADE = np.sqrt(2) * np.log(10) / (2 * np.pi)      # 0.5183 more turns for dL ten times smaller
T_PER_WHIRL = 16 * np.pi                   # rain time for one turn at r = 4 (proper time 8 pi)


def rdot2(r, L):
    """r'^2 for E = 1."""
    r = np.asarray(r, float)
    return 2 / r - L ** 2 / r ** 2 + 2 * L ** 2 / r ** 3


def turning_radius(L):
    """Closest approach for L > 4 (root of 2/L^2 - u + 2u^2 = 0, u = 1/r, outer branch)."""
    L = np.asarray(L, float)
    return 4 / (1 - np.sqrt(1 - 16 / L ** 2))


def rain_rate(r, v, L):
    """dT/dtau, T = Painleve-Gullstrand time, for radial velocity v = dr/dtau. Regular branch when v <= 0."""
    r, v = np.asarray(r, float), np.asarray(v, float)
    s = np.sqrt(2 / r)
    vin = np.minimum(v, 0.0)
    ingoing = (1 + s ** 2 * (1 + L ** 2 / r ** 2)) / (1 - s * vin)
    with np.errstate(divide="ignore", invalid="ignore"):
        outgoing = (1 + s * v) / (1 - 2 / r)
    return np.where(v <= 0, ingoing, outgoing)


def rain_minus_schwarzschild(r):
    """T - t outside the horizon."""
    r = np.asarray(r, float)
    return 2 * np.sqrt(2 * r) + 2 * np.log((np.sqrt(r) - np.sqrt(2)) / (np.sqrt(r) + np.sqrt(2)))


def u_escape(phi, phi0=0.0):
    """Closed form at dL = 0, outside the knife edge: u = 1/r = (1/4) tanh^2((phi0 - phi) / (2 sqrt 2))."""
    return 0.25 * np.tanh((phi0 - np.asarray(phi, float)) / (2 * np.sqrt(2))) ** 2


def u_plunge(phi, phi0=0.0):
    """Closed form at dL = 0, inside the knife edge: u = (1/4) coth^2((phi0 - phi) / (2 sqrt 2))."""
    return 0.25 / np.tanh((phi0 - np.asarray(phi, float)) / (2 * np.sqrt(2))) ** 2


def _phi_sep(r):
    """Azimuth on the dL = 0 inbound worldline, measured from infinity (phi -> +inf as r -> 4)."""
    return 2 * np.sqrt(2) * np.arctanh(2 / np.sqrt(np.asarray(r, float)))


def hair(r, r0=30.0):
    """The undecided worldline dL = 0, from the start event (r0, 0, 0): returns phi(r), T(r) for 4 < r <= r0.
    phi is closed form; T is a quadrature of dT/dr = T'/r' with r' = -sqrt(2/r)(1 - 4/r)."""
    r = np.atleast_1d(np.asarray(r, float))
    phi = _phi_sep(r) - _phi_sep(r0)

    def dT(x):                                         # x = ln(r - 4)
        rr = 4 + np.exp(x); v = -np.sqrt(2 / rr) * (1 - 4 / rr)
        return -float(rain_rate(rr, v, LC)) / v * np.exp(x)
    T = np.array([quad(dT, np.log(ri - 4), np.log(r0 - 4), epsabs=1e-11, epsrel=1e-11, limit=200)[0] for ri in r])
    return phi, T


class Strand:
    def __init__(self, dL, tau, r, phi, T, fate):
        self.dL, self.tau, self.r, self.phi, self.T, self.fate = dL, tau, r, phi, T, fate
        self.turns = float(abs(phi[-1] - phi[0]) / (2 * np.pi))

    def xyz(self, k=1.0, T0=0.0, phi0=0.0):
        """World points: x, y in the orbital plane, z = k (T + T0). phi0 turns the strand about the axis."""
        a = self.phi + phi0
        return np.column_stack([self.r * np.cos(a), self.r * np.sin(a), k * (self.T + T0)])


def _rhs(L):
    def f(_, y):
        r, v = y[0], y[1]
        return [v, -1 / r ** 2 + L ** 2 / r ** 3 - 3 * L ** 2 / r ** 4, L / r ** 2, float(rain_rate(r, v, L))]
    return f


def strand(dL, r0=30.0, r_out=None, step=0.05, r_cut=2e-3, rtol=1e-12):
    """One worldline with L = 4 + dL from the event (r = r0, phi = 0, T = 0), moving inward.
    Runs until it is back out at r_out (default r0) or at r = 0. Samples every `step` M of spatial path.
    The last point of a plunge is r = 0 exactly (analytic tail from r_cut: dphi = sqrt(2 r), dT = sqrt2/3 r^1.5)."""
    L = LC + float(dL); r_out = r0 if r_out is None else r_out
    out = lambda t, y: y[0] - r_out
    out.terminal, out.direction = True, 1
    inn = lambda t, y: y[0] - r_cut
    inn.terminal, inn.direction = True, -1
    y0 = [r0, -np.sqrt(rdot2(r0, L)), 0.0, 0.0]
    sol = solve_ivp(_rhs(L), (0, 1e5), y0, method="DOP853", rtol=rtol, atol=1e-13, events=[out, inn], dense_output=True)
    assert sol.status == 1, "strand did not reach the frame or the singularity"
    plunge = len(sol.t_events[1]) > 0
    t = sol.t; y = sol.y
    # resample evenly along the spatial path, on a fine tau grid first
    tf = np.unique(np.concatenate([np.linspace(a, b, 9) for a, b in zip(t[:-1], t[1:])]))
    yf = sol.sol(tf)
    ds = np.hypot(np.diff(yf[0]), 0.5 * (yf[0][1:] + yf[0][:-1]) * np.diff(yf[2]))
    s = np.r_[0, np.cumsum(ds)]
    sq = np.r_[np.arange(0, s[-1], step), s[-1]]
    tq = np.interp(sq, s, tf); yq = sol.sol(tq)
    tau, r, phi, T = tq, yq[0], yq[2], yq[3]
    if plunge:
        tau = np.r_[tau, tau[-1] + np.sqrt(2) / (5 * L) * r[-1] ** 2.5]
        phi = np.r_[phi, phi[-1] + np.sqrt(2 * r[-1])]
        T = np.r_[T, T[-1] + np.sqrt(2) / 3 * r[-1] ** 1.5]
        r = np.r_[r, 0.0]
    return Strand(float(dL), tau, r, phi, T, "plunge" if plunge else "escape")


def ladder(n, lo=1e-6, hi=1e-1):
    """n values of |dL|, log-spaced from hi down to lo (largest first: the first to leave the rope)."""
    return np.geomspace(hi, lo, n)


def bundle(dLs, **kw):
    """Strands for an array of dL (both signs allowed)."""
    return [strand(d, **kw) for d in np.atleast_1d(dLs)]


def check(verbose=True):
    say = print if verbose else (lambda *a, **k: None)
    # 1. algebra: the two forms of r'^2, the knife edge, the regular and singular forms of T' agree outside
    r = np.linspace(2.5, 40, 200)
    for L in (3.9, 4.0, 4.1):
        assert np.allclose(rdot2(r, L), 1 - (1 - 2 / r) * (1 + L ** 2 / r ** 2), atol=1e-14)
        ok = rdot2(r, L) > 0; rk = r[ok]
        v = -np.sqrt(rdot2(rk, L)); s = np.sqrt(2 / rk)
        assert np.allclose(rain_rate(rk, v, L), (1 + s * v) / (1 - 2 / rk), rtol=1e-11)
    assert np.allclose(rdot2(r, 4.0), 2 / r * (1 - 4 / r) ** 2, atol=1e-14)
    assert abs(rdot2(4.0, 4.0)) < 1e-15 and abs(-1 / 16 + 16 / 64 - 48 / 256) < 1e-15       # circular orbit at r = 4
    assert np.allclose(rain_rate(r, -np.sqrt(2 / r), 0.0), 1.0)                            # radial rain: T is its own clock
    assert abs(rain_rate(4.0, 0.0, 4.0) - 2.0) < 1e-14 and abs(T_PER_WHIRL - 2 * 8 * np.pi) < 1e-12
    assert abs(PER_WHIRL - 85.02) < 0.01
    # 2. closed forms satisfy the orbit equation (du/dphi)^2 = 2u (u - 1/4)^2
    p = np.linspace(-9, -0.3, 400); h = 1e-5
    for f in (u_escape, u_plunge):
        du = (f(p + h) - f(p - h)) / (2 * h); u = f(p)
        assert np.allclose(du ** 2, 2 * u * (u - 0.25) ** 2, rtol=1e-6, atol=1e-12)
    # 3. integrator against the closed forms and against conservation
    S = strand(1e-9, r0=30.0)
    m = S.r > 4.3; m[np.argmin(S.r):] = False                     # inbound leg, before the hair's own instability shows
    ph, Th = hair(S.r[m][::40])
    e1 = np.abs(S.phi[m][::40] - ph).max(); e2 = np.abs(S.T[m][::40] - Th).max()
    assert e1 < 2e-6 and e2 < 2e-5, (e1, e2)
    assert np.allclose(1 / S.r[m], u_escape(-S.phi[m], _phi_sep(30.0)), rtol=1e-6)
    say(f"dL=1e-9 vs closed form on the way in: phi err {e1:.1e}, T err {e2:.1e}")
    # plunging closed form: start on the inner separatrix at r = 3.9, L = 4
    L = 4.0; y0 = [3.9, -np.sqrt(rdot2(3.9, L)), 0.0, 0.0]
    hit = lambda t, y: y[0] - 0.05
    hit.terminal = True
    sol = solve_ivp(_rhs(L), (0, 500), y0, method="DOP853", rtol=1e-12, atol=1e-13, events=hit, dense_output=True)
    tt = np.linspace(0, sol.t[-1], 300); rr, pp = sol.sol(tt)[0], sol.sol(tt)[2]
    x0 = np.arctanh(np.sqrt(3.9) / 2)                              # coth(x0) = 2/sqrt(3.9)
    assert np.allclose(1 / rr, u_plunge(pp, 2 * np.sqrt(2) * x0), rtol=1e-7)
    # 4. a real escaper and a real plunger: energy, turning point, Schwarzschild time, horizon crossing
    for dL in (1e-1, 1e-3, 1e-6):
        A = strand(dL); Lp = 4 + dL
        v = np.gradient(A.r, A.tau)
        i = np.argmin(A.r)
        assert abs(A.r[i] - turning_radius(Lp)) < 2e-3, (dL, A.r[i], turning_radius(Lp))
        far = np.abs(np.arange(len(A.r)) - i) > 40
        assert np.allclose(v[far] ** 2, rdot2(A.r[far], Lp), rtol=2e-3, atol=2e-5)
        # Schwarzschild t integrated on its own, then mapped to rain time
        f = lambda t, y, Lp=Lp: [y[1], -1 / y[0] ** 2 + Lp ** 2 / y[0] ** 3 - 3 * Lp ** 2 / y[0] ** 4, 1 / (1 - 2 / y[0])]
        so = solve_ivp(f, (0, A.tau[-1]), [30.0, -np.sqrt(rdot2(30.0, Lp)), 0.0], method="DOP853", rtol=1e-12, atol=1e-13, dense_output=True)
        t = so.sol(A.tau)[2]
        err = np.abs(A.T - (t + rain_minus_schwarzschild(A.r) - rain_minus_schwarzschild(30.0))).max()
        assert err < 1e-5 * max(1.0, 1e-4 / dL), (dL, err)
        B = strand(-dL)
        assert A.fate == "escape" and B.fate == "plunge" and B.r[-1] == 0.0 and np.all(np.diff(B.r) < 0)
        assert np.all(np.diff(B.T) > 0) and np.all(np.isfinite(B.T)) and np.all(np.diff(A.T) > 0)
        j = np.searchsorted(-B.r, -2.0)                                      # smooth through the horizon
        d2 = np.diff(B.T[j - 6:j + 6], 2)
        assert np.abs(d2).max() < 0.02, d2
    # 5. the whirl law: half a turn more per decade, both fates; convergence of the hardest strand
    ds = np.array([1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6])
    te = np.array([strand(d).turns for d in ds]); tp = np.array([strand(-d).turns for d in ds])
    say("turns, escaping:", np.round(te, 3)); say("turns, plunging:", np.round(tp, 3))
    assert np.allclose(np.diff(te)[2:], TURNS_PER_DECADE, atol=2e-3) and np.allclose(np.diff(tp)[2:], TURNS_PER_DECADE, atol=2e-3)
    assert np.allclose(np.diff(te), TURNS_PER_DECADE, atol=0.03)
    a, b = strand(1e-6, rtol=1e-12), strand(1e-6, rtol=1e-10)
    assert abs(a.turns - b.turns) < 1e-4 and abs(a.T[-1] - b.T[-1]) < 1e-2, (a.turns - b.turns, a.T[-1] - b.T[-1])
    say("check passed")
    return True


if __name__ == "__main__":
    check()
