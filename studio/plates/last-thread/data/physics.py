"""Inside the Schwarzschild horizon (0 < r < 2, M = 1): space at one moment is a tube.

Interior metric:  ds^2 = -dr^2 / (2/r - 1) + (2/r - 1) dt^2 + r^2 (dtheta^2 + sin^2 theta dphi^2).
Here r is the time (it only decreases) and t is a length along the tube. A slice r = const, cut through
its equator (theta = pi/2), is an exact flat cylinder: circumference 2 pi r, and a comoving stretch
Dt of it has proper length sqrt(2/r - 1) Dt.

Clocks riding at fixed (t, theta, phi) are in free fall and live the longest possible time:
    r = 1 + cos(eta),  tau = eta + sin(eta),  eta: 0 (horizon) -> pi (singularity),  total tau = pi.
Light sent round the tube (no motion along it) turns exactly  phi = eta = arccos(r - 1): pi in all.

Use:
    import sys; sys.path.insert(0, "<repo>/studio/plates/last-thread/data"); import physics as ph
    ph.slices(9, by="tau")            # dict of eta, tau, r, stretch, turn for 9 moments
    ph.tube(r, t, phi)                # (..., 3) points of the flat cylinder, axis along x, common scale
    ph.light_turn(r)                  # angle the round-the-tube light has reached at r (radians)
    ph.flash_front(r1, r, n)          # (t, phi) outline of everything a flash at r1 has reached by r
Run this file to run check().
"""
import numpy as np

_X, _W = np.polynomial.legendre.leggauss(96)
TAU_END = np.pi          # proper time from horizon to singularity for the comoving clocks (the maximum)


# ---- time ---------------------------------------------------------------------------------------
def r_of_eta(eta):
    return 1.0 + np.cos(np.asarray(eta, float))


def tau_of_eta(eta):
    eta = np.asarray(eta, float)
    return eta + np.sin(eta)


def eta_of_r(r):
    return np.arccos(np.clip(np.asarray(r, float) - 1.0, -1.0, 1.0))


def tau_of_r(r):
    """Proper time since the horizon on a comoving clock. 0 at r = 2, pi at r = 0."""
    return tau_of_eta(eta_of_r(r))


def eta_of_tau(tau):
    """Invert tau = eta + sin(eta) on [0, pi]. Bisection: the slope vanishes at the end, Newton would stall."""
    tau = np.clip(np.asarray(tau, float), 0.0, np.pi)
    lo, hi = np.zeros_like(tau), np.full_like(tau, np.pi)
    for _ in range(60):
        mid = 0.5 * (lo + hi); low = tau_of_eta(mid) < tau
        lo, hi = np.where(low, mid, lo), np.where(low, hi, mid)
    return np.where(tau >= np.pi, np.pi, 0.5 * (lo + hi))


def r_of_tau(tau):
    return r_of_eta(eta_of_tau(tau))


# ---- the tube -----------------------------------------------------------------------------------
def stretch(r):
    """Proper length of one unit of comoving t at the moment r: sqrt(2/r - 1). 0 at r = 2, 1 at r = 1, infinite at 0."""
    r = np.asarray(r, float)
    return np.sqrt(2.0 / r - 1.0)


def girth(r):
    return 2.0 * np.pi * np.asarray(r, float)


def length(r, dt=4.0):
    return stretch(r) * dt


def area(r, dt=4.0):
    """Area of the comoving section of the tube: 2 pi dt sqrt(2r - r^2) = 2 pi dt sin(eta). Largest at r = 1."""
    return girth(r) * length(r, dt)


def rates(r):
    """(d ln length / d tau, d ln girth / d tau): the tide. Stretch rate 1/(r^1.5 sqrt(2 - r)), squeeze -sqrt(2/r - 1)/r."""
    r = np.asarray(r, float)
    return 1.0 / (r ** 1.5 * np.sqrt(2.0 - r)), -np.sqrt(2.0 / r - 1.0) / r


def tube(r, t, phi):
    """Points of the slice r = const as a cylinder in flat 3D, one common scale (units of M).
    x = sqrt(2/r - 1) t along the axis, (y, z) = r (cos phi, sin phi). The embedding is exact (isometric)."""
    r, t, phi = np.broadcast_arrays(np.asarray(r, float), np.asarray(t, float), np.asarray(phi, float))
    return np.stack([stretch(r) * t, r * np.cos(phi), r * np.sin(phi)], axis=-1)


def slices(n=9, by="tau", first=None, last=None):
    """n moments between the horizon and the singularity.
    by="tau": equal steps of proper time, tau_k = k pi / n, k = 1..n  (the last one IS r = 0: a line).
    by="eta": equal steps of eta, which is also equal steps of the red light's turn, eta_k = k pi / n.
    first / last (in the same variable, as fractions of pi) override the ends."""
    a = (1.0 / n if first is None else first) * np.pi
    b = (1.0 if last is None else last) * np.pi
    q = np.linspace(a, b, n)
    eta = eta_of_tau(q) if by == "tau" else q
    r = r_of_eta(eta); r = np.where(r < 1e-12, 0.0, r)
    with np.errstate(divide="ignore"):
        s = np.where(r > 0, np.sqrt(np.maximum(2.0 / np.maximum(r, 1e-300) - 1.0, 0.0)), np.inf)
    return dict(eta=eta, tau=tau_of_eta(eta), r=r, stretch=s, turn=eta.copy())


# ---- light --------------------------------------------------------------------------------------
def light_turn(r, r_from=2.0):
    """Angle phi swept by light sent round the tube (no motion along it) between r_from and r.
    d phi / d r = -1 / sqrt(2r - r^2), so phi = arccos(r - 1) - arccos(r_from - 1). From 2 to 0: exactly pi.
    No other ray turns further: this is the most of its own circumference any point can ever reach."""
    return eta_of_r(r) - eta_of_r(r_from)


def axial_reach(r, r_from):
    """Comoving distance Dt covered by light sent straight along the tube between r_from and r (r < r_from < 2).
    dt/dr = -r / (2 - r)  ->  Dt = (r - r_from) + 2 ln((2 - r) / (2 - r_from)). Finite down to r = 0; log-infinite as r_from -> 2."""
    r, r_from = np.asarray(r, float), np.asarray(r_from, float)
    return (r - r_from) + 2.0 * np.log((2.0 - r) / (2.0 - r_from))


def flash_front(r_from, r, n=361):
    """Outline, on the tube at the moment r, of everything a flash set off at (r_from, t = 0, phi = 0) has reached.
    Returns (t, phi), each of length n, a closed curve. Ray direction a: E = sin a (along), L = cos a (around).
        d phi / d r = -L / (sqrt r sqrt(E^2 r^3 + (2 - r) L^2)),   d t / d r = -E r^2.5 / ((2 - r) sqrt(E^2 r^3 + (2 - r) L^2)).
    Needs 0 <= r < r_from < 2."""
    a = np.linspace(0.0, 2.0 * np.pi, n)[:, None]
    E, L = np.sin(a), np.cos(a)
    x0, x1 = np.sqrt(r), np.sqrt(r_from)                       # r = x^2 removes the 1/sqrt(r) end point
    x = 0.5 * (x1 - x0) * _X[None, :] + 0.5 * (x1 + x0); w = 0.5 * (x1 - x0) * _W[None, :]
    rr = x * x; root = np.sqrt(E ** 2 * rr ** 3 + (2.0 - rr) * L ** 2)
    phi = (2.0 * L / root * w).sum(1)
    t = (2.0 * E * x ** 6 / ((2.0 - rr) * root) * w).sum(1)
    return t, phi


# ---- checks -------------------------------------------------------------------------------------
def check():
    from scipy.integrate import quad, solve_ivp

    # 1. The cycloid against a direct quadrature of d tau = dr / sqrt(2/r - 1), and its total, pi.
    for r in (1.9, 1.5, 1.0, 0.4, 0.05, 0.0):
        num = quad(lambda x: 1.0 / np.sqrt(2.0 / x - 1.0), r, 2.0, limit=200)[0] if r < 2 else 0.0
        assert abs(num - tau_of_r(r)) < 1e-7, (r, num, tau_of_r(r))
    assert abs(tau_of_r(0.0) - np.pi) < 1e-12
    q = np.linspace(0, np.pi, 2001)
    assert np.abs(tau_of_eta(eta_of_tau(q)) - q).max() < 1e-12
    assert np.abs(tau_of_r(r_of_tau(q)) - q).max() < 1e-7       # arccos loses digits at the two ends

    # 2. The comoving clocks live longest: any other free fall (energy E != 0) has less than pi.
    for E in (0.3, 1.0, 3.0):
        t_E = quad(lambda x: 1.0 / np.sqrt(E * E + 2.0 / x - 1.0), 0.0, 2.0, limit=200)[0]
        assert t_E < np.pi - 1e-3, (E, t_E)
    assert abs(quad(lambda x: 1.0 / np.sqrt(1.0 + 2.0 / x - 1.0), 0.0, 2.0)[0] - 4.0 / 3.0) < 1e-9   # rain: 4/3, as in the-fall

    # 3. The editor's lengths, Dt = 4.
    for r, want in ((1.9, 0.92), (1.0, 4.0), (0.1, 17.4), (0.01, 56.4)):
        assert abs(length(r) - want) < 0.06, (r, length(r))
    assert np.allclose(area(np.array([0.3, 1.0, 1.7])), 8 * np.pi * np.sin(eta_of_r(np.array([0.3, 1.0, 1.7]))))

    # 4. The metric itself, by sympy: Ricci flat (so it is the vacuum interior), and fixed-(t, theta, phi)
    #    world lines are geodesics; the equator of a slice r = const has the flat cylinder metric.
    import sympy as sp
    t, r, th, ph = sp.symbols("t r theta phi", positive=True)
    X = (t, r, th, ph); f = 2 / r - 1
    g = sp.diag(f, -1 / f, r ** 2, r ** 2 * sp.sin(th) ** 2); gi = g.inv()
    Gam = [[[sp.simplify(sum(gi[a, d] * (sp.diff(g[d, b], X[c]) + sp.diff(g[d, c], X[b]) - sp.diff(g[b, c], X[d])) for d in range(4)) / 2)
             for c in range(4)] for b in range(4)] for a in range(4)]
    for b in range(4):
        for c in range(4):
            ric = sum(sp.diff(Gam[a][b][c], X[a]) - sp.diff(Gam[a][b][a], X[c])
                      + sum(Gam[a][a][d] * Gam[d][b][c] - Gam[a][c][d] * Gam[d][b][a] for d in range(4)) for a in range(4))
            assert sp.simplify(ric) == 0, (b, c)
    assert all(Gam[a][1][1] == 0 for a in (0, 2, 3))            # pure r-motion stays pure r-motion
    assert g[0, 0] == f and g[3, 3].subs(th, sp.pi / 2) == r ** 2

    # 5. The embedding is isometric: finite differences on tube() reproduce (2/r - 1) dt^2 + r^2 dphi^2.
    for r0 in (1.8, 1.0, 0.2):
        h = 1e-6; p = tube(r0, 0.7, 1.1)
        dt = np.linalg.norm(tube(r0, 0.7 + h, 1.1) - p) / h; dp = np.linalg.norm(tube(r0, 0.7, 1.1 + h) - p) / h
        assert abs(dt - np.sqrt(2 / r0 - 1)) < 1e-6 and abs(dp - r0) < 1e-6
        assert abs(np.dot(tube(r0, 0.7 + h, 1.1) - p, tube(r0, 0.7, 1.1 + h) - p)) < 1e-15

    # 6. Light round the tube: pi, checked against the repo's standard photon orbit equation
    #    (du/dphi)^2 = 1/b^2 - u^2 + 2u^3 with 1/b = 0, u from 1/2 to infinity (substitution u = 1/2 + s^2).
    turn = quad(lambda s: 2.0 / ((0.5 + s * s) * np.sqrt(2.0)), 0.0, np.inf)[0]
    assert abs(turn - np.pi) < 1e-9 and abs(light_turn(0.0) - np.pi) < 1e-12
    assert abs(light_turn(1.0) - np.pi / 2) < 1e-12
    assert abs(light_turn(0.5, 1.5) - quad(lambda x: 1 / np.sqrt(2 * x - x * x), 0.5, 1.5)[0]) < 1e-10
    assert np.allclose(light_turn(r_of_eta(q[1:-1])), q[1:-1], atol=1e-7)      # phi = eta

    # 7. The flash front against the second-order geodesic equations integrated by solve_ivp,
    #    with Christoffel symbols taken from the sympy metric above (equatorial plane).
    lam = sp.lambdify((r,), [[[Gam[a][b][c].subs(th, sp.pi / 2) for c in (0, 1, 3)] for b in (0, 1, 3)] for a in (0, 1, 3)], "numpy")
    def rhs(_, y):
        G = np.array(lam(y[1]), float); v = y[3:]
        return np.r_[v, -np.einsum("abc,b,c->a", G, v, v)]
    r1, r2 = 1.6, 0.3
    tt, pp = flash_front(r1, r2, n=13)
    for k, a in enumerate(np.linspace(0, 2 * np.pi, 13)):
        E, L = np.sin(a), np.cos(a); f1 = 2 / r1 - 1
        v0 = [E / f1, -np.sqrt(E * E + f1 * L * L / r1 ** 2), L / r1 ** 2]
        hit = lambda _, y: y[1] - r2
        hit.terminal = True
        s = solve_ivp(rhs, (0, 50), [0, r1, 0, *v0], events=hit, rtol=1e-10, atol=1e-12)
        te, _, pe = s.y_events[0][0][:3]
        assert abs(te - tt[k]) < 1e-6 and abs(pe - pp[k]) < 1e-6, (a, te, tt[k], pe, pp[k])
    # its extremes are the two closed forms, and it never wraps the tube
    T, P = flash_front(r1, r2, n=721)
    assert abs(P.max() - light_turn(r2, r1)) < 1e-9 and abs(T.max() - axial_reach(r2, r1)) < 1e-9
    assert abs(flash_front(1.9, 0.0, 5)[1][0] - light_turn(0.0, 1.9)) < 1e-6 and P.max() < np.pi

    # 8. The tide: rates() against finite differences, and the Kasner end (length ~ rem^(-1/3), girth ~ rem^(2/3)).
    for r0 in (1.5, 0.6):
        h = 1e-6; drdtau = -np.sqrt(2 / r0 - 1)
        num_l = (np.log(stretch(r0 + h)) - np.log(stretch(r0 - h))) / (2 * h) * drdtau
        assert abs(num_l - rates(r0)[0]) < 1e-6 and abs(drdtau / r0 - rates(r0)[1]) < 1e-12
    rem = np.array([1e-4, 1e-5]); rr = r_of_tau(np.pi - rem)
    assert abs(np.log(stretch(rr[1]) / stretch(rr[0])) / np.log(rem[1] / rem[0]) + 1 / 3) < 2e-3
    assert abs(np.log(rr[1] / rr[0]) / np.log(rem[1] / rem[0]) - 2 / 3) < 2e-3

    # 9. slices(): equal steps, last one is the line.
    for by in ("tau", "eta"):
        S = slices(9, by); key = S["tau"] if by == "tau" else S["eta"]
        assert np.allclose(np.diff(key), np.pi / 9) and S["r"][-1] < 1e-12 and np.isinf(S["stretch"][-1])
    print("last-thread physics: all checks passed")
    for by in ("tau", "eta"):
        S = slices(9, by)
        print(f"  slices by {by}:")
        for k in range(9):
            print(f"    k={k + 1}  tau={S['tau'][k]:.4f}  r={S['r'][k]:.4f}  stretch={S['stretch'][k]:8.3f}  "
                  f"length(Dt=4)={4 * S['stretch'][k]:8.2f}  turn={np.degrees(S['turn'][k]):6.1f} deg")


if __name__ == "__main__":
    check()
