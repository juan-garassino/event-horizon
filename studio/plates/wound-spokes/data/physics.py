"""Physics of the wound-spokes plate: sheared spokes, seen with the light's travel time. Geometric units, M = 1.

arm(n, phi0, T, incl, r)     sky polyline (len(r) x 2) of the spoke painted at azimuth phi0, seen T after painting
azimuth_seen(...)            the disk azimuth phi(r) behind it, solved with the light delay
delay(n, phi, r, incl)       light travel time to the camera, minus that of the reference ray (r = 6, phi = pi/2, n = 0)
rate(r), wound(r, t)         orbital rate r^-1.5; azimuth gained in time t by the gas now at r (orbit, drift, free fall)
radii(...)                   radii spaced so that an arm is smooth on the page
check()                      asserts all of it.   Run:  OMP_NUM_THREADS=1 uv run python studio/plates/wound-spokes/data/physics.py

phi is the azimuth ON THE DISK: 0 nearest the camera, pi/2 right (receding), pi far, growing the way the gas moves
(counterclockwise on the page). It is NOT the sky angle alpha of the kit: tan(phi) = cos(incl) tan(alpha).
incl is in radians. r may be anything in (2, 400]. The b(gamma, r) solver is the spiral plate's, imported from there.
"""
from pathlib import Path
import importlib.util, sys
import numpy as np
from scipy.interpolate import RectBivariateSpline

ROOT = Path(__file__).resolve().parents[4]
sys.path[:0] = [str(ROOT), str(ROOT / "studio" / "kit")]
_s = importlib.util.spec_from_file_location("spiral_physics", ROOT / "studio/plates/spiral/data/physics.py")
rays = importlib.util.module_from_spec(_s); _s.loader.exec_module(rays)

L0 = np.sqrt(12)                                # angular momentum of the 6M orbit
FILE = Path(__file__).with_name("delay_gamma_r.npz")
_x, _w = np.polynomial.legendre.leggauss(160); _x, _w = (_x + 1) / 2, _w / 2


# ---- light travel time -------------------------------------------------------------------------------
# t = int dr / ((1-2/r) S), S = sqrt(1 - b^2 (1-2/r)/r^2). With gamma = the angle the ray sweeps, the same number is
#   t = W + b gamma,  W(r) = -r* - int_0^{1/r} b^2/(1+S) du,  r* = r + 2 ln(r/2 - 1)      (one leg)
# and 2 W(P) - W(r) + b gamma if the ray first dips to its periastron P. R + 2 ln(R/2) of the camera is dropped.
# This form has no singular point, and an error in b enters only squared (Fermat).
def tortoise(r): return r + 2 * np.log(r / 2 - 1)

def _bulk(b, u1):
    u = u1 * (1 - _x[:, None] ** 2)
    S = np.sqrt(np.maximum(1 - b ** 2 * u ** 2 * (1 - 2 * u), 0))
    return (_w[:, None] * 2 * u1 * _x[:, None] * b ** 2 / (1 + S)).sum(0)

def _time(gamma, r, b):
    """(dips, t with the one singular piece removed): one leg gives t + r*, two legs give t - r*."""
    top = np.where(r > 3, r / np.sqrt(np.maximum(1 - 2 / r, 1e-9)), 0)
    dips = (r > 3) & (gamma > rays._sweep(np.maximum(top, 1) * (1 - 1e-13), 1 / r))
    P = rays._periastron(np.maximum(b, rays.BC * (1 + 1e-12)))
    return dips, np.where(dips, -2 * tortoise(np.maximum(P, 2.9)) - 2 * _bulk(b, 1 / P) + _bulk(b, 1 / r), -_bulk(b, 1 / r)) + b * gamma

def _table():
    if not FILE.exists():
        rays.b(0, np.zeros(1), np.full(1, 9.0), 1.0); t = np.load(rays.FILE); g, lr = t["gamma"], t["logr"]; r = np.exp(lr)
        G = np.empty((len(g), len(r)))
        for i, x in enumerate(g):
            d, v = _time(np.full_like(r, x), r, t["b"][i])
            G[i] = np.where(d, v + 2 * tortoise(np.maximum(r, 2.9)), v)      # so that t = G - r* on both branches
        np.savez(FILE, gamma=g, logr=lr, G=G)
    t = np.load(FILE); return RectBivariateSpline(t["gamma"], t["logr"], t["G"])

_spl = None
def travel(gamma, r):
    """Travel time to a camera at R, minus R + 2 ln(R/2)."""
    global _spl
    if _spl is None: _spl = _table()
    return _spl.ev(gamma, np.log(r)) - tortoise(r)

def gamma(phi, incl, n=0):
    """Angle between the line of sight and the disk point, along the ray (n = 0: under pi; n = 1: 2 pi minus it)."""
    g = np.arccos(np.clip(np.sin(incl) * np.cos(phi), -1, 1)); return g if n == 0 else 2 * np.pi - g

REF = np.pi / 2
def delay(n, phi, r, incl):
    r = np.asarray(r, float); return travel(gamma(phi, incl, n), r) - travel(np.array([REF]), np.array([6.0]))[0]


# ---- the gas -----------------------------------------------------------------------------------------
# Outside 6M: circular orbits, dphi/dt = r^-1.5, plus the slow inward drift of accretion, dr/dt = -DRIFT (6/r)^4
# (steep, because thin-disk gas only picks up speed as it nears 6M; past 12M it moves inward by under 0.4M in T = 250).
# Inside 6M: free fall with the momentum of the 6M orbit, (dr/dtau)^2 = w^2 + (6/r - 1)^3 / 9, w = sqrt 2 DRIFT,
# which joins the drift smoothly at 6M. DRIFT = 0 would be bare orbits: phi0 + t r^-1.5 exactly, and nothing ever falls in.
DRIFT, POW = 0.02, 4
def rate(r): return np.asarray(r, float) ** -1.5

def _fall_table():
    """A(r) = time and B(r) = azimuth gained while falling from r to 6M, both negative-going below 6M."""
    w = np.sqrt(2) * DRIFT; E = np.sqrt(8 / 9 + w * w); z = np.linspace(np.log(4.0), np.log(1e-5), 12001); r = 2 + np.exp(z)
    speed = np.sqrt(w * w + (6 / r - 1) ** 3 / 9)
    fa, fb = E * r / speed, L0 / r ** 2 / speed * (r - 2)          # d/dz of time and azimuth, z = ln(r - 2)
    c = lambda f: np.r_[0, np.cumsum((f[1:] + f[:-1]) / 2 * np.diff(z))]
    return z[::-1], c(fa)[::-1], c(fb)[::-1]
_z, _A, _B = _fall_table()

def _clock(r):
    """(A, B): time and azimuth from r down to 6M; differences between two radii are what the gas spends between them."""
    x = np.maximum(r, 6) / 6; z = np.log(np.maximum(np.minimum(r, 6) - 2, 1e-5))
    return (6 / ((POW + 1) * DRIFT) * (x ** (POW + 1) - 1) + np.interp(z, _z, _A),
            6 ** -0.5 / ((POW - 0.5) * DRIFT) * (x ** (POW - 0.5) - 1) + np.interp(z, _z, _B))

def start_radius(r, t):
    """Where the gas now at r was, a time t earlier."""
    a = _clock(r)[0] + t
    return np.where(a >= 0, 6 * (1 + np.maximum(a, 0) * (POW + 1) * DRIFT / 6) ** (1 / (POW + 1)), 2 + np.exp(np.interp(np.minimum(a, 0), _A, _z)))

def wound(r, t):
    """Azimuth gained in time t by the gas that is now at r: the winding of an arm. Tends to t r^-1.5 far out."""
    r = np.asarray(r, float); return _clock(start_radius(r, t))[1] - _clock(r)[1]

def azimuth_seen(n, phi0, T, incl, r, rounds=80):
    """phi = phi0 + wound(r, T - delay(phi, r)), solved by iteration (it contracts: gas is slower than light)."""
    r = np.asarray(r, float); phi = phi0 + wound(r, T)
    for _ in range(rounds):
        new = 0.4 * phi + 0.6 * (phi0 + wound(r, T - delay(n, phi, r, incl))); done = np.abs(new - phi).max() < 1e-9; phi = new
        if done: break
    return phi

def sky(n, phi, r, incl):
    return rays.image(n, rays.sky_angle(np.asarray(phi) - n * np.pi, incl), r, incl)

def radii(r_out=390.0, r_in=2.05, count=6000):
    """Dense near the hole and through 6M, where an arm turns fastest."""
    return np.r_[np.geomspace(r_out, 6, count), 6 - (6 - r_in) * np.linspace(0, 1, count // 3)[1:] ** 2]

def arm(n, phi0, T, incl, r=None, wait=True):
    """One continuous line, outside to horizon. wait=False leaves the light delay out: for comparison only, a false picture."""
    r = radii() if r is None else r
    phi = azimuth_seen(n, phi0, T, incl, r) if wait else phi0 + wound(r, T)
    return sky(n, phi, r, incl)


def check():
    from scipy.integrate import quad, solve_ivp
    from lens import Lens
    from eventHorizon.physics.fast_geodesics import redshift_vec
    # 1. time against a direct integration of the ray, r'' = b^2 (r-3)/r^4, t' = 1/(1-2/r), phi' = b/r^2 (affine parameter)
    R, worst = 4000.0, 0.0
    for g, r in ((0.5, 40.0), (0.6, 6.0), (1.2, 2.3), (1.57, 6.0), (2.4, 10.0), (2.9, 100.0), (2.6, 3.5), (3.9, 6.0), (5.0, 12.0)):
        b = float(rays._solve(np.array([g]), np.array([r]))[0])
        th = float(rays._sweep(np.array([b]), np.array([1 / R]))[0])            # already swept between infinity and R
        s = solve_ivp(lambda l, y: [y[1], b * b * (y[0] - 3) / y[0] ** 4, 1 / (1 - 2 / y[0]), b / y[0] ** 2],
                      (0, 3 * R), [R, -np.sqrt(1 - b * b * (1 - 2 / R) / R ** 2), 0, th], rtol=1e-11, atol=1e-10, events=[_event(g)])
        assert abs(s.y[0, -1] / r - 1) < 1e-4, (g, r, s.y[0, -1])
        # camera constant r*(R); a ray that starts at R, not at infinity, is b^2/(2R) short
        got = s.y[2, -1] - tortoise(R) + b * b / (2 * R)
        mine = float(travel(np.array([g]), np.array([r]))[0]); worst = max(worst, abs(got - mine))
        assert abs(got - mine) < 0.01, (g, r, got, mine)
    print(f"travel time against ray integration: worst difference {worst:.1e} M")
    # 2. weak field: t -> -r cos(gamma) - 2 ln(r (1+cos gamma)/4) - 1 + cos(gamma), error falling as 1/r
    for g in (0.3, 1.0, 1.6, 2.2):
        e = [float(travel(np.array([g]), np.array([r]))[0]) + r * np.cos(g) + 2 * np.log(r * (1 + np.cos(g)) / 4) + 1 - np.cos(g) for r in (100.0, 380.0)]
        print(f"weak field gamma {g}: {e[0]:+.3f} at 100M, {e[1]:+.3f} at 380M"); assert abs(e[1]) < 0.12 and abs(e[1]) < abs(e[0])
    # 3. the light-crossing difference far side minus near side tends to 2 r sin(incl)
    for i in (60, 80):
        d = [float(np.diff(delay(0, np.array([0, np.pi]), np.full(2, x), np.radians(i)))[0]) for x in (50.0, 160.0)]
        print(f"incl {i}: far minus near {d[0]:.1f} at 50M, {d[1]:.1f} at 160M; flat {100*np.sin(np.radians(i)):.1f}, {320*np.sin(np.radians(i)):.1f}")
    # 4. the gas: carry elements forward by their equations of motion and find them on the arm
    def flow(t, y):                                                  # y = r, phi; coordinate time
        r = y[0]
        if r >= 6: return [-DRIFT * (6 / r) ** POW, r ** -1.5]
        w = np.sqrt(2) * DRIFT; td = np.sqrt(8 / 9 + w * w) / (1 - 2 / r)
        return [-np.sqrt(w * w + (6 / r - 1) ** 3 / 9) / td, L0 / r ** 2 / td]
    for r0, t in ((30., 200.), (9., 200.), (7.5, 90.), (6.5, 90.), (5., 15.), (30., -50.)):
        s = solve_ivp(flow, (0, t), [r0, 0], rtol=1e-10, atol=1e-11, max_step=0.5); r1, p1 = s.y[:, -1]
        assert abs(float(wound(r1, t)) - p1) < 2e-3 and abs(float(start_radius(r1, t)) - r0) < 2e-3, (r0, t, r1, p1, float(wound(r1, t)))
    # inside 6M the flow is a geodesic: d2u/dphi2 = 1/L^2 - u + 3u^2
    v = np.sqrt(2) * DRIFT; s = solve_ivp(lambda q, y: [y[1], 1 / L0 ** 2 - y[0] + 3 * y[0] ** 2], (0, 9), [1 / 6, v / L0], rtol=1e-11, atol=1e-13,
                                          events=[_reach(1 / 2.2)])
    assert abs(s.t[-1] - (_clock(6.0)[1] - _clock(2.2)[1])) < 1e-3
    for T in (100.0, 250.0):
        print(f"T {T:.0f}: turns wound at 6, 8, 12, 20, 50, 160M", np.round(wound(np.array([6, 8, 12, 20, 50, 160.]), T) / 2 / np.pi, 3),
              "bare orbits", np.round(rate(np.array([6, 8, 12, 20, 50, 160.])) * T / 2 / np.pi, 3))
        assert abs(float(wound(12., T)) / (T * 12 ** -1.5) - 1) < 0.05 and abs(float(wound(20., T)) / (T * 20 ** -1.5) - 1) < 0.005
    # 5. the arm obeys its own equation, and the map agrees with the kit's table and the kit's sense of rotation
    for i in (60, 80):
        inc = np.radians(i); r = radii()
        for n in (0, 1):
            for T in (60., 250.):
                p = azimuth_seen(n, 1.0, T, inc, r); q = 1.0 + wound(r, T - delay(n, p, r, inc))
                assert np.abs(p - q).max() < 1e-7, (i, n, T, np.abs(p - q).max())
            rr = np.linspace(6.5, 158, 300); p = np.linspace(0, 12, 300); a = rays.sky_angle(p - n * np.pi, inc)
            d = np.hypot(*(sky(n, p, rr, inc) - Lens(i, wide=True).image(n, np.mod(a, 2 * np.pi), rr)).T)
            print(f"incl {i} order {n}: largest distance from the kit's image {d.max():.3f} M"); assert d.max() < 0.35
    z = redshift_vec(np.full(2, 10.), np.array([np.pi / 2, 3 * np.pi / 2]), 1.0, 1.0, np.full(2, 10.)); assert z[0] > z[1]
    print("physics.check: all passed")

def _reach(u):
    f = lambda q, y: y[0] - u
    f.terminal = True; return f

def _event(g):
    f = lambda l, y: y[3] - g
    f.terminal = True; return f

if __name__ == "__main__": check()
