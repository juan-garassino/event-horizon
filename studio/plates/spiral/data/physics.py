"""Physics for the one-line spiral that the repo and the kit lack. Geometric units, M = 1.

b(n, alpha, r, incl)      impact parameter for ANY r in [2, 400], ANY inclination, orders n = 0, 1
image(n, alpha, r, incl)  the same as image-plane points (x right, y up), same convention as the kit's Lens
flux(n, alpha, r, incl)   (observed flux, 1+z) from the repo's tested functions; flux is 0 for r <= 6; 1+z is for circular orbits
azimuth(alpha, incl)      azimuth phi on the disk (unwrapped); sky_angle(phi, incl) is its inverse
plunge(r, v)              azimuth swept by free fall from r = 6 down to r, for inward dr/dtau = v at r = 6
thread(phi, ...)          the single line: r(phi), chosen spiral outside 6M, free fall from 6M to the horizon
line(...)                 the wobbling line in page mm around the hole, plus what every sample encodes
to_page(...), BOUNDS      page placement and frame clipping, in the form studio_render.py wants
horizon_line(...)         image of the r = 2 circle of the disk plane, where the line ends
ghost_line(...)           the one ghost curve, already ended where the thread's sheet hides it
check()                   asserts all of it.   Run:  OMP_NUM_THREADS=1 uv run python studio/plates/spiral/data/physics.py

alpha is the angle on the SKY: 0 below the hole, pi/2 right (receding), pi above, 3pi/2 left (approaching).
phi is the angle on the DISK: 0 nearest the observer, pi/2 right, growing in the direction the gas moves.
"""
from pathlib import Path
import sys
import numpy as np
ROOT = Path(__file__).resolve().parents[4]
sys.path[:0] = [str(ROOT), str(ROOT / "studio" / "kit")]
from scipy.interpolate import RectBivariateSpline
from eventHorizon.physics.fast_geodesics import redshift_vec, flux_observed_vec

BC = 3 * np.sqrt(3)
L0 = 2 * np.sqrt(3)                                   # angular momentum of the r = 6 orbit
FILE = Path(__file__).with_name("b_gamma_r.npz")
_x, _w = np.polynomial.legendre.leggauss(160); _x, _w = (_x + 1) / 2, _w / 2


# ---- photon orbits: angle swept from infinity, (du/dpsi)^2 = 1/b^2 - u^2 + 2u^3 ----
def _periastron(b):
    """Largest root P of P^3 - b^2 (P - 2) = 0, for b > 3 sqrt 3."""
    return 2 * b / np.sqrt(3) * np.cos(np.arccos(np.clip(-BC / b, -1, 1)) / 3)

def _sweep(b, u1):
    """Integral of du / sqrt(1/b^2 - u^2 + 2u^3) from 0 to u1; u = u1 (1 - x^2) tames the turning point."""
    x = _x[:, None]; u = u1 * (1 - x ** 2)
    q = 1 / b ** 2 - u ** 2 + 2 * u ** 3
    return (_w[:, None] * 2 * u1 * x / np.sqrt(np.maximum(q, 1e-300))).sum(0)

def _solve(gamma, r):
    """b of the ray that reaches radius r after sweeping gamma (arrays of one shape)."""
    u = 1 / r
    top = np.where(r > 3, r / np.sqrt(np.maximum(1 - 2 / r, 1e-9)), BC)      # b whose turning point is r
    inbound = np.where(r > 3, gamma <= _sweep(top * (1 - 1e-13), u), True)
    lo = np.where(inbound, 1e-6, BC); hi = np.where(inbound, top, top)
    for _ in range(60):
        m = (lo + hi) / 2
        swept = np.where(inbound, _sweep(m, u), 0.0)
        o = ~inbound
        if o.any(): swept[o] = 2 * _sweep(m[o], 1 / _periastron(m[o])) - _sweep(m[o], u[o])
        up = np.where(inbound, swept < gamma, swept > gamma)
        lo, hi = np.where(up, m, lo), np.where(up, hi, m)
    return (lo + hi) / 2

def _table():
    if not FILE.exists():
        g = np.linspace(0.02, 2 * np.pi, 315); lr = np.linspace(np.log(2.0), np.log(400.0), 180)
        tab = np.array([_solve(np.full_like(lr, x), np.exp(lr)) for x in g])
        np.savez(FILE, gamma=g, logr=lr, b=tab)
    t = np.load(FILE); return RectBivariateSpline(t["gamma"], t["logr"], t["b"])

_spl = None
def sweep_angle(alpha, incl, n=0):
    """Angle between the line of sight and the disk point, along the ray: Luminet's gamma + n pi."""
    c = np.cos(alpha); return np.arccos(c / np.sqrt(c ** 2 + 1 / np.tan(incl) ** 2)) + n * np.pi

def b(n, alpha, r, incl):
    global _spl
    if _spl is None: _spl = _table()
    return _spl.ev(sweep_angle(alpha, incl, n), np.log(r))

def image(n, alpha, r, incl):
    q = b(n, alpha, r, incl); return np.column_stack([q * np.sin(alpha), -q * np.cos(alpha)])

def flux(n, alpha, r, incl):
    z = redshift_vec(r, alpha, incl, 1.0, b(n, alpha, r, incl)); return flux_observed_vec(r, 1.0, z), z


# ---- sky angle <-> disk azimuth: tan(phi) = cos(incl) tan(alpha), quadrant kept ----
def _turn(a, k):
    t = np.round(a / (2 * np.pi)) * 2 * np.pi; return t + np.arctan2(np.sin(a - t) * k, np.cos(a - t))
def azimuth(alpha, incl): return _turn(np.asarray(alpha, float), np.cos(incl))       # add pi for the ghost
def sky_angle(phi, incl): return _turn(np.asarray(phi, float), 1 / np.cos(incl))


# ---- free fall inside 6M with the angular momentum of the 6M orbit: (dr/dtau)^2 = v^2 + (6/r - 1)^3 / 9 ----
def plunge(r, v):
    r = np.atleast_1d(np.asarray(r, float)); x = _x[:, None]; q = r + (6 - r) * x
    return (_w[:, None] * (6 - r) * L0 / q ** 2 / np.sqrt(v ** 2 + (6 / q - 1) ** 3 / 9)).sum(0)

def inflow(pitch): return pitch / (2 * np.pi) * L0 / 36      # v at 6M that continues a spiral of `pitch` M per turn

def thread(phi, pitch=1.6, growth=0.0, phi6=0.0):
    """r(phi). Outside 6M: dr/dturn = pitch + growth (r - 6), r falling as phi grows (the gas's own sense).
    phi6 = azimuth where the line crosses 6M. NaN once the line has crossed the horizon."""
    back = (phi6 - np.asarray(phi, float)) / (2 * np.pi)      # turns still to go before 6M
    with np.errstate(over="ignore"):
        out = 6 + pitch * (back if growth == 0 else np.expm1(growth * np.maximum(back, 0)) / growth)
    rr = np.linspace(6, 2, 4001); swept = plunge(rr, inflow(pitch))
    return np.where(back >= 0, out, np.interp(-2 * np.pi * back, swept, rr, right=np.nan))


# ---- the drawn line. The wobble is a displacement of b at fixed alpha: strictly along the ray from the hole's centre, ----
# ---- and it stays inside its own lane (half way to each neighbouring turn), so no two turns can ever cross.          ----
def flux_peak(incl):
    a, r = np.meshgrid(np.linspace(np.pi, 2 * np.pi, 361), np.linspace(6.5, 20, 271))
    return float(flux(0, a.ravel(), r.ravel(), incl)[0].max())

def line(incl, s, pitch, growth, phi6, power=1.0, wavelength=1.9, clear=0.9, amp=None, doppler=False, rmax=395):
    """incl in radians, s = mm per M. Returns dict: xy (page mm, hole's centre at 0,0, y DOWN), alpha, r, z, tone, room, mean.
    tone = (F / Fmax)^power.  amp=None: tone is the fraction of the free half lane the crest fills.
    amp=A0 (mm): crest height is A0 * tone everywhere; raises if a lane is too narrow for it.
    wavelength is in mm, measured across the strands (b s dalpha); doppler=True multiplies it by (1+z)."""
    v = inflow(pitch); total = plunge(2.0, v)[0]
    turns = np.log1p(growth * (rmax - 6) / pitch) / growth
    lim = sky_angle(np.array([phi6 - 2 * np.pi * turns, phi6 + total * (1 - 1e-6)]), incl)
    radius = lambda q: np.clip(np.nan_to_num(thread(q, pitch, growth, phi6), nan=2.0), 2, 400)
    a = np.linspace(*lim, int((lim[1] - lim[0]) / 2e-3)); m = b(0, a, radius(azimuth(a, incl)), incl) * s
    rate = np.maximum(m * 20 / wavelength, np.hypot(m, np.gradient(m, a)) / 0.2)          # samples per radian
    n = np.r_[0, np.cumsum((rate[1:] + rate[:-1]) / 2 * np.diff(a))]
    a = np.interp(np.arange(0, n[-1]), n, a); phi = azimuth(a, incl); r = radius(phi)
    m = b(0, a, r, incl) * s; F, z = flux(0, a, r, incl); tone = (F / flux_peak(incl)) ** power
    steep = m / np.hypot(m, np.gradient(m, a))                                             # sin(angle between ray and turn)
    lane = [np.abs(b(0, a, radius(phi + k), incl) * s - m) / 2 for k in (-2 * np.pi, 2 * np.pi)]
    room = [np.maximum(g - clear / 2 / steep, 0) for g in lane]                            # outward, inward
    if amp is None: up, down = room[0] * tone, room[1] * tone
    else:
        up = down = amp * tone; on = r > 6.0
        most = float((np.minimum(*room)[on] / np.maximum(tone[on], 1e-9)).min())
        if amp > most: raise ValueError(f"amp {amp} mm does not fit: at most {most:.2f} mm")
    fade = np.clip((up + down - .15) / .25, 0, 1); fade = fade ** 2 * (3 - 2 * fade)          # below half a pen width: straight
    q = 2 * np.pi * m / (wavelength * (z if doppler else 1.0))
    w = np.sin(np.r_[0, np.cumsum((q[1:] + q[:-1]) / 2 * np.diff(a))])
    rad = m + np.where(w > 0, up, down) * fade * w
    return dict(xy=np.column_stack([rad * np.sin(a), rad * np.cos(a)]), alpha=a, r=r, z=z, tone=tone,
                room=np.minimum(*room), gap=2 * lane[0] * steep, mean=np.column_stack([m * np.sin(a), m * np.cos(a)]))

def ghost_line(incl, s, pitch, growth, phi6, r=9.55):
    """Ghost of the circle at r in page mm, kept where no turn of the thread with radius >= 6M lies in front."""
    a = np.linspace(0, 2 * np.pi, 20001); q = b(1, a, np.full_like(a, r), incl); phi = azimuth(a, incl)
    edge = np.full_like(a, np.inf)
    for k in range(-3, 4):
        t = thread(phi - 2 * np.pi * k, pitch, growth, phi6); ok = (t >= 6) & (t < 395)
        edge[ok] = np.minimum(edge[ok], b(0, a[ok], t[ok], incl))
    keep = q < edge; return s * np.column_stack([q * np.sin(a), q * np.cos(a)])[keep]

def horizon_line(incl, s):
    a = np.linspace(0, 2 * np.pi, 1441); q = b(0, a, np.full_like(a, 2.0), incl) * s
    return np.column_stack([q * np.sin(a), q * np.cos(a)])


BOUNDS = (15.0, -195.0, 282.0, -15.0)                     # give this to the renderer: scale is then exactly 1 mm per unit
def to_page(xy, cx, cy, shortest=15.0):
    """Hole at page position (cx, cy) mm from the top left. Clips at the 15 mm frame, drops slivers that only graze it."""
    p = np.asarray(xy) + [cx, cy]; ok = (p[:, 0] >= 15) & (p[:, 0] <= 282) & (p[:, 1] >= 15) & (p[:, 1] <= 195)
    e = np.flatnonzero(np.diff(np.r_[0, ok.astype(int), 0])); out = [p[i:j] * [1, -1] for i, j in zip(e[::2], e[1::2])]
    return [q for q in out if len(q) > 1 and np.hypot(*np.diff(q, axis=0).T).sum() >= shortest]


def check():
    from scipy.integrate import quad, solve_ivp
    from lens import Lens
    a = np.linspace(0, 2 * np.pi, 180, endpoint=False)
    for inc in (30, 60, 80):                                # against the repo's eq. 13 solver (kit tables)
        lens = Lens(inc, wide=True)
        for n in (0, 1):
            far = near = 0.0
            for r in lens.r[[1, 8, 20, 45, 70, 94]]:
                q = b(n, a, np.full_like(a, r), np.radians(inc)); d = np.abs(q / lens.b(n, a, np.full_like(a, r)) - 1)
                far, near = max(far, d[q > BC + .06].max()), max(near, d[q <= BC + .06].max(initial=0))
            # rays with b < 3 sqrt 3 have no periastron: there the kit falls back on Luminet's Newtonian ellipse
            print(f"incl {inc} order {n}: difference from the eq. 13 tables {far:.1e} (rays with b < 5.2: {near:.1e})")
            assert far < 1e-3 and near < 0.05
    for g, r in ((0.3, 2.0), (1.5, 2.5), (2.9, 2.0), (2.9, 4.0), (2.9, 5.5), (4.5, 5.0), (6.0, 6.0)):   # direct integration
        q = float(_solve(np.array([g]), np.array([r]))[0])
        s = solve_ivp(lambda t, y: [y[1], 3 * y[0] ** 2 - y[0]], (0, g), [0, 1 / q], rtol=1e-11, atol=1e-13)
        got = 1 / s.y[0, -1]; assert abs(got - r) < 1e-4 * r, (g, r, got)
        near = float(b(0, np.array([0.0]), np.array([r]), np.pi / 2 - g)[0]) if g < np.pi / 2 else q
        assert abs(near / q - 1) < 1e-3
    exact = lambda r: np.sqrt(12 / (6 / r - 1))             # v = 0: r = 6 / (1 + 12 / phi^2), horizon at phi = sqrt 6
    got = quad(lambda r: L0 / r ** 2 / np.sqrt((6 / r - 1) ** 3 / 9), 2, 5)[0]
    assert abs(got - (exact(5.0) - exact(2.0))) < 1e-8 and abs(exact(2.0) - np.sqrt(6)) < 1e-12
    for v in (0.01, 0.024, 0.05):                           # the quadrature used for drawing
        full = quad(lambda r: L0 / r ** 2 / np.sqrt(v ** 2 + (6 / r - 1) ** 3 / 9), 2, 6, epsabs=1e-10)[0]
        assert abs(plunge(2.0, v)[0] - full) < 1e-6
    v = 0.024; r1 = 3.0                                    # geodesic equation d2u/dphi2 = 1/L^2 - u + 3u^2
    s = solve_ivp(lambda t, y: [y[1], 1 / L0 ** 2 - y[0] + 3 * y[0] ** 2], (0, plunge(r1, v)[0]), [1 / 6, v / L0], rtol=1e-11, atol=1e-13)
    assert abs(1 / s.y[0, -1] - r1) < 1e-4
    p = np.linspace(-9, 9, 999)
    for i in np.radians((30, 60, 80)):
        assert np.allclose(azimuth(sky_angle(p, i), i), p, atol=1e-9)
        assert np.allclose(np.cos(sweep_angle(sky_angle(p, i), i)), np.sin(i) * np.cos(p))    # spherical geometry
    assert np.allclose(sweep_angle(np.array([0, np.pi]), np.radians(80)), np.radians([10, 170]))
    d = line(np.radians(80), 5.2, 2.0, .14, 5.72, .7)       # the line: ends on the horizon, never leaves its lane
    assert np.hypot(*(horizon_line(np.radians(80), 5.2) - d["xy"][-1]).T).min() < 0.1
    assert d["gap"][d["r"] > 6].min() > 1.5 and np.all(np.diff(d["r"]) < 1e-9)
    print("physics.check: all passed")

if __name__ == "__main__": check()
