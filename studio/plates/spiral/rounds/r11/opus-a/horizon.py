"""What the camera sees ON the hole: where each captured ray lands on the horizon. M = 1, conventions of data/physics.py.

A ray of impact parameter b < 3 sqrt 3 at sky angle alpha reaches r after sweeping psi(b, r) in the plane of the ray, so it
lands at the unit vector  n = cos(psi) o + sin(psi) t(alpha),  o = towards the camera, t = the sky direction alpha.
seen(phi, lat, r)      sky angle and b of the point (azimuth phi, latitude lat, radius r) by the direct ray (psi < pi)
swept(alpha, psi, r)   b of the ray at sky angle alpha that has swept psi when it reaches r
landing(alpha, psi)    azimuth and latitude where it lands; latitude 0 is the disk's plane, 90 deg the pole on our side
check()                numeric check.  Run: OMP_NUM_THREADS=1 uv run python <this file>"""
import sys; from pathlib import Path
import numpy as np
sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if p.name == "spiral") / "data"))
import physics as P

FALL = 1 / 3        # inward speed dr/dtau at 6M, with the angular momentum of the 6M orbit, of matter that fell from rest at infinity


def axes(incl):     # disk frame: x to the point of the disk nearest the camera, y to the receding side, z the disk's axis
    return np.array([np.sin(incl), 0, np.cos(incl)]), np.array([0, 1., 0]), np.array([-np.cos(incl), 0, np.sin(incl)])

def swept(alpha, psi, r):
    P.b(0, np.zeros(1), np.full(1, 3.), 1.)                     # loads the table b(psi, ln r)
    b = P._spl.ev(np.clip(psi, .05, TAU), np.log(np.maximum(r, 2)))
    return np.where(psi < .05, b * psi / .05, b)                # head-on rays: b is proportional to psi there, and the table stops at .02
TAU = 2 * np.pi

def seen(phi, lat, r, incl):
    o, right, up = axes(incl); c = np.cos(lat); n = np.column_stack([c * np.cos(phi), c * np.sin(phi), np.sin(lat)])
    alpha = np.unwrap(np.arctan2(n @ right, -(n @ up)))
    return alpha, swept(alpha, np.arccos(np.clip(n @ o, -1, 1)), r)

def landing(alpha, psi, incl):
    o, right, up = axes(incl); alpha, psi = np.atleast_1d(alpha), np.atleast_1d(psi)
    t = np.sin(alpha)[:, None] * right - np.cos(alpha)[:, None] * up
    n = np.cos(psi)[:, None] * o + np.sin(psi)[:, None] * t
    return np.arctan2(n[:, 1], n[:, 0]), np.arcsin(np.clip(n[:, 2], -1, 1))


def check(incl=np.radians(74)):
    from scipy.integrate import solve_ivp
    # 1. in the disk plane this is the tested map of data/physics.py
    phi = np.linspace(.1, 6.2, 60)
    for r in (2., 4., 9.):
        a, b = seen(phi, 0 * phi, np.full_like(phi, r), incl)
        assert np.allclose(np.exp(1j * a), np.exp(1j * P.sky_angle(phi, incl))) and np.abs(b / P.b(0, a, np.full_like(a, r), incl) - 1).max() < 1e-6
    # 2. off the plane, and past half a turn: integrate the photon orbit in 3D, independently of the table
    rng = np.random.default_rng(1); worst = 0
    o, right, up = axes(incl)
    for _ in range(12):
        al, psi = rng.uniform(0, TAU), rng.uniform(.4, 5.2); b = float(swept(np.array([al]), np.array([psi]), np.array([2.]))[0])
        hit = lambda x, y: y[0] - .5
        hit.terminal = True
        s = solve_ivp(lambda x, y: [y[1], 3 * y[0] ** 2 - y[0]], (0, 7), [0, 1 / b], events=hit, rtol=1e-11, atol=1e-13)
        e = s.t[-1]; worst = max(worst, abs(e - psi)); az, la = landing(al, psi, incl); az2, la2 = landing(al, e, incl)
        assert abs(la - la2) < 5e-3
    print(f"landing angle, table against direct integration: worst {worst:.1e} rad"); assert worst < 5e-3
    tiny = [float(swept(np.zeros(1), np.full(1, x), np.full(1, 2.))[0]) / x for x in (.03, .05, .08)]
    assert abs(tiny[0] / tiny[1] - 1) < 1e-9 and abs(tiny[2] / tiny[1] - 1) < 5e-3
    # 3. the rim: at every sky angle the ray inside the oval lands before it meets the disk plane, just outside it after crossing it ONCE,
    #    and it stays 'once' until the second image of the same circle
    for al in np.linspace(0, TAU, 37)[:-1]:
        g = P.sweep_angle(al, incl); z = lambda x: np.cos(x) * o[2] - np.sin(x) * np.cos(al) * up[2]      # height above the plane along the ray
        x = np.linspace(0, g - .01, 200); assert (z(x) > 0).all()
        x = np.linspace(g + .01, g + np.pi - .01, 200); assert (z(x) < 0).all()
    # 4. free fall with FALL has unit energy: E^2 = v^2 + (1 - 2/r)(1 + L^2/r^2) at r = 6
    assert abs(FALL ** 2 + (1 - 2 / 6) * (1 + P.L0 ** 2 / 36) - 1) < 1e-12
    print("horizon.check: all passed")

if __name__ == "__main__": check()
