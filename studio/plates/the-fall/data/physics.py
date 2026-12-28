"""The sky of an observer falling radially from rest at infinity ("rain") into a Schwarzschild hole. M = 1, any r > 0.

psi   : angle on the faller's own sky, measured from the direction of the hole's centre (the fall direction).
        0 = straight down the fall, pi/2 = sideways, pi = straight back out.
sigma : where a star really is: its angle from the fall direction on the flat sky at infinity (0..pi).
        With no hole and no motion the star would be seen at psi = sigma.
Phi   : total azimuth swept by the ray between the faller and infinity.
order : 0 -> Phi = pi - sigma (primary, same side); 1 -> Phi = pi + sigma (opposite side); 2 -> 3 pi - sigma
        (same side again); 3 -> 3 pi + sigma ...  Every order exists at every r > 0.
b     : impact parameter of the ray. BC = 3 sqrt 3 is the shadow edge.

Use:   F = Fall(r_array);  psi = F.track(sigma, order)   # one star, psi at every r, radians
       F.shadow                                          # shadow half-angle at every r, radians
       tau(r), r_of_tau(t)                               # proper time left before r = 0
Run this file to run check().
"""
import sys
from pathlib import Path

import numpy as np
from scipy.special import ellipk, ellipkinc

sys.path.append(str(Path(__file__).resolve().parents[4]))  # repo root, for check()
BC = 3 * np.sqrt(3)
_X, _W = np.polynomial.legendre.leggauss(240)


def tau(r):
    """Proper time the faller still has before r = 0 (dr/dtau = -sqrt(2/r)). 4/3 at the horizon."""
    return np.sqrt(2) / 3 * np.asarray(r, float) ** 1.5


def r_of_tau(t):
    return (3 * np.asarray(t, float) / np.sqrt(2)) ** (2 / 3)


def b_of_P(P):
    return np.sqrt(P ** 3 / (P - 2))


def rain_cos(b, r, ingoing=True):
    """cos(psi) for a ray of impact parameter b met at radius r by the faller. Regular through r = 2 for ingoing rays.
    Painleve-Gullstrand frame: v = sqrt(2/r), rdot = -/+ s, s = sqrt(1 - b^2 (1 - 2/r)/r^2),
    Tdot = (1 + v^2 b^2/r^2)/(1 + v s) (ingoing) or (1 + v s)/(1 - 2/r) (outgoing, r > 2), cos psi = v + rdot/Tdot.
    Outside the horizon this is the special-relativistic aberration (p + v)/(1 + v p) with p = rdot."""
    b, r = np.broadcast_arrays(np.asarray(b, float), np.asarray(r, float))
    v = np.sqrt(2 / r); s = np.sqrt(np.clip(1 - b ** 2 * (1 - 2 / r) / r ** 2, 0, None))
    with np.errstate(divide="ignore", invalid="ignore"):
        out = v + s * (1 - 2 / r) / (1 + v * s)
    return np.where(ingoing, v - s * (1 + v * s) / (1 + v ** 2 * b ** 2 / r ** 2), out)


def static_cos(b, r, ingoing=True):
    """Same angle for an observer held at rest at r > 2 (no aberration): the comparison case."""
    b, r = np.broadcast_arrays(np.asarray(b, float), np.asarray(r, float))
    s = np.sqrt(np.clip(1 - b ** 2 * (1 - 2 / r) / r ** 2, 0, None))
    return np.where(ingoing, -s, s)


def shadow(r):
    """Half-angle of the shadow on the faller's sky: the b = BC ray, outgoing for r > 3, ingoing for r <= 3."""
    r = np.asarray(r, float)
    return np.arccos(np.clip(rain_cos(BC, r, r <= 3), -1, 1))


def shadow_static(r):
    r = np.asarray(r, float)
    return np.arccos(np.clip(static_cos(BC, r, r <= 3), -1, 1))


def sweep_direct(b, r):
    """Phi for a ray with b < BC that comes straight in from infinity to r (any r > 0).
    Phi = int_0^{1/r} du / sqrt(d + w^2 (1 + 2 w)), w = u - 1/3, d = 1/b^2 - 1/27; w = sqrt(d) sinh t makes it smooth."""
    b, r = np.broadcast_arrays(np.asarray(b, float), np.asarray(r, float))
    d = np.sqrt(1 / b ** 2 - 1 / 27.0)
    t0, t1 = np.arcsinh(-1 / (3 * d)), np.arcsinh((1 / r - 1 / 3.0) / d)
    t = t0[..., None] + (t1 - t0)[..., None] * (_X + 1) / 2
    sh = np.sinh(t); w = d[..., None] * sh
    return (np.cosh(t) / np.sqrt(1 + sh ** 2 * (1 + 2 * w)) * _W).sum(-1) * (t1 - t0) / 2


def sweep_P(P, r, past_periastron):
    """Phi for a ray of periastron P (3 < P <= r), before or after its periastron: Luminet's elliptic integrals."""
    P = np.asarray(P, float)
    Q = np.sqrt((P - 2) * (P + 6)); m = (Q - P + 6) / (2 * Q)
    F = lambda s2: ellipkinc(np.arcsin(np.sqrt(np.clip(s2, 0, 1))), m)
    Finf, Fo = F((Q - P + 2) / (Q - P + 6)), F((Q - P + 2 + 4 * P / r) / (Q - P + 6))
    g = 2 * np.sqrt(P / Q)
    return g * ((2 * ellipk(m) - Finf - Fo) if past_periastron else (Fo - Finf))


def sky_map(r, cosfn=rain_cos):
    """(Phi, psi) along the whole sky seen at r, Phi increasing from 0 (straight back out) to 20 (the shadow edge to 1e-8)."""
    b = np.unique(np.r_[BC * (1 - np.geomspace(1e-11, 0.3, 420)), BC * np.geomspace(1e-9, 0.7, 900), np.linspace(0, BC, 1602)[1:-1]])   # dense at b -> 0 and b -> BC
    Phi = [sweep_direct(b, r)]; c = [cosfn(b, r, True)]
    if r > 3:
        g = np.unique(np.r_[np.geomspace(1e-11, 1, 500), 1 - np.geomspace(1e-9, 1, 500), np.linspace(0, 1, 1602)]); g = g[(g > 0) & (g < 1)]
        P = 3 + (r - 3) * g
        Phi += [sweep_P(P, r, False), sweep_P(P[::-1], r, True)]
        c += [cosfn(b_of_P(P), r, True), cosfn(b_of_P(P[::-1]), r, False)]
    Phi, c = np.concatenate(Phi), np.concatenate(c)
    k = np.r_[True, np.diff(np.maximum.accumulate(Phi)) > 1e-9] & (Phi < 20)      # beyond Phi = 20 psi has converged to 1e-8
    return Phi[k], np.minimum.accumulate(np.arccos(np.clip(c[k], -1, 1)))         # accumulate: removes 1e-9 rounding ripple at psi = pi


class Fall:
    """Star tracks along the fall. r: radii (any order, any r > 0) at which the sky is evaluated."""

    def __init__(self, r, static=False):
        self.r = np.asarray(r, float); self.tau = tau(self.r)
        self.maps = [sky_map(x, static_cos if static else rain_cos) for x in self.r]
        self.shadow = shadow_static(self.r) if static else shadow(self.r)

    def view(self, Phi):
        """psi (radians, from the fall direction) at which a ray of total sweep Phi is seen, at every r."""
        return np.array([np.interp(Phi, a, p) for a, p in self.maps])

    def track(self, sigma, order=0):
        """psi(r) of one star at true sky angle sigma (radians, 0..pi). Even orders are on the star's own side of the
        hole, odd orders on the opposite side: flip the sign of the drawn angle for odd orders."""
        k = order // 2
        return self.view((2 * k + 1) * np.pi + (sigma if order % 2 else -sigma))


def check():
    from scipy.integrate import solve_ivp, quad
    from eventHorizon.physics.geodesics import lambda_objective, impact_parameter
    rep = {}
    # 1. the editor's numbers for the shadow half-angle, and the exact horizon value cos = 23/31
    want = {30: 7.4, 10: 17.3, 3: 35.0, 2: 42.1, 1: 53.0}
    got = {k: float(np.degrees(shadow(k))) for k in want}
    rep["shadow deg at 30,10,3,2,1"] = [round(v, 3) for v in got.values()]
    assert all(abs(got[k] - want[k]) < 0.35 for k in want), got
    assert abs(float(rain_cos(BC, 2.0, True)) - 23 / 31) < 1e-13
    assert abs(float(shadow(3.0)) - np.arccos(np.sqrt(2 / 3))) < 1e-12              # at r = 3 the edge ray is tangential: cos psi = v
    assert abs(np.degrees(shadow(1e-8)) - 90) < 0.01 and (np.diff(shadow(np.geomspace(1e-6, 1e4, 4000))) < 0).all()
    # 2. the aberration formula against a metric calculation with no closed form in it: Painleve-Gullstrand metric,
    #    faller u = (1, -v, 0), photon covector (-1, k_r, b), cos = (k . e_r)/(-k . u), both sides of the horizon
    err = 0
    for r in (0.3, 1.0, 1.9, 2.0, 2.1, 2.9, 3.5, 8.0, 40.0):
        v = np.sqrt(2 / r); g = np.array([[-(1 - 2 / r), v, 0], [v, 1, 0], [0, 0, r * r]]); gi = np.linalg.inv(g)
        for b in (0.0, 0.5, 2.0, 5.0, BC, 5.5, 9.0, 30.0):
            for kr in np.roots([gi[1, 1], -2 * gi[0, 1], gi[0, 0] + gi[2, 2] * b * b]):   # null condition for k_r
                if abs(kr.imag) > 1e-9: continue
                k = gi @ np.array([-1.0, kr.real, b])
                if k[0] <= 0: continue                                                    # future-directed rays only
                u = np.array([1.0, -v, 0]); E = -(k @ g @ u); n = k / E - u               # unit propagation direction in the rest frame
                er = np.array([0, 1.0, 0])                                                # unit, orthogonal to u in this metric
                cos_view = n @ g @ er                                                     # view = -n, hole direction = -e_r
                err = max(err, abs(cos_view - float(rain_cos(b, r, k[1] < 0))))
    rep["max |cos psi - metric|"] = err; assert err < 1e-11, err
    # 3. the sweep against the orbit equation u'' = -u + 3 u^2 integrated from the faller's radius out to u = 0,
    #    and the assembled sky map against single rays
    err = em = 0
    ev = lambda p, y: y[0]
    ev.terminal, ev.direction = True, -1
    for r in (0.2, 1.0, 2.0, 2.999, 3.001, 6.0, 30.0):
        Phi, psi = sky_map(r)
        assert (np.diff(Phi) > 0).all() and (np.diff(psi) <= 0).all() and (np.diff(np.interp(np.linspace(0, 9, 91), Phi, psi)) < 0).all(), r   # one-to-one
        rays = [(b, True) for b in (0.3, 2.0, 4.5, 5.0, 5.19, BC - 1e-4)]
        if r > 3: rays += [(b_of_P(P), ing) for P in 3 + (r - 3) * np.array([1e-4, 0.01, 0.3, 0.9]) for ing in (True, False)]
        for b, ing in rays:
            mine = float(sweep_direct(b, r)) if b < BC else float(sweep_P(np.roots([1, 0, -b * b, 2 * b * b]).real.max(), r, not ing))
            u0 = 1 / r; du = np.sqrt(max(1 / b ** 2 - u0 ** 2 + 2 * u0 ** 3, 0)) * (-1 if ing else 1)
            sol = solve_ivp(lambda p, y: [y[1], -y[0] + 3 * y[0] ** 2], (0, 40), [u0, du], events=ev, rtol=1e-12, atol=1e-14)
            if mine < 12: err = max(err, abs(sol.t_events[0][0] - mine))                # past 12 rad the ODE itself loses digits
            em = max(em, abs(np.interp(mine, Phi, psi) - np.arccos(float(rain_cos(b, r, ing)))))
    rep["max |Phi - ODE| rad"] = err; rep["max |sky_map - single ray| rad"] = em; assert err < 1e-6 and em < 1e-5, (err, em)
    q = quad(lambda u: 1 / np.sqrt(1 / 16.0 - u * u + 2 * u ** 3), 0, 2.0, limit=400)[0]   # plain quadrature, b = 4, r = 0.5
    rep["|sweep_direct - quad|"] = abs(q - float(sweep_direct(4.0, 0.5))); assert rep["|sweep_direct - quad|"] < 1e-9
    # 4. the repo's tested eq.13 machinery gives the same impact parameter for our outside rays
    ob = lambda_objective(); db = 0; ro = 15.0
    for P in (3.6, 4.0, 5.0, 6.0, 8.0, 10.0):
        Phi = float(sweep_P(P, ro, True)); n = int(Phi > np.pi); gam = Phi if n == 0 else 2 * np.pi - Phi
        al, inc = (np.pi, gam - np.pi / 2) if gam > np.pi / 2 else (0.0, np.pi / 2 - gam)
        A = (al + np.pi) % (2 * np.pi) if n else al
        db = max(db, abs(float(impact_parameter(np.array([A]), ro, inc, n, 1.0, ob)[0]) - b_of_P(P)))
    rep["max |b - impact_parameter|"] = db; assert db < 1e-3, db
    # 5. limits. Far out the faller and the static observer agree, and both tend to the flat sky psi = sigma.
    rr = np.array([1e3, 1e5]); Fr, Fs = Fall(rr), Fall(rr, static=True); sg = np.radians([20, 60, 90, 120, 170])
    d = np.array([Fr.track(s) - Fs.track(s) for s in sg]); e = np.array([Fr.track(s) - s for s in sg])
    rep["rain - static at 1e3, 1e5 (rad)"] = [float(abs(d[:, 0]).max()), float(abs(d[:, 1]).max())]
    assert abs(d[:, 0]).max() < 0.05 and abs(d[:, 1]).max() < 0.005 and abs(e[:, 1]).max() < 0.005
    assert abs(d[:, 1]).max() < abs(d[:, 0]).max() * 0.12                                  # the difference falls like v = sqrt(2/r)
    assert abs(float(shadow(1e4) / shadow_static(1e4)) - 1) < 0.02
    # 6. nothing jumps: tracks and the shadow are smooth through r = 3 and r = 2
    rr = np.r_[3 + np.array([1e-4, -1e-4]), 2 + np.array([1e-4, -1e-4])]; F = Fall(rr); j = abs(np.diff(F.shadow)[::2]).max()
    for s in np.radians([5, 40, 90, 150]):
        for o in (0, 1, 2): j = max(j, abs(np.diff(F.track(s, o))[::2]).max())
    rep["max jump across r = 3, 2 (rad)"] = float(j); assert j < 3e-4, j
    # 7. the end: cos psi -> sqrt(r/2) - r^1.5/(sqrt2 b), so every star with b of order 1 lands in a band at the shadow's lip
    r = 1e-3; b = np.array([0.5, 2.0, BC]); a = np.sqrt(r / 2) - r ** 1.5 / (np.sqrt(2) * b)
    assert abs(rain_cos(b, r, True) - a).max() < 1e-5
    return rep


if __name__ == "__main__":
    for k, v in check().items(): print(f"{k}: {v}")
    print("r     tau    shadow(rain)  shadow(static)  dark share of sky   [deg]")
    for r in (30, 10, 6, 3, 2, 1, 0.5, 0.1, 0.01):
        s = float(shadow(r)); print(f"{r:<5} {float(tau(r)):7.3f}  {np.degrees(s):7.2f}  {np.degrees(float(shadow_static(r))) if r > 2 else float('nan'):10.2f}  {(1 - np.cos(s)) / 2:10.4f}")
