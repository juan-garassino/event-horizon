"""Exact sky lensing for a static observer at finite radius ro in Schwarzschild (M = 1, 3 < ro).

theta : angle on the observer's own sky, measured from the direction of the hole's centre.
Phi   : total azimuth swept by the ray between the observer and infinity.
B     : angle of a sky point from the point exactly behind the hole (0 behind the hole, pi behind the observer).
order : 0 -> Phi = pi - B (primary); 1 -> Phi = pi + B (secondary, opposite side); 2 -> 3 pi - B; 3 -> 3 pi + B ...
The closed form is Luminet's eq.13 (eventHorizon.physics.geodesics.expr_u / expr_r_inv) with r = ro.
Run this file to run check().
"""
import sys
from pathlib import Path

import numpy as np
from scipy.special import ellipk, ellipkinc

sys.path.append(str(Path(__file__).resolve().parents[4]))  # repo root, for check()
BC = 3 * np.sqrt(3)


def b_of_P(P):
    return np.sqrt(P ** 3 / (P - 2))


def theta_of_b(b, ro):
    """Local viewing angle (inward branch, 0..pi/2) of a ray with impact parameter b."""
    return np.arcsin(np.clip(b * np.sqrt(1 - 2 / ro) / ro, 0, 1))


def shadow_angle(ro):
    return float(theta_of_b(BC, ro))


def sweep_P(P, ro, past_periastron=True):
    """Phi for a ray of periastron P (3 < P <= ro), by Luminet's elliptic integrals."""
    P = np.asarray(P, float)
    Q = np.sqrt((P - 2) * (P + 6)); m = (Q - P + 6) / (2 * Q)
    F = lambda s2: ellipkinc(np.arcsin(np.sqrt(np.clip(s2, 0, 1))), m)
    Finf, Fo = F((Q - P + 2) / (Q - P + 6)), F((Q - P + 2 + 4 * P / ro) / (Q - P + 6))
    g = 2 * np.sqrt(P / Q)
    return g * ((2 * ellipk(m) - Finf - Fo) if past_periastron else (Fo - Finf))


def deflection(P):
    """Deflection angle for source and observer both at infinity."""
    P = np.asarray(P, float); Q = np.sqrt((P - 2) * (P + 6)); m = (Q - P + 6) / (2 * Q)
    return 4 * np.sqrt(P / Q) * (ellipk(m) - ellipkinc(np.arcsin(np.sqrt((Q - P + 2) / (Q - P + 6))), m)) - np.pi


class Sky:
    """Tabulated Phi(theta) and its inverse, from the shadow edge to theta = 180 degrees."""

    def __init__(self, ro):
        self.ro = float(ro); self.shadow = shadow_angle(ro)
        P = 3 + np.geomspace(1e-6, ro - 3, 6000)
        t1, f1 = theta_of_b(b_of_P(P), ro), sweep_P(P, ro)
        t2 = np.linspace(np.pi / 2, np.pi, 1500)[1:]          # looking outward: no periastron on the way out
        b = ro * np.sin(t2) / np.sqrt(1 - 2 / ro)
        x, w = np.polynomial.legendre.leggauss(200); s = (x + 1) / 2
        u = (1 - s[None] ** 2) / ro                           # u = (1 - s^2)/ro removes the endpoint root at theta = 90 deg
        f2 = (b[:, None] * 2 * s / ro / np.sqrt(1 - b[:, None] ** 2 * u ** 2 * (1 - 2 * u)) * w / 2).sum(1)
        self.theta, self.Phi = np.r_[t1, t2], np.r_[f1, f2]

    def sweep(self, theta):
        return np.interp(theta, self.theta, self.Phi)

    def view(self, Phi):
        """theta at which a ray of total sweep Phi (0..~14 rad) is seen."""
        return np.interp(Phi, self.Phi[::-1], self.theta[::-1])

    def image(self, s, order=0):
        """Unit sky vectors s (N x 3; +z = straight behind the hole) -> (theta, psi) on the observer's sky."""
        s = np.asarray(s, float); B = np.arctan2(np.hypot(s[:, 0], s[:, 1]), s[:, 2]); psi = np.arctan2(s[:, 1], s[:, 0])
        k = order // 2
        return (self.view((2 * k + 1) * np.pi - B), psi) if order % 2 == 0 else (self.view((2 * k + 1) * np.pi + B), psi + np.pi)

    @property
    def ring(self):
        """Einstein ring: every ray with Phi = pi comes from the one point behind the hole."""
        return float(self.view(np.pi))


def stereo(theta, psi):
    """Stereographic page projection centred on the hole. Without gravity every sky circle is drawn as a true circle."""
    R = 2 * np.tan(np.asarray(theta) / 2)
    return np.column_stack([R * np.cos(psi), R * np.sin(psi)])


def stereo_out(theta, psi):
    """Same projection for a viewer who has turned round: centred on the direction away from the hole.
    x is mirrored because left and right swap when you turn; the shadow is everything outside its edge circle."""
    R = 2 * np.tan((np.pi - np.asarray(theta)) / 2)
    return np.column_stack([-R * np.cos(psi), R * np.sin(psi)])


def axis(tilt_deg, page_deg):
    """Grid axis: tilt from the point behind the hole, page_deg = its direction in the image plane (0 right, 90 up)."""
    t, a = np.radians([tilt_deg, page_deg]); return np.array([np.sin(t) * np.cos(a), np.sin(t) * np.sin(a), np.cos(t)])


def meridians(ax, n):
    """n great circles through both poles of ax (2n meridians, 180/n degrees apart)."""
    e1 = np.cross(ax, [0, 0, 1.0]); e1 /= np.linalg.norm(e1); e2 = np.cross(ax, e1)
    return [circle(np.cos(t) * e1 + np.sin(t) * e2, 90) for t in np.pi * (np.arange(n) + .5) / n]


def shadow_edge(sky, project=stereo, n=2001):
    a = np.linspace(0, 2 * np.pi, n); return project(np.full(n, sky.shadow), a)


def frame(sky, radius_mm, cx, cy, project=stereo):
    """Bounds for lens.finish that put the hole axis at page (cx, cy) mm (y down) and draw the shadow edge at radius_mm."""
    s = radius_mm / np.hypot(*shadow_edge(sky, project)[0])
    return ((15 - cx) / s, (cy - 195) / s, (282 - cx) / s, (cy - 15) / s)


def circle(axis, dist_deg, n=20001):
    """Sky circle of angular radius dist_deg around axis (90 = great circle), as closed unit vectors.
    Samples are denser near the hole axis (+z and -z), where the image moves fastest."""
    a = np.asarray(axis, float) / np.linalg.norm(axis); h = [0, 0, 1.0] if abs(a[2]) < .9 else [1.0, 0, 0]
    e1 = np.cross(a, h); e1 /= np.linalg.norm(e1); e2 = np.cross(a, e1); d = np.radians(dist_deg)
    f = lambda t: np.cos(d) * a + np.sin(d) * (np.cos(t)[:, None] * e1 + np.sin(t)[:, None] * e2)
    t = np.linspace(0, 2 * np.pi, n); v = f(t); w = 1 / (np.hypot(v[:, 0], v[:, 1]) + 1e-3)
    c = np.r_[0, np.cumsum((w[1:] + w[:-1]) / 2)]
    return f(np.interp(np.linspace(0, c[-1], n), c, t))


def on_page(curves, bounds, pad=0.1):
    """Drop the far off-page part of closed curves (lens.finish densifies every mm it is given, and primary
    loops can run to R ~ 1e4). Keeps a small overshoot, so finish() still makes the exact cut at the frame.
    A closed curve that stays on the page comes back closed; the others start and end off the page."""
    x0, y0, x1, y1 = bounds; out = []
    for c in curves:
        ok = (c[:, 0] > x0 - pad) & (c[:, 0] < x1 + pad) & (c[:, 1] > y0 - pad) & (c[:, 1] < y1 + pad)
        if ok.all(): out.append(c); continue
        if not ok.any(): continue
        if np.allclose(c[0], c[-1]): c, ok = c[:-1], ok[:-1]
        k = int(np.argmin(ok)); c, ok = np.roll(c, -k, 0), np.roll(ok, -k)          # start off the page: no seam in view
        i = np.flatnonzero(np.diff(np.r_[0, ok.astype(int), 0]))
        out += [c[a:b] for a, b in zip(i[::2], i[1::2]) if b - a > 1]
    return out


def check():
    from scipy.integrate import solve_ivp
    from eventHorizon.physics.geodesics import lambda_objective, impact_parameter
    rep = {}
    # 1. orbit equation u'' = -u + 3u^2 integrated from the observer until u = 0 (independent of elliptic integrals)
    err = 0
    for ro in (6.0, 15.0, 30.0):
        S = Sky(ro)
        for th in np.r_[S.shadow + np.array([.004, .02, .1, .4]), 1.7, 2.5]:
            u0 = 1 / ro; du0 = np.sqrt(1 - 2 / ro) / (ro * np.tan(th))
            ev = lambda p, y: y[0]
            ev.terminal, ev.direction = True, -1
            sol = solve_ivp(lambda p, y: [y[1], -y[0] + 3 * y[0] ** 2], (0, 30), [u0, du0], events=ev, rtol=1e-11, atol=1e-13)
            err = max(err, abs(sol.t_events[0][0] - S.sweep(th)))
    rep["max |Phi - ODE| rad"] = err; assert err < 2e-4, err
    # 2. the repo's tested eq.13 objective vanishes on our rays: direct (n=0, Phi < pi) and ghost (n=1, pi < Phi < 2 pi)
    ob = lambda_objective(); res, db = 0, 0; ro = 15.0
    for P in (3.5, 3.6, 4.0, 5.0, 6.0, 8.0, 10.0):
        Phi = float(sweep_P(P, ro)); n = int(Phi > np.pi); g = Phi if n == 0 else 2 * np.pi - Phi
        al, inc = (np.pi, g - np.pi / 2) if g > np.pi / 2 else (0.0, np.pi / 2 - g)
        res = max(res, abs(ob(P, al, inc, ro, n, 1.0)))
        A = (al + np.pi) % (2 * np.pi) if n else al              # impact_parameter flips alpha for ghosts
        db = max(db, abs(float(impact_parameter(np.array([A]), ro, inc, n, 1.0, ob)[0]) - b_of_P(P)))
    rep["max eq.13 residual"] = res; rep["max |b - impact_parameter|"] = db; assert res < 1e-9 and db < 1e-3, (res, db)
    # 3. limits: weak field 4/b + 15 pi/(4 b^2); strong field (Darwin 1959)
    P = 2000.0; b = b_of_P(P); e = abs(deflection(P) / (4 / b + 15 * np.pi / 4 / b ** 2) - 1); assert e < 1e-4, e
    P = 3 + 1e-4; b = b_of_P(P); D = np.log(216 * (7 - 4 * np.sqrt(3)) * BC / (b - BC)) - np.pi
    rep["weak rel err"], rep["strong abs err"] = e, abs(deflection(P) - D); assert rep["strong abs err"] < 1e-3
    # 4. flat limit far from the hole (Phi -> pi - theta), monotonic map, shadow = 45 deg at ro = 6
    F = Sky(1e6); e = abs(F.sweep(1.0) - (np.pi - 1)); assert e < 1e-5, e
    assert (np.diff(Sky(15).Phi) < 0).all() and abs(np.degrees(shadow_angle(6)) - 45) < 1e-9
    # 5. round trip: an image maps back to the sky point it came from
    v = circle([.3, .9, .3], 40, 500); S = Sky(15)
    for k in (0, 1):
        th, ps = S.image(v, k); be = np.pi - S.sweep(th)
        w = np.column_stack([np.sin(be) * np.cos(ps), np.sin(be) * np.sin(ps), np.cos(be)]); assert abs(w - v).max() < 1e-6
    # 6. projection: with no gravity (theta = B) every sky circle is a true circle on the page
    v = circle([.3, .9, .3], 40, 400)
    for pr in (stereo, stereo_out):
        q = pr(np.arccos(v[:, 2]), np.arctan2(v[:, 1], v[:, 0])); A = np.column_stack([2 * q, np.ones(len(q))])
        c = np.linalg.lstsq(A, (q ** 2).sum(1), rcond=None)[0]; assert np.ptp(np.hypot(*(q - c[:2]).T)) < 1e-9
    return rep


if __name__ == "__main__":
    for k, v in check().items(): print(f"{k}: {v:.2e}")
    print("ro  shadow  B=180(order1)  ring   [deg]  stereographic radii / shadow radius: order1 inner, ring | order2 inner edge")
    for ro in (5, 6, 8, 10, 15, 20, 30, 55):
        S = Sky(ro); T = [S.shadow, S.view(2 * np.pi), S.ring, S.view(3 * np.pi)]; R = [np.tan(t / 2) for t in T]
        print(ro, *np.round(np.degrees(T[:3]), 2), "|", *np.round(np.array(R[1:]) / R[0], 4))
