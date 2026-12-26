"""BAUHAUS RADII, round 7: two discs, two arms. The shadow (3 sqrt 3) overlaps the last stable orbit (6). Light aimed inside
its rim falls into the hole (2); light aimed a hair outside it winds round it at 3 and leaves. Matter closes on 6. See NOTES.md."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.spatial import cKDTree
from lens import *
from forms import *
from eventHorizon.physics.fast_geodesics import flux_observed_vec

XM = 23.4; YM = XM * 180 / 267         # sheet, in M
MM = 267 / XM                          # millimetres per M
DISC = np.array([5.196152 + 0.20, 9.41])   # the shadow, whole
SEP = 10.6                             # hole to shadow centre: the shadow covers the edge of the 6M circle
HOLE = DISC + [SEP, 0]
R_H, R_PH, R_ISCO = 2.0, 3.0, 6.0
P_HOLE, P_IN, P_DISC = 0.485 / MM, 0.70 / MM, 1.07 / MM  # ring pitch: the hole; its true size inside the shadow; the shadow
N_RAYS = 28                            # captured rays
RING = 0.10 / MM                       # half the distance between the two passes of the 3M circle
ESCAPE = (193.5, 189.2, 184.9)         # bearings at which the escaping rays cross 6M on their way out
LAND = 0.70 / MM                       # a circular orbit turns into the outer edge curve over this last distance
R_OUT = 11.0                           # radius at which the eccentric orbit goes behind the shadow
WIDE, TIGHT = 1.00 / MM, 0.56 / MM     # spacing of the circular orbits: at 6M, and at the flux peak (9.55M)


def polar(r, deg): a = np.radians(deg); return HOLE + np.column_stack([r * np.cos(a), r * np.sin(a)])
def rings(c, rs):
    a = np.linspace(0, 2 * np.pi, 721)          # each ring starts at another bearing, so the pen marks form no seam
    return [c + r * np.column_stack([np.cos(a + 2.4 * k), np.sin(a + 2.4 * k)]) for k, r in enumerate(rs)]


def outside_disc(p, at_end):
    """Cut a polyline exactly on the shadow's rim; keep the part from the rim on (or up to it)."""
    if at_end: p = p[::-1]
    d = np.hypot(*(p - DISC).T) - BC; i = np.flatnonzero(d <= 0)
    if len(i):
        i = i[-1]; f = d[i] / (d[i] - d[i + 1]); p = np.vstack([p[i] + f * (p[i + 1] - p[i]), p[i + 1:]])
    return p[::-1] if at_end else p


def captured(b):
    """Null geodesic from far left, impact parameter b < 3 sqrt 3, from the shadow's rim to the horizon."""
    hit = lambda t, y: y[0] - 1 / R_H
    hit.terminal = True
    s = solve_ivp(lambda t, y: [y[1], 3 * y[0] ** 2 - y[0]], (0, 25), [0, 1 / b], rtol=1e-11, atol=1e-13, dense_output=True, events=hit)
    t = np.r_[np.geomspace(b / 40, 0.5, 700), np.linspace(0.5, s.t[-1], 1200)[1:]] if s.t[-1] > 0.5 else np.geomspace(b / 40, s.t[-1], 1500)
    return outside_disc(polar(1 / s.sol(t)[0], 180 - np.degrees(t)), False)


def land(h):
    """h = distance to a curve that a line runs into at a very flat angle. Over the last LAND it closes sooner (by less than
    0.2 mm), so the two inks meet at one place and do not run side by side as a sliver."""
    return h - 0.5 * np.maximum(LAND - h, 0) ** 2 / LAND


def escaping(bearing):
    """Null geodesic aimed just outside 3 sqrt 3: it is turned by about 580 degrees and leaves across 6M at `bearing`. On the way in it lies
    within a hundredth of a millimetre of the critical ray, so only the way out is drawn, from the 3M circle to the shadow."""
    def leave(e):
        far = lambda t, y: y[0] - 1 / 13
        far.terminal = True
        return solve_ivp(lambda t, y: [y[1], 3 * y[0] ** 2 - y[0]], (0, 30), [1 / (3 + e), 0], rtol=1e-11, atol=1e-14, dense_output=True, events=far)
    def total(e):                                  # angle from infinity to 6M outbound = (closest to infinity) + (closest to 6M)
        s = leave(e); a6 = brentq(lambda t: s.sol(t)[0] - 1 / 6, 0, s.t[-1]); b = np.sqrt((3 + e) ** 3 / (1 + e))
        inf = lambda t, y: y[0]
        inf.terminal = True
        a_inf = solve_ivp(lambda t, y: [y[1], 3 * y[0] ** 2 - y[0]], (0, 40), [1 / (3 + e), 0], rtol=1e-11, atol=1e-14, events=inf).t[-1]
        return a_inf + a6, a_inf, b
    want = np.radians(180 - bearing + 720)
    e = np.exp(brentq(lambda q: total(np.exp(q))[0] - want, np.log(1e-7), np.log(0.5)))
    s = leave(e); t = np.linspace(0, s.t[-1], 4000); r = 1 / s.sol(t)[0]; h = land(r - R_PH - RING); go = h > 0; r = R_PH + RING + h
    return outside_disc(polar(r[go], 180 - np.degrees(total(e)[1] + t[go])), True), total(e)[2]


def branch(rays):
    """The escaping rays share one line (the outermost) until the next one is a pen's width away; each then leaves it for good."""
    out = rays[:1]
    for q in rays[1:]:
        d, i = cKDTree(rays[0]).query(q); lo, hi = 0.2 / MM, 0.6 / MM; near = np.flatnonzero(d < lo)[-1]
        w = np.clip((hi - d) / (hi - lo), 0, 1)[:, None] ** 2; out.append((q + w * (rays[0][i] - q))[near:])
    return out


def r_crit(t): return 1 / (-1 / 6 + 0.5 * np.tanh((t + 2 * np.arctanh(1 / np.sqrt(3))) / 2) ** 2)


def orbit(ra, sweep):
    """Timelike geodesic with closest approach exactly 6M and farthest point ra: r after `sweep` radians."""
    u1 = 1 / ra; k = 1 / 6 - u1                    # u = 1/6 - w^2 takes the turning point out of the equation
    s = solve_ivp(lambda t, w: [np.sqrt(np.maximum((k - w[0] ** 2) * (k + w[0] ** 2), 0) / 2)], (0, sweep[-1]), [0], rtol=1e-10, atol=1e-13, t_eval=sweep)
    return 1 / (1 / 6 - s.y[0] ** 2)


def orbits():
    """Radii of circular orbits, closer together where the disk shines more (Novikov-Thorne flux, zero at 6M)."""
    g = np.linspace(6.0005, 14, 8000); f = np.nan_to_num(flux_observed_vec(g, 1.0, np.ones_like(g))); f = f / f.max()
    dens = 1 / WIDE + (1 / TIGHT - 1 / WIDE) * f; c = np.r_[0, np.cumsum((dens[1:] + dens[:-1]) / 2 * np.diff(g))]
    return np.interp(np.arange(1, c[-1]), c, g)


def piece():
    # light: every ray aimed inside 3 sqrt 3 ends in the hole; the last one, at 3 sqrt 3, never leaves r = 3
    s = np.linspace(0, 1, N_RAYS + 1)[:-1]
    blue = [np.array([DISC + [BC, 0], HOLE - [R_H, 0]])] + [captured(b) for b in BC * (1 - (1 - s) ** 1.3)[1:]]
    t = np.r_[np.geomspace(0.1, 0.5, 500), np.linspace(0.5, 12, 6000)[1:]]; h = land(r_crit(t) - R_PH - RING); on = h > 0
    blue.append(outside_disc(polar(R_PH + RING + h, 180 - np.degrees(t))[on], False))
    blue += rings(HOLE, [R_PH - RING, R_PH + RING]) + branch([escaping(x)[0] for x in ESCAPE])
    blue = [q[::-1] if k % 2 else q for k, q in enumerate(blue)]
    # matter: one eccentric orbit whose closest approach is 6M, on the shadow's upper rim, and inside it
    # the circular orbits from 6M outwards. Each circle leaves the eccentric orbit and goes behind the shadow,
    # so the whole arm passes behind the light and closes behind the shadow.
    tip = 180 - np.degrees(np.arccos((R_ISCO ** 2 + SEP ** 2 - BC ** 2) / (2 * R_ISCO * SEP)))
    sw = np.radians(np.linspace(0, tip + 180, 4000)); ref = np.searchsorted(sw, np.radians(tip + 154))
    ra = brentq(lambda ra: orbit(ra, sw[:ref + 1])[-1] - R_OUT, 7, 60)
    R = orbit(ra, sw); red = [outside_disc(polar(R, tip - np.degrees(sw))[1:], True)]
    slope = np.sqrt(1 + (np.gradient(R, sw) / R) ** 2)
    for k, r in enumerate(np.r_[R_ISCO, orbits()]):
        a0 = np.interp(r, R, sw); a = np.linspace(a0, sw[-1], 3000); edge = np.interp(a, sw, R); g = np.interp(a, sw, slope)
        if np.hypot(*(polar(r, tip - np.degrees(a[:1])) - DISC)[0]) < BC and k: break
        h = land((edge - r) / g)
        on = h >= 0 if k else a > a0; q = polar(edge - h * g if k else np.full(len(a), r), tip - np.degrees(a))[on]
        q = outside_disc(q, True); red.append(q if k % 2 else q[::-1])
    n, i, m = round(R_H / P_HOLE), round(R_H / P_IN), round((BC - R_H) / P_DISC)
    shadow = np.r_[R_H * np.arange(1, i + 1) / i, R_H + (BC - R_H) * np.arange(1, m + 1) / m]
    black = rings(HOLE, R_H * np.arange(1, n + 1) / n) + rings(DISC, shadow)
    return {"layers": [("light", BLUE, blue), ("matter", RED, red), ("geometry", BLACK, black)], "bounds": (0, 0, XM, YM)}
