"""BAUHAUS RADII, round 6: two discs, two arms. The shadow (3 sqrt 3) overlaps the last stable orbit (6);
light leaves its rim over the top and falls to the hole (2) past 3; matter leaves it underneath and closes on 6. See NOTES.md."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from lens import *
from forms import *
from eventHorizon.physics.fast_geodesics import flux_observed_vec

XM = 22.75; YM = XM * 180 / 267         # sheet, in M
MM = 267 / XM                          # millimetres per M
DISC = np.array([5.196152 + 0.02, 9.2])   # the shadow, whole
SEP = 10.6                             # hole to shadow centre: the shadow covers the edge of the 6M circle
HOLE = DISC + [SEP, 0]
R_H, R_PH, R_ISCO = 2.0, 3.0, 6.0
P_HOLE, P_DISC = 0.50 / MM, 0.72 / MM  # ring pitch: the hole is the darkest form
N_RAYS = 28                            # captured rays
R_OUT = 11.5                           # radius at which the eccentric orbit goes behind the shadow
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
    blue = [captured(b) for b in BC * (1 - (1 - s) ** 1.3)[1:]]
    end = 2 * np.pi + brentq(lambda x: r_crit(x) - r_crit(x + 2 * np.pi) - 0.05 / MM, 2, 9)   # wound onto itself
    t = np.r_[np.geomspace(0.1, 0.5, 500), np.linspace(0.5, end, 3000)[1:]]
    blue.append(outside_disc(polar(r_crit(t), 180 - np.degrees(t)), False))
    blue = [q[::-1] if k % 2 else q for k, q in enumerate(blue)]
    # matter: one eccentric orbit whose closest approach is 6M, where the last ray of light crosses 6M, and inside it
    # the circular orbits from 6M outwards. Each circle starts on the eccentric orbit and goes behind the shadow.
    tip = 180 - np.degrees(brentq(lambda x: r_crit(x) - R_ISCO, 0.5, 1.5))
    sw = np.radians(np.linspace(0, tip + 180, 4000)); ref = np.searchsorted(sw, np.radians(tip + 180 - 26))
    ra = brentq(lambda ra: orbit(ra, sw[:ref + 1])[-1] - R_OUT, 7, 60)
    R = orbit(ra, sw); red = [outside_disc(polar(R, tip - np.degrees(sw)), True)]
    for k, r in enumerate(np.r_[R_ISCO, orbits()]):
        a0 = np.interp(r, R, sw); a = np.linspace(a0, sw[-1], 1500)
        if np.hypot(*(polar(r, tip - np.degrees(a[:1])) - DISC)[0]) < BC: break
        q = outside_disc(polar(np.full(len(a), r), tip - np.degrees(a)), True); red.append(q if k % 2 else q[::-1])
    n, m = round(R_H / P_HOLE), round(BC / P_DISC); gap = round(R_H / BC * m)
    black = rings(HOLE, R_H * np.arange(1, n + 1) / n) + rings(DISC, [BC * j / m for j in range(1, m + 1) if j != gap])
    return {"layers": [("light", BLUE, blue), ("matter", RED, red), ("geometry", BLACK, black)], "bounds": (0, 0, XM, YM)}
