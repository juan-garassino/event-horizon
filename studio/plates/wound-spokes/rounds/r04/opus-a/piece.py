"""Wound Spokes, r04 opus-a: the same spokes seen twice, round a horizon with a body.

BLACK  equal straight spokes painted on the orbiting gas, seen T later, page frame to horizon; and the horizon
       itself (r = 2, the hemisphere above the disk) as circles of latitude, each closed.
BLUE   the same spokes where the gas comes towards us fast enough that its light arrives blueshifted (1+z < 1).
RED    one of the spokes; and the second image of the disk, by the light that went under the hole and round it."""
import importlib.util
from pathlib import Path

import numpy as np
from lens import BLACK, RED, BLUE

DATA = next(p for p in Path(__file__).resolve().parents if p.name == "wound-spokes") / "data" / "physics.py"
_s = importlib.util.spec_from_file_location("wound_physics", DATA)
ph = importlib.util.module_from_spec(_s); _s.loader.exec_module(ph)

# Smooth join of slow drift and free fall at 6M: r03/opus, unchanged (tested there in drafts/check_join.py).
WIDTH = 0.3


def drift(r):
    """Inward speed -dr/dt outside 6M."""
    x = np.asarray(r, float) / 6 - 1
    return ph.DRIFT * (1 + x) ** -ph.POW * (1 + (ph.POW + 0.5) * x * np.exp(-x / WIDTH))


def _join():
    from scipy.interpolate import CubicSpline
    r = np.geomspace(6, 200, 60001); f = 1 / drift(r); g = r ** -1.5 * f
    c = lambda y: np.r_[0, np.cumsum((y[1:] + y[:-1]) / 2 * np.diff(r))]
    R = np.r_[2 + np.exp(ph._z), r[1:]]
    A, B = np.r_[ph._A, c(f)[1:]], np.r_[ph._B, c(g)[1:]]
    z = np.log(R - 2); a, b = CubicSpline(z, A), CubicSpline(z, B)
    clock = lambda q: (lambda t: (a(t), b(t)))(np.log(np.asarray(q, float) - 2))
    return clock, lambda q, t: 2 + np.exp(np.interp(clock(q)[0] + t, A, z))


ph._clock, ph.start_radius = _join()
_near = ph.wound


def _wound(r, t):
    """Beyond 40M the drift moves gas by under 0.005M in 400M of time: bare orbits there (the clock table loses digits far out)."""
    r = np.asarray(r, float); q = np.minimum(r, 60)
    return np.where(r > 40, t * r ** -1.5, _near(q, t))


ph.wound = _wound


def window(width, ex, ey):
    """Page rectangle in M; the hole sits at fractions (ex, ey) from the left and the bottom."""
    h = width * 180 / 267
    return (-ex * width, -ey * h, (1 - ex) * width, (1 - ey) * h)


def radii(r_in, r_out, n=1500):
    """One list for every arm: even in log r outside 6M, even in log(r - 2) inside, where the gas freezes."""
    return np.r_[np.geomspace(r_out, 6, n), 2 + np.geomspace(4, r_in - 2, n)[1:]]


def horizon_latitudes(incl, count):
    """The surface r = 2 above the disk plane, through the same lens: circles of equal steps in latitude, each closed.
    A point of the sphere at angle g from the line of sight is seen at b(g, r = 2), in the direction it has on the sky."""
    az = np.linspace(0, 2 * np.pi, 721); out = []
    rays = ph.rays; ph.sky(0, np.zeros(1), np.full(1, 9.0), incl)            # loads the b(gamma, r) table
    for lat in np.linspace(0, np.pi / 2, count + 1)[1:-1]:                   # latitude 0 is the disk plane itself, where the arms end
        x, y, z = np.cos(lat) * np.sin(az), np.cos(lat) * np.cos(az), np.full_like(az, np.sin(lat))   # y towards the camera
        g = np.arccos(np.clip(y * np.sin(incl) + z * np.cos(incl), -1, 1)); up = z * np.sin(incl) - y * np.cos(incl)
        b = rays._spl.ev(np.maximum(g, 0.02), np.log(2.0)) * np.minimum(g / 0.02, 1); d = np.hypot(x, up) + 1e-12
        out.append(np.column_stack([b * x / d, b * up / d]))
    return out


def shift(phi, r, incl):
    """1+z of the direct light: orbiting gas outside 6M (with its slow drift inside the free-fall law's own w), free fall inside.
    1+z = u^t + b sin(incl) sin(alpha) u^phi - k_r u^r, the photon having unit energy at the camera."""
    a = ph.rays.sky_angle(phi, incl); b = ph.rays.b(0, a, r, incl); f = 1 - 2 / r
    w = np.sqrt(2) * ph.DRIFT; q = np.minimum(r, 6)
    ur = np.where(r < 6, -np.sqrt(w * w + (6 / q - 1) ** 3 / 9), 0)
    ut = np.where(r < 6, np.sqrt(8 / 9 + w * w) / f, 1 / np.sqrt(np.maximum(1 - 3 / r, 1e-9)))
    up = np.where(r < 6, ph.L0 / r ** 2, ut * r ** -1.5)
    g = ph.gamma(phi, incl); top = np.where(r > 3, r / np.sqrt(f), ph.rays.BC)
    dips = (r > 3) & (g > ph.rays._sweep(top * (1 - 1e-13), 1 / r))
    kr = np.where(dips, -1, 1) * np.sqrt(np.maximum(1 - b * b * f / r ** 2, 0)) / f
    return ut + b * np.sin(incl) * np.sin(a) * up - kr * ur


def pens(xy, blue):
    """One arm handed from pen to pen: consecutive pieces share their end point, so the line itself never breaks."""
    cut = np.r_[0, np.flatnonzero(np.diff(blue.astype(int))) + 1, len(xy) - 1]
    return [(bool(blue[i]), xy[i:j + 1]) for i, j in zip(cut[:-1], cut[1:]) if j > i]


def second_image(incl, circles):
    """The disk by the light that went under the hole and round it (order 1): circles of gas, each one closed line.
    The gas is taken as thin, so they show through the spokes. Order 1 squeezes the whole disk, from the horizon to
    hundreds of M, into one crescent: a sliver above, wide below. Spokes cannot be drawn in the sliver, circles can."""
    a = np.linspace(0, 2 * np.pi, 1441)
    return [ph.sky(1, a, np.full_like(a, q), incl) for q in circles]


def piece(incl=62, arms=56, T=67, width=32, ex=0.42, ey=0.42, red=37, phase=0.125, r_in=2.1, rings=19, circles=(6,)):
    inc = np.radians(incl); phi0 = 2 * np.pi * (np.arange(arms) + phase) / arms
    r = radii(r_in, 150); black, blue = [], []
    for k, p in enumerate(phi0):
        phi = ph.azimuth_seen(0, p, T, inc, r); xy = ph.sky(0, phi, r, inc)
        if k == red: one = [xy]; continue
        for b, q in pens(xy, shift(phi, r, inc) < 1): (blue if b else black).append(q)
    return {"layers": [("blueshifted", BLUE, blue), ("spokes", BLACK, black), ("horizon", BLACK, horizon_latitudes(inc, rings)),
                       ("one spoke and the second image", RED, one + second_image(inc, circles))],
            "bounds": window(width, ex, ey)}
