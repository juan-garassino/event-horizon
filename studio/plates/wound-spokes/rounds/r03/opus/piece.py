"""Wound Spokes, r03 opus: many equal spokes, a short wait. Straight rays at the frame, one dark iris at the hole."""
import importlib.util
from pathlib import Path

import numpy as np
from lens import BLACK, RED

DATA = next(p for p in Path(__file__).resolve().parents if p.name == "wound-spokes") / "data" / "physics.py"
_s = importlib.util.spec_from_file_location("wound_physics", DATA)
ph = importlib.util.module_from_spec(_s); _s.loader.exec_module(ph)


# The module's gas drifts in at 0.02 (6/r)^4 and joins free fall at 6M with the right speed but a broken slope: the log slope
# of dr/dt jumps from -4 to +1/2, so every arm bends abruptly there (the kinks two critics saw). Same drift, same free fall,
# same 0.02 at 6M and the same (6/r)^4 beyond about 10M; only the join is made smooth. Tested in drafts/check_join.py.
WIDTH = 0.3


def drift(r):
    """Inward speed -dr/dt outside 6M."""
    x = np.asarray(r, float) / 6 - 1
    return ph.DRIFT * (1 + x) ** -ph.POW * (1 + (ph.POW + 0.5) * x * np.exp(-x / WIDTH))


def _join():
    r = np.geomspace(6, 200, 60001); f = 1 / drift(r); g = r ** -1.5 * f
    c = lambda y: np.r_[0, np.cumsum((y[1:] + y[:-1]) / 2 * np.diff(r))]
    R = np.r_[2 + np.exp(ph._z), r[1:]]                             # inside 6M: the module's own free-fall table, untouched
    A, B = np.r_[ph._A, c(f)[1:]], np.r_[ph._B, c(g)[1:]]           # time and azimuth from r down to 6M
    from scipy.interpolate import CubicSpline
    z = np.log(R - 2); a, b = CubicSpline(z, A), CubicSpline(z, B)
    clock = lambda q: (lambda t: (a(t), b(t)))(np.log(np.asarray(q, float) - 2))
    return clock, lambda q, t: 2 + np.exp(np.interp(clock(q)[0] + t, A, z))


ph._clock, ph.start_radius = _join()


def window(width, ex, ey):
    """Page rectangle in M; the hole sits at fractions (ex, ey) from the left and the bottom."""
    h = width * 180 / 267
    return (-ex * width, -ey * h, (1 - ex) * width, (1 - ey) * h)


def radii(r_in, r_out=150, n=1200):
    """One list for every arm: even in log r outside 6M, even in log(r - 2) inside, where the gas freezes."""
    return np.r_[np.geomspace(r_out, 6, n), 2 + np.geomspace(4, r_in - 2, n)[1:]]


def piece(incl=66, arms=42, T=44, width=31, ex=0.60, ey=0.40, red=range(22, 26), phase=0.125, r_in=2.1):
    """`arms` equal spokes, one time T for all. The neighbouring spokes in `red` (one painted wedge) are drawn with the second pen."""
    r = radii(r_in)
    A = [ph.arm(0, 2 * np.pi * (k + phase) / arms, T, np.radians(incl), r) for k in range(arms)]
    reds = np.atleast_1d(red)
    return {"layers": [("spokes", BLACK, [a for k, a in enumerate(A) if k not in reds]), ("one wedge", RED, [A[k] for k in reds])],
            "bounds": window(width, ex, ey)}
