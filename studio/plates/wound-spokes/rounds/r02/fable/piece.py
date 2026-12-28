"""Wound Spokes, round 2, line fable: the breaking wave, seen from 74 degrees, with the frozen tails as the waterline."""
import importlib.util
from pathlib import Path
import numpy as np
from lens import BLACK, RED

DATA = next(p for p in Path(__file__).resolve().parents if p.name == "wound-spokes") / "data" / "physics.py"
spec = importlib.util.spec_from_file_location("wound_physics", DATA)   # by path: other plates also have a "physics"
ph = importlib.util.module_from_spec(spec); spec.loader.exec_module(ph)


def window(width, ex, ey):
    """Page window in M (ratio 267:180); the origin sits at fractions ex, ey from the left and the bottom."""
    h = width * 180 / 267
    return (-ex * width, -ey * h, (1 - ex) * width, (1 - ey) * h)


def radii(r_in):
    """160M in to r_in. Even in log r outside 6M, then even in log(r - 2): the frozen tail turns by equal angles
    for equal steps of log(r - 2), so this is the true curve sampled finely where it bends, not a smoothing."""
    return np.r_[np.geomspace(160, 6, 6000), 2 + np.geomspace(4, r_in - 2, 5000)[1:]]


def arms_xy(incl, arms, T, phase, r_in):
    r = radii(r_in)                                     # one radius list for every arm: frame and horizon do all the cutting
    return [ph.arm(0, 2 * np.pi * (k + phase) / arms, T, np.radians(incl), r) for k in range(arms)]


def piece(incl=74, arms=13, T=80, width=29, ex=0.62, ey=0.34, red=4, phase=0.3, r_in=2.025):
    A = arms_xy(incl, arms, T, phase, r_in)
    return {"layers": [("arms", BLACK, [a for k, a in enumerate(A) if k != red]), ("one spoke", RED, [A[red]])],
            "bounds": window(width, ex, ey)}
