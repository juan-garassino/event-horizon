"""Wound Spokes, direction A: the storm. Straight spokes sheared by orbit, seen from 60 degrees through bent, late light."""
import importlib.util
from pathlib import Path

import numpy as np
from lens import BLACK, RED

DATA = next(p for p in Path(__file__).resolve().parents if p.name == "wound-spokes") / "data" / "physics.py"
_s = importlib.util.spec_from_file_location("wound_physics", DATA)
ph = importlib.util.module_from_spec(_s); _s.loader.exec_module(ph)


def window(width, ex, ey):
    """Page rectangle in M; the hole sits at fractions (ex, ey) from the left and the bottom."""
    h = width * 180 / 267
    return (-ex * width, -ey * h, (1 - ex) * width, (1 - ey) * h)


def piece(incl=60, arms=16, T=170, width=56, ex=0.32, ey=0.40, red=4, turn=0.625, r_in=2.1):
    r = ph.radii(160, r_in)                       # from beyond the frame down to 2.1M, under half a millimetre from the horizon's image
    A = [ph.arm(0, 2 * np.pi * (k + turn) / arms, T, np.radians(incl), r) for k in range(arms)]
    return {"layers": [("arms", BLACK, [a for k, a in enumerate(A) if k != red]), ("one spoke", RED, [A[red]])],
            "bounds": window(width, ex, ey)}
