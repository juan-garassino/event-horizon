"""Wound Spokes, r02 opus: the unpainted third. Spokes 24 degrees apart on two thirds of the wheel; the bare third is wound up with them."""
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


def piece(incl=60, wheel=15, bare=4, T=150, width=57, ex=0.44, ey=0.40, turn=4.8, r_in=2.1):
    """A wheel of `wheel` equal spoke places, `bare` neighbours left unpainted. Spoke 0, one edge of the bare sector, is red."""
    r = ph.radii(300, r_in)                       # far beyond the frame, down to just outside the horizon's image
    A = [ph.arm(0, 2 * np.pi * (k + turn) / wheel, T, np.radians(incl), r) for k in range(wheel - bare)]
    return {"layers": [("arms", BLACK, A[1:]), ("edge spoke", RED, A[:1])], "bounds": window(width, ex, ey)}
