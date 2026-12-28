"""Wound Spokes, round 1, line fable: Direction B, the breaking wave (80 degrees, close)."""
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


def arms_xy(incl=80, arms=14, T=60, phase=0.0):
    r = ph.radii(160)                                   # 160M in to 2.05M: the frame and the horizon do all the cutting
    return [ph.arm(0, phase + 2 * np.pi * k / arms, T, np.radians(incl), r) for k in range(arms)]


def piece(incl=80, arms=14, T=60, width=32, ex=0.67, ey=0.35, red=4, phase=5 * 2 * np.pi / 84):
    A = arms_xy(incl, arms, T, phase)
    return {"layers": [("arms", BLACK, [a for k, a in enumerate(A) if k != red]), ("one spoke", RED, [A[red]])],
            "bounds": window(width, ex, ey)}
