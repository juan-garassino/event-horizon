"""LIGHT STANDS STILL, Direction B "The Bell" (fable line, round 1)."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
from physics import bell
from lens import BLACK, RED

# elevation (deg), mm per M, sheet height in M of time, flash offset from r = 2, ring tick (mm), axis x (mm), bowl every n-th tick
ELEV, KX, TH, EPS, TICK, AXIS, EVERY = 8, 50, 16.5, 0.045, 0.60, 74, 3


def piece():
    ce = np.cos(np.radians(ELEV)); kT = 180 / TH / ce
    g = bell(EPS, KX, kT, ELEV, T_from=-11, T_to=2.2 * TH, dT=TICK / kT / ce, every=EVERY, cx=AXIS)
    black = g["dome"] + g["bowl"] + g["cut"]
    red = [g["spike"][0] + [dx, 0] for dx in (-0.6, 0.0, 0.6)]      # r = 0 as one bar, three pen widths
    return {"layers": [("light aimed outward", BLACK, black), ("r = 0", RED, red)], "bounds": (0, 0, 267, 180)}
