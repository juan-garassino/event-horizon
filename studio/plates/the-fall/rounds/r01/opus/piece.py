"""The Fall, direction B, round 1 (opus): the dark opens inside the sky, in true areas.

x = log r, from R0 (left frame) to R1 (right frame).
y = signed solid angle: AXIS +/- UNIT * (1 - cos psi) mm, psi = angle from the hole's direction on the faller's sky.
    Equal heights are equal areas of the faller's sky on either side of the fall axis. The top frame is exactly
    sideways (psi = 90 deg); the bottom frame crops the other side of the same sky at 1 - cos psi = LOW.
Black: first images of N equal-area rings of the true sky, cos sigma = 1 - 2k/N. Red: second images of two rings.
"""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
from physics import Fall
from lens import BLACK, RED

R0, R1, N, LOW = 30.0, 0.5, 49, 0.30
RED_SKY = (1.0, 7 / N)                    # share of the whole sky inside each red ring: the black rings k = N and k = 7
PW, PH = 267.0, 180.0
UNIT = PH / (1 + LOW); AXIS = LOW * UNIT


def piece():
    r = np.geomspace(R0, R1, 400); F = Fall(r)
    x = PW * np.log(R0 / r) / np.log(R0 / R1)

    def ring(share, order):                # one ring of sky, seen above and below the fall axis
        h = UNIT * (1 - np.cos(F.track(np.arccos(1 - 2 * share), order)))
        return np.column_stack([x, AXIS + h]), np.column_stack([x, AXIS - h])

    def on_sheet(q):
        return ((q[:, 1] >= 0) & (q[:, 1] <= PH)).any()

    black = [ring(k / N, 0) for k in range(N)]; red = [ring(s, 1) for s in RED_SKY]
    order = lambda up, down: [q[::-1] if i % 2 else q for i, q in enumerate(q for q in up + down if on_sheet(q))]
    return {"layers": [("first images", BLACK, order([a for a, _ in black][::-1], [b for _, b in black])),
                       ("second images", RED, order([a for a, _ in red][::-1], [b for _, b in red]))],
            "bounds": (0, 0, PW, PH)}
