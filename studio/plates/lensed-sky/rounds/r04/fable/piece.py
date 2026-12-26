"""Lensed sky, Direction B: the porthole.

Observer at RO, static, back turned to the hole. The page is a stereographic view centred on the direction
away from the hole (physics.stereo_out), so the shadow is everything OUTSIDE its edge circle: the blank
paper around the window is the black hole. Every stroke is the exact image (physics.Sky.image) of a full
circle of a globe grid that is uniform in degrees on the sky; every stroke is a closed curve.
"""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
from physics import *
from lens import BLACK, RED, BLUE

RO = 4.0                        # observer radius (M): shadow half-angle 66.7 deg, so the window is 113.3 deg
TILT, PAGE = 115, 200           # grid axis: tilt from the point behind the hole, direction on the page (deg)
RADIUS, CX, CY = 89.5, 105, 105  # window radius and centre, mm: 0.5 mm inside the frame on three sides
STEP = 10                       # black parallels every 10 deg; keep all of them 5 deg from TILT and 180 - TILT
SECOND = np.arange(30, 180, 30)  # second image: every third black parallel (uniform 30 deg subset)
TRACE = 120                     # the one parallel drawn blue in both images
GREAT = 6                       # great circles through the poles = 12 meridians, 30 deg apart


def piece():
    sky = Sky(RO); ax = axis(TILT, PAGE); box = frame(sky, RADIUS, CX, CY, stereo_out)
    lat = np.arange(STEP, 180, STEP); img = lambda v, k: stereo_out(*sky.image(v, k))
    assert min(abs(lat - TILT).min(), abs(lat - (180 - TILT)).min()) >= 2 and TRACE in SECOND
    first = [img(circle(ax, d), 0) for d in lat if d != TRACE] + [img(v, 0) for v in meridians(ax, GREAT)]
    second = [img(circle(ax, d), 1) for d in SECOND if d != TRACE]
    blue = [img(circle(ax, TRACE), 0), img(circle(ax, TRACE), 1)]
    layers = [("shadow", BLACK, [shadow_edge(sky, stereo_out)]), ("first image", BLACK, first),
              ("second image", RED, second), ("traced parallel", BLUE, blue)]
    return {"layers": [(l, c, on_page(q, box)) for l, c, q in layers], "bounds": box}
