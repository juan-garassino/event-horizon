"""Lensed sky, r06 fable: "Nothing skipped". The far porthole.

Observer static at RO = 16 M with the back to the hole; the page is the brief's stereo_out view, centred on the
direction straight away from the hole (no camera turn: shadow edge, Einstein ring gap and window are concentric).
The sky is one globe grid, uniform in degrees: parallels every 15 deg about one axis, plus 6 great circles through
its poles. From this far out the band between the Einstein ring and the shadow edge takes up half the window, so
the second sky is drawn COMPLETE: every one of the 11 parallels appears in it, no subset. Every stroke is the exact
image (physics.Sky.image) of a full sky circle and every stroke is a closed curve; nothing is masked or lifted.
"""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
from physics import *
from lens import BLACK, RED, BLUE

RO = 16.0                          # observer radius (M): shadow half-angle 17.7 deg, so the window is 162.3 deg
TILT, PAGE = 52.0, 205.0           # grid axis: angle from the point behind the hole, and its page direction (deg)
RADIUS, CX, CY = 89.5, 105.0, 105.0    # window (shadow edge) on the sheet, mm: 0.5 mm inside the frame on three sides
LAT = np.arange(15, 180, 15)       # parallels, every 15 deg on the sky, drawn in BOTH images
GREAT = 6                          # great circles through the poles (12 meridians, 30 deg apart), first image only
TRACE = 45                         # the parallel drawn blue in both images: the largest one that does not go round the hole


def piece():
    sky = Sky(RO); ax = axis(TILT, PAGE); box = frame(sky, RADIUS, CX, CY, stereo_out)
    assert min(abs(LAT - TILT).min(), abs(LAT - (180 - TILT)).min()) >= 2 and TRACE in LAT
    img = lambda v, k: stereo_out(*sky.image(v, k))
    par = lambda d, k: img(circle(ax, d), k)
    first = [par(d, 0) for d in LAT if d != TRACE] + [img(v, 0) for v in meridians(ax, GREAT)]
    second = [par(d, 1) for d in LAT if d != TRACE]
    blue = [par(TRACE, 0), par(TRACE, 1)]
    layers = [("shadow edge", BLACK, [shadow_edge(sky, stereo_out)]), ("first sky", BLACK, first),
              ("second sky", RED, second), ("one line, both skies", BLUE, blue)]
    return {"layers": [(l, c, on_page(q, box)) for l, c, q in layers], "bounds": box}
