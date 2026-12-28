"""The Fall, round 3 (opus): the faller's circle of sight, carried along the fall, is a tube.

Round the tube: the view angle psi, one degree per degree, the whole circle (-180..180). 0 = the hole's centre.
Along the tube: log r, SCALE tube radii per e-fold. The tube is an opaque solid seen in plain perspective: its far side is
hidden by its near side, and nothing else hides anything. The dark is the part of the wall no star reaches: bare paper.
Black: first images of stars at equal STEPs of true sky angle. Red: second images of the stars at sigma = 180 (the lip) and 20.
"""
import sys
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
from physics import Fall
from lens import BLACK, RED

PW, PH = 267.0, 180.0
VIEW = dict(step=2.5, roll=-20.5, scale=0.30, dist=4.0, yaw=-31.0, focal=412.0, tilt=-23.0, r_at=4.2, at=(180.0, 70.0))
RED_SIGMA = (180.0, 20.0)
RADII = np.geomspace(3000, 0.04, 300)


def camera(v):
    """Returns f(psi, log r) -> page mm and visibility. The eye stands `dist` tube radii from the axis, opposite r_at, turned `yaw` down the fall."""
    y, t = np.radians(v["yaw"]), np.radians(v["tilt"])
    look, right, up = np.array([np.sin(y), 0, -np.cos(y)]), np.array([np.cos(y), 0, np.sin(y)]), np.array([0, 1.0, 0])
    eye = np.array([0, 0, v["dist"]]); q0 = -eye; centre = v["focal"] * (q0 @ right) / (q0 @ look)
    turn = np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]])

    def project(psi, lr):
        a = psi + np.radians(v["roll"]); normal = np.column_stack([0 * a, np.sin(a), np.cos(a)])
        q = normal + np.column_stack([v["scale"] * (np.log(v["r_at"]) - lr), 0 * a, 0 * a]) - eye
        depth = q @ look
        flat = v["focal"] * np.column_stack([q @ right, q @ up]) / np.maximum(depth, 0.05)[:, None] - [centre, 0]
        p = flat @ turn.T + v["at"]
        face = -(q * normal).sum(1) / np.linalg.norm(q, axis=1)                                    # nearer half of a convex solid
        return p, (face > 0) & (depth > 0.05) & (p >= 0).all(1) & (p[:, 0] <= PW) & (p[:, 1] <= PH)
    return project


def build(track, v):
    """track(sigma_deg, order) -> psi on RADII. Every line is cut by the frame or by the turning edge of the tube, nothing else."""
    see, lr = camera(v), np.log(RADII); fine = np.linspace(lr[0], lr[-1], 9000)

    def line(sigma, order, side):
        p, ok = see(side * CubicSpline(lr[::-1], track(sigma, order)[::-1])(fine), fine)
        i = np.flatnonzero(np.diff(np.r_[0, ok.astype(int), 0]))
        return [q for q in (p[a:b] for a, b in zip(i[::2], i[1::2])) if len(q) > 5]

    stars = np.arange(0, 180 + 1e-9, v["step"])
    black = [q for s in stars[::-1] for q in line(s, 0, 1)] + [q for s in stars for q in line(s, 0, -1)]
    red = [q for side, sig in ((1, RED_SIGMA[::-1]), (-1, RED_SIGMA)) for s in sig for q in line(s, 1, side)]
    weave = lambda qs: [q[::-1] if i % 2 else q for i, q in enumerate(qs)]
    return {"layers": [("first images", BLACK, weave(black)), ("second images", RED, weave(red))], "bounds": (0, 0, PW, PH)}


def piece():
    F = Fall(RADII)
    return build(lambda sigma, order: F.track(np.radians(sigma), order), VIEW)
