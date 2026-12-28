"""The Fall, round 1, line fable. Direction A, "The Drop".

The whole circle of sight of an observer falling from rest at infinity, in the faller's own time.
x: signed view angle psi, linear, -100 .. +180 deg over 267 mm (hole direction at 95.4 mm).
y: proper time left, linear, top = 10M, bottom = 0.5M.
One whole line per star, frame to frame. Black = first image, red = second image (far side).
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "data"))
from physics import Fall, tau, r_of_tau          # noqa: E402
from lens import BLACK, RED                      # noqa: E402

W, H = 267.0, 180.0
A0, A1 = -98.5, 180.0                  # view-angle window, degrees
R0, R_END = 10.0, 0.6                  # first and last radius (top and bottom frame)
STEP = 10.0                            # one uniform law: equal steps of true sky angle
PHASE = 0.0                            # first star at sigma = PHASE
RED_SIGMAS = (180.0, 45.0)             # stars whose second image is drawn
N = 400
CACHE = HERE / "tracks.npz"


def _tracks(keys, r0=R0, r_end=R_END, n=N):
    """psi(deg) at every radius for each (sigma_deg, order); cached beside the piece."""
    tag = f"{r0}_{r_end}_{n}"
    have = {}
    if CACHE.exists():
        z = np.load(CACHE)
        have = {k: z[k] for k in z.files if k.startswith(tag)}
    name = lambda s, o: f"{tag}|{s:.3f}|{o}"
    if any(name(s, o) not in have for s, o in keys):
        F = Fall(r_of_tau(np.linspace(tau(r0), tau(r_end), n)))
        for s, o in keys:
            have[name(s, o)] = np.degrees(F.track(np.radians(s), o))
        old = dict(np.load(CACHE)) if CACHE.exists() else {}
        old.update(have); np.savez(CACHE, **old)
    return {(s, o): have[name(s, o)] for s, o in keys}


def build(step=STEP, phase=PHASE, reds=RED_SIGMAS, r0=R0, r_end=R_END, n=N):
    sig = [float(s) for s in np.arange(phase, 180.0 - 1e-9, step)]
    keys = [(s, 0) for s in sig] + [(float(s), 1) for s in reds]
    T = _tracks(keys, r0, r_end, n)
    t = np.linspace(tau(r0), tau(r_end), n)
    y = (t - t[-1]) / (t[0] - t[-1]) * H
    X = lambda a: (a - A0) / (A1 - A0) * W
    line = lambda a: np.column_stack([X(a), y])
    black, red = [], []
    for s in sig:                                   # first images: the star's own side, and its twin on the other side
        black.append(line(T[(s, 0)]))
        black.append(line(-T[(s, 0)]))
    for s in reds:                                  # second images: on the side opposite to the star
        red.append(line(-T[(float(s), 1)]))
        red.append(line(T[(float(s), 1)]))
    # order: sweep left to right so the pen travels little
    black.sort(key=lambda q: q[:, 0].mean()); red.sort(key=lambda q: q[:, 0].mean())
    black = [q if i % 2 == 0 else q[::-1] for i, q in enumerate(black)]
    red = [q if i % 2 == 0 else q[::-1] for i, q in enumerate(red)]
    return [("first image", BLACK, black), ("second image", RED, red)]


def piece():
    return {"layers": build(), "bounds": (0.0, 0.0, W, H)}
