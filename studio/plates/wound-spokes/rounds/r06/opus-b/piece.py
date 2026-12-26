"""Wound Spokes, r06 opus-b: TWO BLADES. Two broad fans of straight spokes are painted on the gas. The hole winds them.

The fans lie opposite each other: blue on one side of the hole, black on the other, bare paper between them. Every
stroke is one painted spoke (phi0 = constant), evenly spaced in azimuth, seen by a rolled camera through bent, late light.
It heads from the frame to the horizon; where it swings off the page it comes back at the frame. All tone is shear and lensing.
"""
import importlib.util
from pathlib import Path

import numpy as np
from lens import BLACK, BLUE

DATA = next(p for p in Path(__file__).resolve().parents if p.name == "wound-spokes") / "data" / "physics.py"
_s = importlib.util.spec_from_file_location("wound_physics", DATA)
ph = importlib.util.module_from_spec(_s); _s.loader.exec_module(ph)

# r03/opus's smooth join of drift and free fall at 6M (checked there against the equations of motion); law unchanged elsewhere.
WIDTH = 0.3


def drift(r):
    x = np.asarray(r, float) / 6 - 1
    return ph.DRIFT * (1 + x) ** -ph.POW * (1 + (ph.POW + 0.5) * x * np.exp(-x / WIDTH))


def _join():
    from scipy.interpolate import CubicSpline
    r = np.geomspace(6, 400, 60001); f = 1 / drift(r); g = r ** -1.5 * f
    c = lambda y: np.r_[0, np.cumsum((y[1:] + y[:-1]) / 2 * np.diff(r))]
    R = np.r_[2 + np.exp(ph._z), r[1:]]
    A, B = np.r_[ph._A, c(f)[1:]], np.r_[ph._B, c(g)[1:]]
    z = np.log(R - 2); a, b = CubicSpline(z, A), CubicSpline(z, B)
    clock = lambda q: (lambda t: (a(t), b(t)))(np.log(np.asarray(q, float) - 2))
    return clock, lambda q, t: 2 + np.exp(np.interp(clock(q)[0] + t, A, z))


ph._clock, ph.start_radius = _join()


def piece(incl=57, T=95, rays=2, lines=28, ink=0.66, phase=0.16, roll=30.0, width=23, ex=0.354, ey=0.424, blue=(0,),
          r_in=2.10, count=5000):
    inc, a = np.radians(incl), np.radians(roll)
    r = ph.radii(200, r_in, count)
    R = np.array([[np.cos(a), np.sin(a)], [-np.sin(a), np.cos(a)]])            # camera roll: turns the picture, bends nothing
    out = {True: [], False: []}
    for k in range(rays):
        for u in np.linspace(0, ink, lines):
            out[k in blue].append(ph.arm(0, phase + 2 * np.pi * (k + u) / rays, T, inc, r) @ R)
    h = width * 180 / 267
    return {"layers": [("one side of the hole", BLACK, out[False]), ("the other side", BLUE, out[True])],
            "bounds": (-ex * width, -ey * h, (1 - ex) * width, (1 - ey) * h)}
