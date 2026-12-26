"""Wound Spokes, r07 opus-b: TWO BLADES, finished. Two fans of straight spokes are painted on the gas and the hole winds them in.

Black = the spokes of one fan, blue = the spokes of the fan on the other side of the hole, bare paper = the two gaps nobody painted.
Every one of these lines is one painted spoke (phi0 = constant), evenly spaced in azimuth, seen by a rolled camera through bent, late
light. It runs from the frame to the horizon; where it swings off the page it comes back at the frame. All tone is shear and lensing.
Red = the horizon itself. The camera sees its whole upper half at once, far side included, because light bends. The red lines are flat
vertical cuts through it, drawn where bent light shows them. The cuts are not chosen freely: each starts where a spoke lands on the rim
and ends where another lands (four steps from one spoke to the next), so the gas ends and the horizon begins on one common edge.
"""
import importlib.util
from pathlib import Path

import numpy as np
from lens import BLACK, BLUE, RED
from scipy.optimize import brentq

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


def seen_on_sphere(p, inc, r):
    """Sky position of points p (unit vectors, N x 3; z = the disk's axis, x = towards the camera's side) of the sphere of radius r < 3.
    A ray turns through the angle gamma between the line of sight and p on its way in: the disk's own b(gamma, r), any direction."""
    sight = np.array([np.sin(inc), 0, np.cos(inc)]); up = np.array([-np.cos(inc), 0, np.sin(inc)])
    gamma = np.arccos(np.clip(p @ sight, -1, 1)); q = np.column_stack([p[:, 1], p @ up]); n = np.maximum(np.hypot(*q.T), 1e-12)
    if ph.rays._spl is None: ph.rays.b(0, np.zeros(1), np.full(1, 9.0), 1.0)                    # loads the table
    b = ph.rays._spl.ev(np.maximum(gamma, .04), np.full(len(p), np.log(r))) * np.where(gamma < .04, np.sin(gamma) / np.sin(.04), 1)
    return q / n[:, None] * b[:, None]


def vertical_cut(f1, f2, inc, r, n=300):
    """The flat vertical cut of the upper half of the sphere that meets the disk plane at azimuths f1 and f2, as the camera sees it."""
    a, b = (np.array([np.cos(f), np.sin(f)]) for f in (f1, f2))
    s = (1 - np.cos(np.linspace(0, np.pi, n)))[:, None] / 2; q = a * (1 - s) + b * s
    return seen_on_sphere(np.column_stack([q, np.sqrt(np.maximum(1 - (q ** 2).sum(1), 0))]), inc, r)


SET = dict(incl=49, T=166, N=21, roll=30.0, width=37.66, ex=.351, ey=.393, blue=(15.25, 31.25), black=(34.25, 53.25), r_in=2.10,
           steps=4, aside=-2, least=2.0)


def turn(a):
    a = np.radians(a); return np.array([[np.cos(a), np.sin(a)], [-np.sin(a), np.cos(a)]])       # camera roll: turns the picture, bends nothing


def landing(j, s=SET):
    """Disk azimuth at which spoke j (any real number) is seen to reach r_in."""
    return float(ph.azimuth_seen(0, np.pi * j / s["N"], s["T"], np.radians(s["incl"]), np.array([s["r_in"]]))[0])


def cuts(s=SET):
    """The red family: (j1, j2, sky line). It is mirrored about the pair of spokes that land straight left and right of the line of
    sight, moved by `aside` spokes. Cuts shorter than `least` mm on the page, at the two ends of the family, are left out."""
    side = brentq(lambda j: landing(j, s) - np.pi / 2 - np.pi * np.floor(landing(0, s) / np.pi + .5), 0, 2 * s["N"])
    c = round(2 * side) / 2 + s["aside"]; out = []
    for d in np.arange(c % 1, s["N"], 1 / s["steps"]):
        q = vertical_cut(landing(c + d, s), landing(c - d, s), np.radians(s["incl"]), s["r_in"])
        if np.hypot(*np.diff(q, axis=0).T).sum() * 267 / s["width"] > s["least"]: out.append((c + d, c - d, q))
    return out


def piece(red="horizon", count=5000, s=SET):
    r = ph.radii(200, s["r_in"], count); R = turn(s["roll"]); inc = np.radians(s["incl"])
    fan = lambda k: [ph.arm(0, np.pi * j / s["N"], s["T"], inc, r) @ R for j in np.arange(*s[k])]
    black, blue, face = fan("black"), fan("blue"), [q @ R for _, _, q in cuts(s)]
    if red == "plunge":                                                      # draft v1: every spoke turns red where it crosses 6M
        six = int(np.argmin(np.abs(r - 6))); face += [q[six:] for q in black + blue]; black, blue = ([q[:six + 1] for q in f] for f in (black, blue))
    W = s["width"]; h = W * 180 / 267
    return {"layers": [("one fan of spokes", BLACK, black), ("the opposite fan", BLUE, blue), ("the horizon" if red == "horizon" else "inside 6M", RED, face)],
            "bounds": (-s["ex"] * W, -s["ey"] * h, (1 - s["ex"]) * W, (1 - s["ey"]) * h)}
