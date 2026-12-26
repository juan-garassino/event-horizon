"""Wound Spokes, r08 opus-b: TWO BLADES. Two fans of straight spokes are painted on the gas and the hole winds them in.

Black = the spokes of one fan, blue = the spokes of the fan on the other side of the hole, bare paper = the two gaps nobody painted.
Every one of these lines is one painted spoke (phi0 = constant), evenly spaced in azimuth, seen by a rolled camera through bent, late
light. It runs from the frame to the horizon; where it swings off the page it comes back at the frame. All tone is shear and lensing.
Red = the horizon itself, one unbroken line. The camera sees its whole upper half at once, far side included, because light bends.
The line sweeps across it in flat vertical cuts, drawn where bent light shows them, and turns at the horizon's edge: each turn is a
short piece of the edge itself, and every spoke lands on a corner of one of these turns, where a cut meets the edge.
"""
import importlib.util
from pathlib import Path

import lens
import numpy as np
from lens import BLACK, BLUE, RED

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


# start = j of the first black spoke; then `black` spokes, `bare[0]` left out, `blue` spokes, `bare[1]` left out: 2 N in all round the disk.
# cuts = red cuts per spoke; pole = where the red family is mirrored, in cuts from the first black spoke; ends = cuts left out at each pole.
SET = dict(incl=46.971, T=154.46, N=23, roll=30.231, width=39.0564, ex=.3618, ey=.4217, start=39.0767, black=21, blue=16, bare=(6, 3),
           r_in=2.10, cuts=3, pole=-5, ends=(1, 1))


def turn(a):
    a = np.radians(a); return np.array([[np.cos(a), np.sin(a)], [-np.sin(a), np.cos(a)]])       # camera roll: turns the picture, bends nothing


def landing(j, s=SET):
    """Disk azimuth at which spokes j (any real numbers) are seen to reach r_in."""
    j = np.atleast_1d(np.asarray(j, float))
    return ph.azimuth_seen(0, np.pi * j / s["N"], s["T"], np.radians(s["incl"]), np.full(len(j), s["r_in"]))


def spokes(s=SET):
    a = s["start"]; return a + np.arange(s["black"]), a + s["black"] + s["bare"][0] + np.arange(s["blue"])


def vertical_cut(f1, f2, s=SET, n=300):
    """The flat vertical cut of the upper half of the sphere that meets the disk plane at azimuths f1 and f2, as the camera sees it."""
    a, b = (np.array([np.cos(f), np.sin(f)]) for f in (f1, f2))
    t = (1 - np.cos(np.linspace(0, np.pi, n)))[:, None] / 2; q = a * (1 - t) + b * t
    return seen_on_sphere(np.column_stack([q, np.sqrt(np.maximum(1 - (q ** 2).sum(1), 0))]), np.radians(s["incl"]), s["r_in"])


def horizon(s=SET):
    """The red line: flat cuts of the horizon joined by short pieces of its edge. Cut d runs between the points d steps to either side of
    the pole; a step is 1/cuts of the way from one landing to the next, so every spoke lands exactly where a cut meets the edge. At each
    pole the line turns along the edge to its own neighbour and closes there: it has no loose end."""
    at = lambda m: s["start"] + np.asarray(m, float) / s["cuts"]; c = s["pole"]
    edge = lambda m1, m2: ph.sky(0, landing(at(np.linspace(m1, m2, 25)), s), np.full(25, s["r_in"]), np.radians(s["incl"]))
    first, last = s["ends"][0], s["N"] * s["cuts"] - s["ends"][1]; side = 1; line = [edge(c - first - 1, c - first)]
    for d in range(first, last + 1):
        line.append(vertical_cut(*landing(at([c - side * d, c + side * d]), s), s)[1:-1])
        line.append(edge(c + side * d, c + side * (d + 1 if d < last else d - 1))); side = -side
    return np.vstack(line)


def fine(p, step):
    """The kit samples a stroke every `step` mm and writes every second point, 0.5 mm apart: too coarse for hooks 1 mm across. Same
    points here, plus one every 0.05 mm wherever the line turns by more than 3 degrees in one step. Nothing in studio/kit is edited."""
    d = np.r_[0, np.cumsum(np.hypot(*np.diff(p, axis=0).T))]
    if d[-1] <= step: return p
    at = lambda t: np.column_stack([np.interp(t, d, p[:, 0]), np.interp(t, d, p[:, 1])]); n = 5
    t = np.linspace(0, d[-1], n * int(np.ceil(d[-1] / step)) + 1); q = at(t[::n]); a = np.unwrap(np.arctan2(*np.diff(q, axis=0).T[::-1]))
    k = np.r_[0, np.abs(np.diff(a)), 0] > np.radians(3); k = np.convolve(k, np.ones(5), "same") > 0                 # and two steps on either side
    keep = np.zeros(len(t), bool); keep[::n] = True
    for m in np.flatnonzero(k): keep[max(0, (m - 1) * n):(m + 1) * n + 1] = True
    return at(t[keep])


def piece(s=SET, count=5000):
    lens.densify = fine
    r = ph.radii(200, s["r_in"], count); R = turn(s["roll"]); inc = np.radians(s["incl"])
    fan = lambda js: [ph.arm(0, np.pi * j / s["N"], s["T"], inc, r) @ R for j in js]
    a, b = spokes(s); W = s["width"]; h = W * 180 / 267
    return {"layers": [("one fan of spokes", BLACK, fan(a)), ("the opposite fan", BLUE, fan(b)), ("the horizon", RED, [horizon(s) @ R])],
            "bounds": (-s["ex"] * W, -s["ey"] * h, (1 - s["ex"]) * W, (1 - s["ey"]) * h)}
