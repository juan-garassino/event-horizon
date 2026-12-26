"""The wall. Lensed sky, r12 opus-b: the view from the photon sphere, r = 3M, where the hole is exactly half of everything.

A static observer at r = 3M sees the shadow fill half the sky, so its edge is a great circle. The camera looks straight at
that edge; the equal-area map draws it as a straight line across the sheet. Above it: the sky. Below it: the hole's horizon.
One ruling of circles about one tilted pole lies on both. Each circle is followed to where it is seen: first image and second
image of the sky, first and second image of the horizon. The images crowd onto the edge from both sides; nothing touches it.
PEN = place, not image: a circle has the same colour wherever it is seen, black, red, blue in turn over 45 degrees of sky,
changing over line by line. Finding a colour again across the edge is finding the same piece of the ruling again.
Every stroke is one whole circle: closed, or ending on the page frame. check.py tests the finished SVG against the orbit equation."""
import sys
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[3] / "data"), str(HERE.parents[5] / "kit"), str(HERE.parent)]
from physics import axis, circle
from pen import cut_at_frame, vertices, through, chain
from lens import BLACK, RED, BLUE

P = dict(tilt=180 * 139.5 / 315, page=194.0,   # pole of the ruling: angle from the point behind the hole (midway between two
         aim=90.0, about=90.0, roll=-22.0,     # circles), direction about it; camera: angle from the hole's centre, direction, roll
         field=1.5, cx=-.06, cy=0.,            # half-width of the sheet in equal-area units (whole sphere = disc of radius 2); shift
         step=180 / 315, wheel=45., pure=.15,  # degrees between circles; degrees of sky for one turn of the pens; unmixed share
         views=[("sky", 0, 2, 0), ("horizon", 0, 5, 2), ("sky", 1, 30, 22), ("horizon", 1, 60, 42)])   # image, every n-th circle, first
_x, _w = np.polynomial.legendre.leggauss(400)


def sweep(theta):
    """Azimuth swept by the light seen at angle theta from the hole's centre, observer at r = 3M (M = 1).
    b = 3 sqrt 3 sin(theta). theta > 90: from the sky (u = 1/3 to 0). theta < 90: from the horizon (u = 1/3 to 1/2).
    du / sqrt(1/b^2 - u^2 + 2u^3) = du / sqrt(e + 2 (u - 1/3)^2 (u + 1/6)), e = cot^2(theta) / 27, u - 1/3 = sqrt(e) sinh t."""
    theta = np.atleast_1d(theta); s = np.abs(1 / np.tan(theta)) / np.sqrt(27); v1 = np.where(theta > np.pi / 2, -1 / 3, 1 / 6)
    t1 = np.arcsinh(v1 / s); t = t1[:, None] * (_x + 1) / 2; v = s[:, None] * np.sinh(t)
    return (np.cosh(t) / np.sqrt(1 + 2 * (v + .5) * np.sinh(t) ** 2) * _w).sum(1) * np.abs(t1) / 2


class Wall:
    def __init__(self, p):
        self.p = p; d = np.r_[np.geomspace(1e-7, .02, 3000), np.linspace(.02, np.pi / 2 - 1e-6, 6000)[1:]]
        self.d = np.r_[0, d][::-1]; self.Phi = {}
        for side, s in (("sky", 1), ("horizon", -1)): self.Phi[side] = np.r_[40, sweep(np.pi / 2 + s * d)][::-1]
        a, b, r = np.radians([p["aim"], p["about"], p["roll"]])
        f = np.array([np.sin(a) * np.cos(b), np.sin(a) * np.sin(b), np.cos(a)])
        e1 = np.array([-np.sin(b), np.cos(b), 0]); up = np.cross(e1, f)     # up: away from the hole's centre, before the roll
        up *= -np.sign(up[2]); e1 = np.cross(f, up)
        self.f, self.r, self.u = f, np.cos(r) * e1 + np.sin(r) * up, np.cos(r) * up - np.sin(r) * e1
        h = p["field"] * 180 / 267; self.k = 133.5 / p["field"]                # mm per stereographic unit
        self.box = tuple(self.k * np.array([p["cx"] - p["field"], p["cy"] - h, p["cx"] + p["field"], p["cy"] + h]))
        self.pole = axis(p["tilt"], p["page"])

    def page(self, th, psi):
        v = np.column_stack([np.sin(th) * np.cos(psi), np.sin(th) * np.sin(psi), np.cos(th)])
        return self.k * np.column_stack([v @ self.r, v @ self.u]) * np.sqrt(2 / np.maximum(1 + v @ self.f, 1e-9))[:, None]

    def curve(self, side, order, deg, n=20001):
        v = circle(self.pole, deg, n); B = np.arctan2(np.hypot(v[:, 0], v[:, 1]), v[:, 2]); psi = np.arctan2(v[:, 1], v[:, 0])
        Phi = np.pi + (B if order else -B)
        d = np.interp(Phi, self.Phi[side], self.d)
        return self.page(np.pi / 2 + (d if side == "sky" else -d), psi + np.pi * order)


def pen(k, deg, p):
    """The wheel: black, red, blue follow each other over the sky; between two pure bands the pens alternate line by line."""
    x = (deg / p["wheel"] * 3) % 3; i = int(x); f = x - i
    w = np.clip((f - p['pure']) / (1 - p['pure']), 0, 1)                                            # share of the next pen
    return [BLACK, RED, BLUE][(i + (w > ((k * .309017) % 1))) % 3]


def piece(p=P, n=20001, quick=False):
    W = Wall(p); bag = {BLACK: [], RED: [], BLUE: []}
    for side, order, m, first in p["views"]:
        for k in range(first, round(180 / p["step"]), m):
            deg = (k + .5) * p["step"]
            bag[pen(k, deg, p)] += [s if quick else vertices(s) for s in cut_at_frame(W.curve(side, order, deg, n), W.box)]
    return {"layers": [(l, c, bag[c] if quick else [through(v, W.box) for v in chain(bag[c])]) for l, c in (("black", BLACK), ("red", RED), ("blue", BLUE)) if bag[c]], "bounds": W.box}
