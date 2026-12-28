"""Wound Spokes, r05 opus-a: two halves, wound into each other.

One straight RED line is painted across the gas, through the hole. The gas on one side of it is ruled in BLUE, the gas on
the other side in BLACK: straight parallel lines, 0.95M apart in blue and 0.82M in black. Then the gas orbits for a time T.
The picture is what the camera sees (bent light, light travel time). No line can cross the red one, because gas does not."""
import importlib.util
from pathlib import Path

import numpy as np
from lens import BLACK, RED, BLUE

DATA = next(p for p in Path(__file__).resolve().parents if p.name == "wound-spokes") / "data" / "physics.py"
_s = importlib.util.spec_from_file_location("wound_physics", DATA)
ph = importlib.util.module_from_spec(_s); _s.loader.exec_module(ph)

# Smooth join of slow drift and free fall at 6M: r03/opus, unchanged (tested there in drafts/check_join.py).
WIDTH = 0.3


def drift(r):
    """Inward speed -dr/dt outside 6M."""
    x = np.asarray(r, float) / 6 - 1
    return ph.DRIFT * (1 + x) ** -ph.POW * (1 + (ph.POW + 0.5) * x * np.exp(-x / WIDTH))


def _join():
    from scipy.interpolate import CubicSpline
    r = np.geomspace(6, 200, 60001); f = 1 / drift(r); g = r ** -1.5 * f
    c = lambda y: np.r_[0, np.cumsum((y[1:] + y[:-1]) / 2 * np.diff(r))]
    R = np.r_[2 + np.exp(ph._z), r[1:]]
    A, B = np.r_[ph._A, c(f)[1:]], np.r_[ph._B, c(g)[1:]]
    z = np.log(R - 2); a, b = CubicSpline(z, A), CubicSpline(z, B)
    clock = lambda q: (lambda t: (a(t), b(t)))(np.log(np.asarray(q, float) - 2))
    return clock, lambda q, t: 2 + np.exp(np.interp(clock(q)[0] + t, A, z))


clock, start_radius = _join()
R_MAX = 380.0      # painted lines run this far; the page frame does the cutting


def seen(r0, phi_p, T, inc):
    """Where the camera sees, at time T, the gas painted at (r0, phi_p) at time 0: solves t + delay(phi, r) = T by bisection.
    Beyond 40M the drift moves gas by under 0.005M: bare orbits there."""
    far = r0 > 40; q0 = np.minimum(r0, 60); A0, B0 = clock(q0)
    def state(t):
        q = np.maximum(start_radius(q0, -t), 2 + 2e-5)
        return np.where(far, r0, q), phi_p + np.where(far, t * r0 ** -1.5, B0 - clock(q)[1])
    lo, hi = np.full(r0.shape, T - 900.0), np.full(r0.shape, T + 900.0)
    for _ in range(38):
        t = 0.5 * (lo + hi); r, phi = state(t); late = t + ph.delay(0, phi, r, inc) > T
        hi = np.where(late, t, hi); lo = np.where(late, lo, t)
    return state(0.5 * (lo + hi))


def ruled_line(c, theta, T, inc, scale, box, r_in, tol=0.12, rounds=8):
    """Seen image of the painted straight line at distance c from the hole: whole, or two pieces if its middle has fallen in.
    Refined along the painted line until neighbouring points are under tol mm apart on the page (method of r03/fable)."""
    u = np.array([np.cos(theta), np.sin(theta)]); nrm = np.array([-u[1], u[0]]); L = np.sqrt(R_MAX ** 2 - c ** 2)
    def place(s):
        X, Y = c * nrm[0] + s * u[0], c * nrm[1] + s * u[1]            # disk plane: X right, Y away from the camera
        r, phi = seen(np.maximum(np.hypot(X, Y), 2.0001), np.arctan2(X, -Y), T, inc)
        return r, ph.sky(0, phi, r, inc)
    s = 4.0 * np.sinh(np.linspace(-1, 1, 801) * np.arcsinh(L / 4.0)); r, xy = place(s)
    for _ in range(rounds):
        gap = np.hypot(*np.diff(xy, axis=0).T) * scale; live = np.maximum(r[1:], r[:-1]) > r_in - 0.02
        out = (xy[:, 0] < box[0]) | (xy[:, 0] > box[2]) | (xy[:, 1] < box[1]) | (xy[:, 1] > box[3])
        need = np.flatnonzero((gap > tol) & live & ~(out[1:] & out[:-1] & (gap < 15)))
        if not len(need): break
        k = np.clip(np.ceil(gap[need] / tol).astype(int), 2, 12)
        new = np.concatenate([s[i] + (s[i + 1] - s[i]) * np.arange(1, m) / m for i, m in zip(need, k)])
        rn, xn = place(new); order = np.argsort(np.r_[s, new], kind="stable")
        s, r, xy = np.r_[s, new][order], np.r_[r, rn][order], np.vstack([xy, xn])[order]
    ok = r >= r_in; idx = np.flatnonzero(np.diff(np.r_[0, ok.astype(int), 0]))
    return [xy[a:b] for a, b in zip(idx[::2], idx[1::2]) if b - a > 1]


def window(width, ex, ey):
    """Page rectangle in M; the hole sits at fractions (ex, ey) from the left and the bottom."""
    h = width * 180 / 267
    return (-ex * width, -ey * h, (1 - ex) * width, (1 - ey) * h)


def piece(incl=60, T=104, pitch=0.82, pitch_blue=0.95, theta=132.0, width=38, ex=0.36, ey=0.43, r_in=2.025, c_max=55.0):
    inc = np.radians(incl); b = window(width, ex, ey); box = (b[0] - 2, b[1] - 2, b[2] + 2, b[3] + 2)
    pens = {-1: [], 0: [], 1: []}; pitch_blue = pitch_blue or pitch
    offsets = np.r_[-np.arange(0, c_max, pitch), np.arange(pitch_blue, c_max, pitch_blue)]
    for c in offsets:
        pens[int(np.sign(c))] += ruled_line(c, np.radians(theta), T, inc, 267 / width, box, r_in)
    return {"layers": [("one half", BLACK, pens[-1]), ("the other half", BLUE, pens[1]), ("the line between", RED, pens[0])], "bounds": b}
