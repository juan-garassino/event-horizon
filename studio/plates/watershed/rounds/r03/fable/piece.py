"""LIGHT STANDS STILL, round 3 (fable): "The Seed". A lamp falls through the horizon, flashing. Its light, frozen on one
instant of falling-observer time and lifted by flash order. Every line is one whole wavefront; only the frame cuts. See NOTES.md."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from lens import *
from ripples import fronts

W, H = 267.0, 180.0
P = dict(k=66.0, ox=21.5, oy=59.0, rot=28.0, T=1.64,     # mm per M; page place of r = 0 for the oldest flash; fall axis (deg); time since the lamp crossed
         g_out=0.30, g_in=0.25, R_max=3.55,              # the two flashes that edge the tear, and the oldest flash (M, on the axis)
         d_out=1.33, p_out=0.24, d_in=1.55, p_in=0.16,    # step on the axis (mm) at the tear, and how it grows with the speed of light there
         z_out=0.75, z_in=0.62, z_gap=8.0, lift_dir=9.0) # lift per flash on the page (mm): later flashes stand higher; its direction
speed = lambda R: abs(1 - np.sqrt(2 / R))                # of outward light


def steps(a, b, d, p):
    out, s = [a], np.sign(b - a)
    while (b - out[-1]) * s > 0: out.append(out[-1] + s * d * (speed(out[-1]) / speed(a)) ** p)
    return np.array(out[:-1])


def smooth(q, h=0.25):
    from scipy.interpolate import CubicSpline
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(q, axis=0).T))]; m = np.r_[True, np.diff(s) > 1e-9]
    return CubicSpline(s[m], q[m])(np.linspace(0, s[-1], max(int(s[-1] / h), 12) + 1))


def piece(**kw):
    c = dict(P, **kw); a = np.radians(c["rot"]); k = c["k"]; b = np.radians(c["lift_dir"]); lift = np.array([np.cos(b), np.sin(b)])
    M = np.array([[np.cos(a), np.sin(a)], [-np.sin(a), np.cos(a)]])
    layers = []; z = 0.0
    for label, pen, Rs, dz in (("light that leaves", BLACK, steps(2 + c["g_out"], c["R_max"], c["d_out"] / k, c["p_out"])[::-1], c["z_out"]),
                               ("light that does not", RED, steps(2 - c["g_in"], 3.0 / k, c["d_in"] / k, c["p_in"]), c["z_in"])):
        L = []
        for f in fronts(Rs, c["T"], ds=0.015)[0]:
            for q in f:
                parts = [np.vstack([q[::-1], q[1:] * [1, -1]])] if abs(q[0, 1]) < 1e-9 else [q, q * [1, -1]]
                L += [smooth(p @ M * k + [c["ox"], c["oy"]] + z * lift) for p in parts]
            z += dz
        layers.append((label, pen, L)); z += c["z_gap"] - dz
    return {"layers": layers, "bounds": (0, 0, W, H)}
