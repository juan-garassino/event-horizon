"""Wound Spokes, round 3, line fable: the ruled sheet. Straight PARALLEL lines painted across the whole disk,
sheared by orbit, seen with the light's travel time. The red line is the one that passes through the hole:
a diameter, the only pair of true spokes."""
import importlib.util
from pathlib import Path
import numpy as np
from lens import BLACK, RED

DATA = next(p for p in Path(__file__).resolve().parents if p.name == "wound-spokes") / "data" / "physics.py"
spec = importlib.util.spec_from_file_location("wound_physics", DATA)   # by path: other plates also have a "physics"
ph = importlib.util.module_from_spec(spec); spec.loader.exec_module(ph)

R_MAX = 380.0      # painted lines run this far out (the tables hold to 400M); the page frame does the cutting
R_IN = 2.05        # the brief's stopping radius at the horizon


def window(width, ex, ey):
    """Page window in M (ratio 267:180); the origin sits at fractions ex, ey from the left and the bottom."""
    h = width * 180 / 267
    return (-ex * width, -ey * h, (1 - ex) * width, (1 - ey) * h)


def seen(r0, phi_p, T, incl):
    """Where the camera sees, at time T, the gas that was painted at (r0, phi_p) at time 0.

    The gas now at r, a time t after painting, started at start_radius(r, t); so painted gas is found at
    r = start_radius(r0, -t), having gained wound(r, t) of azimuth (the brief's own functions, nothing added).
    The camera sees it at the t that solves t + delay(phi, r) = T. Solved by bisection on t for every point.
    Returns (r, phi)."""
    lo = np.full(r0.shape, T - 900.0); hi = np.full(r0.shape, T + 900.0)
    def state(t):
        r = np.maximum(ph.start_radius(r0, -t), 2 + 2e-5)
        return r, phi_p + ph.wound(r, t)
    for _ in range(42):
        t = 0.5 * (lo + hi); r, phi = state(t)
        late = t + ph.delay(0, phi, r, incl) > T
        hi = np.where(late, t, hi); lo = np.where(late, lo, t)
    return state(0.5 * (lo + hi))


def ruled_line(c, theta, T, incl, scale, box, tol=0.12, rounds=7):
    """One painted straight line: offset c from the hole, direction theta in the disk plane (0 = the camera's
    horizontal). Returns its seen image as sky polylines: whole, or two pieces where the gas has gone to the horizon.
    The parameter along the painted line is refined until neighbouring points are under tol mm apart on the page,
    so every bend is the true curve finely sampled."""
    u = np.array([np.cos(theta), np.sin(theta)]); nrm = np.array([-np.sin(theta), np.cos(theta)])
    L = np.sqrt(R_MAX ** 2 - c ** 2)
    s = 4.0 * np.sinh(np.linspace(-1, 1, 1501) * np.arcsinh(L / 4.0))

    def place(s):
        X, Y = c * nrm[0] + s * u[0], c * nrm[1] + s * u[1]          # disk plane: X to the right, Y away from the camera
        r0 = np.hypot(X, Y); phi_p = np.arctan2(X, -Y)                # phi = 0 nearest the camera, pi/2 right
        r, phi = seen(r0, phi_p, T, incl)
        return r, ph.sky(0, phi, r, incl)

    r, xy = place(s)
    for _ in range(rounds):
        gap = np.hypot(*np.diff(xy, axis=0).T) * scale
        live = (r[1:] > R_IN - 0.02) | (r[:-1] > R_IN - 0.02)         # do not chase the part already frozen on the horizon
        out = (xy[:, 0] < box[0]) | (xy[:, 0] > box[2]) | (xy[:, 1] < box[1]) | (xy[:, 1] > box[3])
        far = out[1:] & out[:-1] & (gap < 15)                         # off the page (box has a margin): leave it coarse
        need = np.flatnonzero((gap > tol) & live & ~far)
        if not len(need): break
        k = np.clip(np.ceil(gap[need] / tol).astype(int), 2, 12)
        new = np.concatenate([s[i] + (s[i + 1] - s[i]) * np.arange(1, m) / m for i, m in zip(need, k)])
        rn, xn = place(new)
        order = np.argsort(np.r_[s, new], kind="stable")
        s, r, xy = np.r_[s, new][order], np.r_[r, rn][order], np.vstack([xy, xn])[order]
    ok = r >= R_IN
    idx = np.flatnonzero(np.diff(np.r_[0, ok.astype(int), 0]))
    return [xy[a:b] for a, b in zip(idx[::2], idx[1::2]) if b - a > 1]


def piece(incl=60, T=110, pitch=3.5, theta=58.0, shift=0.0, width=78, ex=0.318, ey=0.40, c_max=120.0):
    inc = np.radians(incl); scale = 267.0 / width; b = window(width, ex, ey)
    box = (b[0] - 3, b[1] - 3, b[2] + 3, b[3] + 3)
    n = int(c_max / pitch)
    black, red = [], []
    for k in range(-n, n + 1):
        c = (k + shift) * pitch
        (red if k == 0 else black).extend(ruled_line(c, np.radians(theta), T, inc, scale, box))
    return {"layers": [("ruled lines", BLACK, black), ("the diameter", RED, red)], "bounds": window(width, ex, ey)}
