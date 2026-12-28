"""3 ROOT 3, round 4 - Swiss plate, new composition. World unit = 1 mm on a 267 x 180 frame.

One black disc, the shadow (radius 3 sqrt 3 M), and the light that just misses it, drawn the way a Swiss concert
poster draws sound: concentric bands. A band's radius is the ray's aim b; its length is the angle that ray sweeps
round the hole before it leaves. Each band turns 22.5 degrees further than the one outside it, and to do so
must close a third to a half of the distance left to the edge: the bands thin until, at 5.357 M, the arc closes."""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from lens import *
from forms import *

W0, H0 = 267.0, 180.0
B45 = 8.40360                   # aim (in M) of the ray turned by 45 deg: the outermost arc
TOP, FOOT = 179.6, 0.4
M = 12.15                       # 1 M in mm: the light then spans the sheet from top margin to foot margin
RS = BC * M                     # shadow radius, 63.1 mm
C = np.array([W0 - 0.2 - B45 * M, TOP - B45 * M])       # golden section of the width; top arc on the top margin
RED_PITCH, RIM, CORE = 0.60, 0.60, 0.485        # the horizon is the tightest texture on the sheet
GAP = 1.6                       # white between bands


def swept(b):
    """Total angle swept by a ray that misses (b > 3 sqrt 3): 2 * int_0^u1 du / sqrt(1/b^2 - u^2 + 2u^3).
    With u = u1 - s^2 the end-point singularity goes; the cubic is divided by (u1 - u) exactly."""
    u1 = brentq(lambda u: 1 / b**2 - u * u + 2 * u**3, 0, 1 / 3)
    q = lambda u: u1 + u - 2 * (u1 * u1 + u1 * u + u * u)
    return 2 * quad(lambda s: 2 / np.sqrt(q(u1 - s * s)), 0, np.sqrt(u1), limit=400)[0]


def fall(b):
    """Angle swept by a captured ray (b < 3 sqrt 3) from far away down to the horizon."""
    return quad(lambda u: 1 / np.sqrt(1 / b**2 - u * u + 2 * u**3), 0, .5, points=[1 / 3], limit=400)[0]


def aim(turn_deg):
    """Impact parameter whose ray is deflected by exactly turn_deg."""
    return brentq(lambda b: np.degrees(swept(b)) - 180 - turn_deg, BC + 1e-7, 60)


def arc(r, sweep, start=np.pi):
    """Clockwise from the incoming direction (left), over the top."""
    a = start - np.linspace(0, sweep, max(40, int(r * sweep / .8)))
    return C + r * np.column_stack([np.cos(a), np.sin(a)])


def ring(r, k):
    return arc(r, 2 * np.pi, 2.39996 * k)


def three(x, y, R, d):
    """A 3 built like the poster: two sets of concentric arcs. (x, y) = foot of the axis, R = middle radius, d = offsets.
    Outer arcs of the two bowls meet on the waist line, inner arcs run on into the middle stub."""
    out = []; w = d.max(); lo = y + R + w; hi = lo + 2 * R; mid = lo + R; beg = np.radians(158); stub = 0.42 * R
    for k in d:
        r = R + k; end = -np.arcsin(min(R / r, 1.0))
        a = np.linspace(beg, end, 90)
        up = np.column_stack([x + r * np.cos(a), hi + r * np.sin(a)])
        if k < -1e-6: up = np.vstack([up, [x - stub, up[-1, 1]]])
        dn = np.column_stack([up[:, 0], 2 * mid - up[:, 1]])[::-1]
        if abs(k) <= 1e-6:
            up = np.vstack([up, [x - stub, mid]]); out += [up, dn]
        elif k > 0: out.append(np.vstack([up, dn]))
        else: out += [up, dn]
    return out


def bent(points, d):
    """A thick stroke along a polyline: parallel offsets with mitred corners."""
    p = np.asarray(points, float); t = np.diff(p, axis=0); t /= np.hypot(*t.T)[:, None]
    n = np.column_stack([-t[:, 1], t[:, 0]]); m = [n[0]]
    for a, b in zip(n[:-1], n[1:]): m.append((a + b) / (1 + a @ b))
    m = np.array(m + [n[-1]])
    return [p + k * m for k in d]


def numeral():
    """3 root 3, flush left on the foot margin."""
    d = 0.52 * np.arange(-4, 5); w = d.max(); R = 6.7; y = FOOT; h = 4 * R + 2 * w
    x1 = R + w; x3 = C[0] - B45 * M - w - R     # right edge plumb under the outermost arc
    top = y + h + 2.6 + w
    root = [[x1 + 11.0, y + .46 * h], [x1 + 15.4, y + .46 * h], [x1 + 20.6, y + 2.9], [x1 + 28.4, top], [x3 + R + w, top]]
    return three(x1, y, R, d) + bent(root, d[2:-2]) + three(x3, y, R, d)


def piece():
    turn = np.arange(45, 181, 22.5)                             # equal steps of deflection, 45 to 180 degrees
    b = [aim(t) * M for t in turn]
    print("aims, M:", np.round(np.array(b) / M, 4), "centre", C.round(1), "RS", round(RS, 1))
    red = []
    for t, hi, lo in zip(turn, b[:-1], b[1:]):                  # each band ends square, on the exit angle of its outer edge
        n = int(max(hi - lo - GAP, 0) / RED_PITCH)
        red += [arc(r, np.pi + np.radians(t)) for r in hi - RED_PITCH * np.arange(n + 1)]
    red.append(ring(b[-1], 0))                                  # turned by exactly 180: the arc closes into a circle
    red.append(ring(3 * M, 0))                                  # where the light at the limit really circles

    def rings(r0, r1):
        """Captured light: one ring per 3.4 deg of extra winding, until the pen's own limit fills the rim."""
        out = [r0]
        while True:
            q = min(out[-1] / M, BC - 3e-3); h = 1e-3
            rate = (fall(q) - fall(q - h)) / h / M
            r = out[-1] - np.clip(np.radians(3.4) / rate, RIM, 3)
            if r < r1: break
            out.append(r)
        out = np.array(out); return r0 + (out - r0) * (r1 - r0) / (out[-1] - r0)

    n = round(2 * M / CORE)
    rr = np.r_[rings(RS, 3 * M + 1.5), rings(3 * M - 1.5, 2 * M + 2.2), 2 * M * np.arange(n, 0, -1) / n]
    black = [ring(r, k) for k, r in enumerate(rr)]
    allp = np.vstack(red); print("light spans", allp.min(0).round(2), allp.max(0).round(2))
    return {"layers": [("light", RED, red), ("shadow", BLACK, black + numeral())], "bounds": (0, 0, W0, H0)}
