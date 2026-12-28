"""Three spheres in one look. Facing a black hole from RO, hole at the centre of the sheet, one globe grid everywhere.
black: the sky, first image, frame to frame. red: the same sky again, inside the Einstein ring. blue: the horizon itself
(r = 2) ruled with the same parallels, the only thing in the directions inside the shadow. Every stroke is the exact image
of a whole circle. Where light is squeezed beyond the pen, whole circles are left out, never parts of one."""
import sys
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
from physics import *
from lens import BLACK, RED, BLUE

RO, TILT, PAGE = 16, 57.83, 132.75                  # observer (M); grid pole: angle from the point behind the hole, page direction
RADIUS_MM, CX, CY = 38, 148.5, 105               # shadow on the sheet: exact centre
STEP = 0.625                                     # degrees between the ruled circles
LAT = STEP * np.arange(1, 288)
COARSE, FINE = 32, 8                                      # 20 degrees: the coarsest ruling, halved down to 5 while the pen can follow
GAP2, GAPH = 0.32, 0.46                          # mm, smallest gap allowed between whole circles, second sky and horizon


# ---- the horizon seen from outside (new here; checked by check_horizon) ----
def sweep_in(b, ro):
    """Angle swept from the observer down to r = 2 by a ray with b < 3 sqrt(3)."""
    b = np.atleast_1d(np.asarray(b, float)); e = np.sqrt(1 / b ** 2 - 1 / 27) + 1e-15
    x, w = np.polynomial.legendre.leggauss(300)   # u = 1/3 + e sinh(s) flattens the peak at the photon sphere
    s0, s1 = np.arcsinh((1 / ro - 1 / 3) / e), np.arcsinh((1 / 6) / e)
    s = (s0 + s1)[:, None] / 2 + (s1 - s0)[:, None] / 2 * x; u = 1 / 3 + e[:, None] * np.sinh(s)
    f = e[:, None] * np.cosh(s) / np.sqrt(e[:, None] ** 2 + (u - 1 / 3) ** 2 * (1 + 2 * (u - 1 / 3) - 0))
    return (f * w).sum(1) * (s1 - s0) / 2


class Horizon:
    def __init__(self, ro):
        self.b = np.r_[np.linspace(1e-6, 5, 1500), BC - np.geomspace(BC - 5, 1e-7, 1500)[1:]]
        self.phi = sweep_in(self.b, ro); self.ro = ro
    def image(self, s, order=0):
        """Horizon point s (unit vector, observer at -z) -> (theta, psi); order 1 is the light that went the long way round."""
        phi = np.arctan2(np.hypot(s[:, 0], s[:, 1]), -s[:, 2]); psi = np.arctan2(s[:, 1], s[:, 0])
        if order: phi, psi = 2 * np.pi - phi, psi + np.pi
        return theta_of_b(np.interp(phi, self.phi, self.b), self.ro), psi


def check_horizon(ro=RO):
    """Against direct integration of u'' = -u + 3 u^2 from the observer to u = 1/2."""
    from scipy.integrate import solve_ivp
    worst = 0
    for b in (0.5, 2, 4, 5, 5.15, 5.19):
        u0 = 1 / ro; hit = lambda p, y: y[0] - 0.5; hit.terminal = True
        s = solve_ivp(lambda p, y: [y[1], -y[0] + 3 * y[0] ** 2], (0, 30), [u0, np.sqrt(1 / b ** 2 - u0 ** 2 + 2 * u0 ** 3)], events=hit, rtol=1e-11, atol=1e-13)
        worst = max(worst, abs(s.t_events[0][0] - sweep_in(b, ro)[0]))
    assert worst < 1e-6, worst
    H = Horizon(ro); return worst, {p: round(float(np.interp(np.radians(p), H.phi, H.b) / BC), 4) for p in (45, 90, 135, 180)}


# ---- page helpers ----
def seam(q, mm):
    """Same closed curve, started where finish()'s 0.5 mm vertices fall best on sharp tips (r04/r05 opus)."""
    c = q[:-1]; L = np.hypot(*np.diff(q, axis=0).T); best = (np.inf, q)
    for k in np.searchsorted(np.r_[0, np.cumsum(L)] * mm, np.arange(0, 6, 0.05)):
        r = np.roll(c, -k, 0); r = np.vstack([r, r[:1]]); d = np.r_[0, np.cumsum(np.hypot(*np.diff(r, axis=0).T))] * mm
        t = np.r_[np.arange(0, d[-1], 0.5), d[-1]]
        e = np.hypot(*[np.interp(d, t, np.interp(t, d, r[:, i])) - r[:, i] for i in (0, 1)]).max()
        if e < best[0]: best = (e, r)
    return best[1]


def to_frame(q, box, eps=1e-5):
    """End an open stroke exactly on the page frame (r05 opus)."""
    lo, hi = np.array(box[:2]) + eps, np.array(box[2:]) - eps
    if np.allclose(q[0], q[-1]): return q
    ok = np.flatnonzero(((q >= lo) & (q <= hi)).all(1))
    if not len(ok): return None
    a, b = ok[0], ok[-1]
    def cross(p, o):
        d = o - p; t = np.where(d > 0, (hi - p) / np.where(d == 0, 1, d), np.where(d < 0, (lo - p) / np.where(d == 0, 1, d), np.inf))
        return p + d * min(1, t.min())
    head = [cross(q[a], q[a - 1])] if a > 0 else []; tail = [cross(q[b], q[b + 1])] if b < len(q) - 1 else []
    return np.vstack([*head, q[a:b + 1], *tail])


def even(q, mm, h=0.1):
    d = np.r_[0, np.cumsum(np.hypot(*np.diff(q, axis=0).T))] * mm; t = np.linspace(0, d[-1], max(int(d[-1] / h), 8))
    return np.column_stack([np.interp(t, d, q[:, i]) for i in (0, 1)]) * mm


def whole_circles(curve, mm, gap, *start, open_mm=0.45):
    """Halve the ruling again and again; a circle joins only if all of it stays `gap` mm from the circles already there."""
    ink, kept = [even(q, mm) for q in start], []
    n, step = len(LAT), COARSE
    while step >= FINE:
        for k in range(step, n + 1, step):
            d = LAT[k - 1]
            if d in [x for x, _ in kept]: continue
            q = curve(d); p = even(q, mm)
            area = abs(np.sum(p[:-1, 0] * p[1:, 1] - p[1:, 0] * p[:-1, 1])) / 2
            if 2 * area / (len(p) * 0.1) < open_mm: continue      # a loop thinner than the pen can open
            if cKDTree(np.vstack(ink)).query(p)[0].min() >= gap: ink.append(p); kept.append((d, q))
        step //= 2
    return sorted(kept, key=lambda x: x[0])


def piece():
    sky = Sky(RO); hor = Horizon(RO); ax = axis(TILT, PAGE); box = frame(sky, RADIUS_MM, CX, CY); mm = 267 / (box[2] - box[0])
    edge = shadow_edge(sky)
    red = whole_circles(lambda d: stereo(*sky.image(circle(ax, d), 1)), mm, GAP2, edge)
    blue = whole_circles(lambda d: stereo(*hor.image(circle(ax, d))), mm, GAPH, edge)
    blue2 = whole_circles(lambda d: stereo(*hor.image(circle(ax, d), 1)), mm, GAPH, edge, *[q for _, q in blue], open_mm=1.0)
    for n, c in (("second sky", red), ("horizon", blue), ("horizon again", blue2)): print(n, [float(d) for d, _ in c])
    first = [to_frame(k, box) for k in on_page([stereo(*sky.image(circle(ax, d), 0)) for d in LAT], box, 0.002)]
    first = [q if i % 2 else q[::-1] for i, q in enumerate(k for k in first if k is not None)]
    return {"layers": [("first sky", BLACK, [edge] + first), ("second sky", RED, [seam(q, mm) for _, q in red]),
                       ("horizon", BLUE, [seam(q, mm) for _, q in blue + blue2])], "bounds": box}


if __name__ == "__main__":
    print(check_horizon())
