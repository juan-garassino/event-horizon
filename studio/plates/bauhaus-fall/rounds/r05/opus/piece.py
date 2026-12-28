"""BAUHAUS FALL r05. One body, three flashes. Each flash is drawn as its own nested wavefronts and is frozen when it touches the next form:
all the big circles meet at one point, where the body crosses the horizon. World unit = 1 mm on the drawing area (267 x 180, origin bottom left).
Painleve-Gullstrand, M = 1: space is flat and flows inward at v = sqrt(2/r); light moves at 1 through it.
Rays are integrated from H = |p| - v(r) p.rhat (exact null geodesics). Body falls from rest at infinity."""
import numpy as np
from lens import *
from forms import *

FW, FH = 267.0, 180.0
S = 21.9                                   # mm per M
C = np.array([FW - 2 * S, 2 * S])          # the hole: its rim touches the right and the bottom margin
TILT = np.radians(153.0)                   # direction the body falls from
U = np.array([np.cos(TILT), np.sin(TILT)])
FAR, MID = 8.0, 4.0                        # where the first two flashes are sent; the third is sent at 2M
KNOT = 1.9                                 # the end of the fall at r = 0, mm
BODY = 4.4                                 # drawn radius of the body, mm (not to scale)
STEP = {FAR: 1 / 10, MID: 1 / 12, 2.0: 1 / 12}   # M of light travel between neighbouring wavefronts
PITCH = 0.55
GAP = 0.4                                  # paper between the hole's rings and the last wavefront, mm


def place(q): return C + S * (q @ np.array([U, [-U[1], U[0]]]))


def critical(r0):
    """Launch angle (from outward, falling frame) of the ray that winds onto the photon sphere: smaller angles escape."""
    if r0 <= 2 + 1e-9: return 0.0
    q = BC * np.sqrt(2 / r0)                # b = 3 sqrt3: r0 sin a + q cos a = 3 sqrt3
    return np.arctan2(r0, q) + np.sign(r0 - 3) * np.arccos(min(BC / np.hypot(r0, q), 1.0))


def fronts(r0, times, n=1440, dt=0.004):
    """Wavefronts of one flash sent at r0, at the given (increasing) times. Yields (points, launch angles, critical angle)."""
    ac = critical(r0); a = np.unique(np.r_[np.linspace(-np.pi, np.pi, n + 1), ac, -ac])
    x = np.column_stack([np.full(len(a), float(r0)), 0 * a]); p = np.column_stack([np.cos(a), np.sin(a)]); now = 0.0; out = []
    def f(x, p):
        r = np.maximum(np.hypot(*x.T), 1e-6)[:, None]; h = x / r; v = np.sqrt(2 / r); pr = (p * h).sum(1, keepdims=True)
        return p / np.hypot(*p.T)[:, None] - v * h, v / r * (p - 1.5 * pr * h)
    for t in times:
        m = max(int(np.ceil((t - now) / dt)), 1); h = (t - now) / m; now = t
        for _ in range(m):
            k1 = f(x, p); k2 = f(x + h / 2 * k1[0], p + h / 2 * k1[1]); k3 = f(x + h / 2 * k2[0], p + h / 2 * k2[1]); k4 = f(x + h * k3[0], p + h * k3[1])
            x = x + h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]); p = p + h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        out.append((x, a, ac))
    return out


def travel(r1, r2, sign, n=20001):
    """Time for light on the axis from r1 to r2; sign = -1 inward, +1 outward (dr/dT = sign - v). u = sqrt(r) keeps it regular at 0."""
    u = np.linspace(np.sqrt(r1), np.sqrt(r2), n); f = 2 * u ** 2 / (sign * u - np.sqrt(2))
    return float(np.sum((f[1:] + f[:-1]) / 2 * np.diff(u)))


def circle(c, r, n=None):
    a = np.linspace(0, 2 * np.pi, n or max(int(2 * np.pi * r / 0.2), 40)) + TILT
    return np.asarray(c) + r * np.column_stack([np.cos(a), np.sin(a)])


def disc(c, r): return [circle(c, x) for x in np.arange(r, 0.3, -PITCH)]


def clip(q, keep, step=0.1):
    """Parts of q where keep is True, ends bisected onto the exact edge."""
    p = densify(np.asarray(q, float), step); k = keep(p); out = []
    def edge(a, b):
        for _ in range(24):
            m = (a + b) / 2
            if keep(m[None])[0]: a = m
            else: b = m
        return a
    for i, j in runs(k):
        s = p[i:j]
        if i > 0: s = np.vstack([edge(p[i], p[i - 1]), s])
        if j < len(p): s = np.vstack([s, edge(p[j - 1], p[j])])
        if len(s) > 1: out.append(s)
    return out


def word(x, y, h):
    """F A L L, single pen line, right edge at x."""
    w, gap = 0.62 * h, 1.05 * h; F = [[(0, 0), (0, 1)], [(0, 1), (1, 1)], [(0, .52), (.8, .52)]]; A = [[(0, 0), (.5, 1)], [(.5, 1), (1, 0)], [(.17, .34), (.83, .34)]]; L = [[(0, 1), (0, 0)], [(0, 0), (1, 0)]]
    return [np.array(p, float) * [w, h] + [x + k * (w + gap), y] for k, g in enumerate((F, A, L, L)) for p in g]


def piece():
    red, blue, black = [], [], []
    bodies = [C + S * r * U for r in (FAR, MID, 2.0)]
    clear = lambda p: np.all([np.hypot(*(p - b).T) >= BODY for b in bodies], axis=0) & (np.hypot(*(p - C).T) >= KNOT)
    def draw(front):
        x, a, ac = front
        for m, pen in ((a <= -ac, red), (np.abs(a) <= ac, blue if ac else []), (a >= ac, red)):
            for q in split(x, m): pen += clip(place(q), clear)
    # the moments at which each flash touches the next form
    t_far, t_mid, t_in = travel(FAR, 2, -1), travel(MID, 2, -1), travel(2, 0, -1) - 0.02
    even = lambda t, d: t * np.arange(1, round(t / d) + 1) / round(t / d)
    mid = fronts(MID, even(t_mid, STEP[MID])); top = mid[-1][0][:, 0].max()
    t_fill = travel(FAR, top + 0.12, -1)                       # the first flash is filled until it meets the second
    far = fronts(FAR, np.r_[even(t_fill, STEP[FAR]), t_far])
    last = fronts(2.0, even(t_in, STEP[2.0]))
    for fr in far + mid + last: draw(fr)
    print("touch times", t_far, t_mid, t_in, "critical deg", [np.degrees(critical(r)) for r in (FAR, MID)], "far spans r", far[-1][0][:, 0].min(), far[-1][0][:, 0].max(), "mid top", top)
    # the hole: even rings round r = 0; the trapped light lies in front and its last wavefront is the edge
    edge = densify(place(last[-1][0]), 0.05); lobe, near = MPath(edge), cKDTree(edge)
    free = lambda p: clear(p) & ~lobe.contains_points(p) & (near.query(p)[0] >= GAP)
    for r in np.arange(2 * S, KNOT + 0.3, -PITCH): black += clip(circle(C, r), free)
    black += disc(C, KNOT)
    for b in bodies: black += disc(b, BODY)
    side = np.array([-U[1], U[0]]); far_end = C + U * C[0] / -U[0]            # the fall, from the left margin to r = 0
    for k in (-0.5, 0, 0.5):
        e = far_end + side * k; e = e + U * (e[0] / -U[0])
        black += clip(np.array([e, C + side * k]), clear)
    black += word(0.0, 0.0, 4.3)
    return {"layers": [("light the hole keeps", RED, red), ("light that gets away", BLUE, blue), ("hole and body", BLACK, black)], "bounds": (0, 0, FW, FH)}
