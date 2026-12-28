"""BAUHAUS FALL r08. r07 with the path of the fall back as one broad bar across the whole page.
The path itself ends at r = 0; the bar carries its direction on to the frame (a drawing choice).
r06 with one body followed through the fall. The falling body is a ball of free dust drawn to scale at 8, 4.5 and 2M: round, then an egg,
then a needle whose near end reaches r = 0 at the moment its middle crosses the horizon. At each of the three it sends one flash.
World unit = 1 mm on the drawing area (267 x 180, origin bottom left). Painleve-Gullstrand, M = 1: space is flat and flows inward at
v = sqrt(2/r); light moves at 1 through it. Rays are integrated from H = |p| - v(r) p.rhat (exact null geodesics).
At r = n^2/2 (n = 4, 3, 2) the body falls at 2/n = 1/2, 2/3 and 1 times the speed of light."""
import numpy as np
from lens import *
from forms import *

FW, FH = 267.0, 180.0
S = 21.9                                   # mm per M
C = np.array([FW - 2 * S, 2 * S])          # the hole: its rim touches the right and the bottom margin
TILT = np.radians(153.0)                   # direction the body falls from
U = np.array([np.cos(TILT), np.sin(TILT)])
FAR, MID = 8.0, 4.5                        # where the first two flashes are sent; the third is sent at 2M
A = FAR - (FAR ** 1.5 - 2 ** 1.5) ** (2 / 3) # radius of the ball at 8M: when its middle crosses 2M its near end reaches r = 0
BANDS = 4                                  # the ball is cut into 4 shells of equal thickness: the same matter at every station
FINE = {FAR: (6, 3, 6, 3), MID: (4, 2, 4, 2), 2.0: (1, 1, 2, 1)} # lines in each shell, dark and light in turn; on the needle the outer dark shell is its heavy outline
OPEN = 26                                  # fronts of the first flash; each waits a fixed share longer than the one before, the last is on the horizon
STEP = {FAR: 0.065, MID: 1 / 12}        # M of light travel between neighbouring wavefronts (for FAR the first wait)
LEAF, LATE = 7, 3                          # the third flash: 7 equal steps, the last one cut into 3
PITCH = 0.48                               # the hole's rings, dead even, mm
BOLD = 0.2                                 # distance of a second pass that makes a line heavy, mm
TOUCH = 0.46                               # the rings stop one ring pitch from the centre line of what lies in front of them, mm
BAR, WEB = 6.0, 0.55                       # the path: width and spacing of its lines, mm
JOIN = 0.38                                # fronts that run together at the horizon crossing: a lesser one ends this close to a greater one, mm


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


def body(r, s=1.0, n=1441):
    """Shell s (0..1) of a ball of free dust, round at 8M, when its middle is at r. Every grain falls from rest at infinity,
    straight at r = 0, so r^(3/2) drops by the same amount for all of them and their bearings never change. Exact."""
    a = np.linspace(0, 2 * np.pi, n); q = np.column_stack([FAR + s * A * np.cos(a), s * A * np.sin(a)]); r0 = np.hypot(*q.T)
    return q / r0[:, None] * np.maximum(r0 ** 1.5 - FAR ** 1.5 + r ** 1.5, 0)[:, None] ** (2 / 3)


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


def inward(q, d):
    """Second pass beside a closed curve q, d inside it."""
    t = np.gradient(q, axis=0); n = np.column_stack([-t[:, 1], t[:, 0]]) / np.maximum(np.hypot(*t.T), 1e-12)[:, None]
    area = np.sum(q[:-1, 0] * q[1:, 1] - q[1:, 0] * q[:-1, 1])
    return q + d * np.sign(area) * n


def flanks(q):
    """A closed shell as its two sides, both running from the far end to the near end, so that each end is an exact point."""
    m = len(q) // 2
    return [q[:m + 1], q[m:][::-1]]


def piece():
    red, blue, black = [], [], []
    stations = (FAR, MID, 2.0)
    outlines = [MPath(place(body(r))) for r in stations]
    solid = lambda p: ~np.any([o.contains_points(p) for o in outlines], axis=0)
    along = lambda p: (p - C) @ U; aside = lambda p: np.abs((p - C) @ np.array([-U[1], U[0]]))
    start = float(along(outlines[2].vertices).max())               # the bar runs into the needle's blunt end and is carried on by it
    clear = lambda p: solid(p) & ~((aside(p) < BAR / 2 + TOUCH) & (along(p) > start - 6))
    cross = place(np.array([[2.0, 0.0]]))[0]; drawn = []           # where all three flashes run together
    def draw(front, keep, reach=0.0):
        x, a, ac = front; w = place(x); ok = keep
        if reach:
            tree = cKDTree(np.vstack(drawn))
            ok = lambda p: keep(p) & ((np.hypot(*(p - cross).T) > reach) | (tree.query(p)[0] > JOIN))
        new = []
        for m, pen in ((a <= -ac, red), (np.abs(a) <= ac, blue if ac else []), (a >= ac, red)):
            for q in split(w, m):
                got = [s for s in clip(q, ok, 0.05) if length([s]) > 1.0]
                if reach == np.inf: got = sorted(got, key=lambda s: length([s]))[-1:]      # one piece on each side of the needle
                new += [(pen, s) for s in got]
        for pen, s in new: pen.append(s); drawn.append(s)
    # the moments at which each flash touches the next form
    t_far, t_mid, t_in = travel(FAR, 2, -1), travel(MID, 2, -1), travel(2, 0, -1) - 0.02
    n = round(t_mid / STEP[MID]); mid = fronts(MID, t_mid * np.arange(1, n + 1) / n)
    lo, hi = 1.0001, 2.0                                       # growth of the wait, so that OPEN waits starting at STEP[FAR] add up to t_far
    for _ in range(60):
        g = (lo + hi) / 2; lo, hi = (g, hi) if STEP[FAR] * (g ** OPEN - 1) / (g - 1) < t_far else (lo, g)
    far = fronts(FAR, STEP[FAR] * (g ** np.arange(1, OPEN + 1) - 1) / (g - 1))
    last = fronts(2.0, t_in / LEAF * np.r_[np.arange(1, LEAF), LEAF - 1 + np.arange(1, LATE + 1) / LATE])
    # the second flash lies in front of the first; its rim is heavy where the first passes behind, and thins out towards the horizon
    x, a, ac = mid[-1]; w = place(x); swell = np.clip((np.hypot(*(w - cross).T) - 26) / 12, 0, 1)
    rim = inward(w, -BOLD * (swell * swell * (3 - 2 * swell))[:, None]); disc2 = MPath(rim)
    behind = lambda p: clear(p) & ~disc2.contains_points(p)
    draw(far[-1], behind); draw(mid[-1], clear); draw(last[-1], clear)                           # the greater fronts first
    for fam, keep, reach in ((mid[:-1], clear, 14.0), (last[:-1], clear, np.inf), (far[:-1], behind, 14.0)):
        for fr in fam[::-1][1::2] + fam[::-1][::2]: draw(fr, keep, reach=reach)
    for m, pen in ((a <= -ac, red), (np.abs(a) <= ac, blue), (a >= ac, red)):
        for q in split(np.column_stack([rim, swell]), m & (swell > 0)): pen += clip(q[:, :2], clear)
    # the hole: dead-even rings round r = 0; the trapped light lies in front and its last wavefront is the edge
    lobe = MPath(densify(place(last[-1][0]), 0.05))
    edge = cKDTree(np.vstack([place(body(2.0, 1.0, 40001)), densify(place(last[-1][0]), 0.05)]))
    free = lambda p: solid(p) & ~((aside(p) < BAR / 2 + 0.7) & (along(p) < 0)) & ~lobe.contains_points(p) & (edge.query(p)[0] > TOUCH)
    for r in np.arange(2 * S, 0.4, -PITCH): black += clip(circle(C, r), free)
    # the path of the fall: from the frame, behind ball and egg, into the needle, and on from r = 0 to the frame
    k = round(BAR / WEB)
    for o in np.linspace(-BAR / 2, BAR / 2, k + 1):
        line = C + o * np.array([-U[1], U[0]]) + np.array([[0.0], [400.0]]) * U
        black += [s for s in clip(line, lambda p: solid(p) & (p[:, 0] > 0) & (p[:, 1] < FH) & (along(p) > start - 12), 0.05) if length([s]) > 1]
        end = min(((FW - C[0] - o * -U[1]) / -U[0]), (C[1] + o * U[0]) / U[1])
        black.append(C + o * np.array([-U[1], U[0]]) - np.array([[0.0], [end]]) * U)
    # the body: the same four shells of matter three times
    for r in stations:
        cuts = [1.0]
        for b in range(BANDS): m = FINE[r][b]; cuts += [1 - (b + k / m) / BANDS for k in range(1, m + 1)]
        for s in cuts:
            if s < 1e-6: continue
            q = place(body(r, s, 40001)); black += flanks(q) if r == 2 else [q]
    out = place(body(2.0, 1.0, 40001)); side = np.hypot(*(out - out[::-1]).T); m = len(out) // 2     # side: width of the needle there
    near = np.arange(len(out)); near = (near > m // 2) & (near < len(out) - m // 2)
    tip = inward(out, np.where(near, np.minimum(BOLD, side / 4), BOLD)[:, None])                     # second pass, closing to the same point
    stop = m // 2 + np.argmax(side[m // 2:m] < 0.15); black += [tip[:stop], tip[::-1][:stop]]
    black += word(0.0, 0.0, 4.3)
    return {"layers": [("light the hole keeps", RED, red), ("light that gets away", BLUE, blue), ("hole and body", BLACK, black)], "bounds": (0, 0, FW, FH)}
