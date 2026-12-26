"""BAUHAUS FALL r11. One stream of matter falls down one diagonal, parts round ball and egg and becomes the needle; the light is one
field that closes round the egg's own flash; the lines of the hole leave its rim like light leaving the horizon.
World unit = 1 mm on the drawing area (267 x 180, origin bottom left). Painleve-Gullstrand, M = 1: space flows inward at
v = sqrt(2/r) and light moves at 1 through it. Fields are built in the plane q = (x outward along the fall, y across), in M;
place() puts them on the sheet. NOTES.md says what is exact and what is drawn by hand."""
import numpy as np
from scipy.interpolate import LinearNDInterpolator, RegularGridInterpolator
from scipy.ndimage import gaussian_filter
from lens import *
from field import *
from forms import *

FW, FH, S = 267.0, 180.0, 21.9             # sheet, mm per M
C = np.array([FW - 2 * S, 2 * S])          # the hole touches the right and the bottom margin
TILT = np.radians(153.0)
U = np.array([np.cos(TILT), np.sin(TILT)]); N = np.array([-U[1], U[0]])
FAR, MID, NEAR = 8.0, 4.5, 2.0             # where the body is drawn: ball, egg, needle
A = FAR - (FAR ** 1.5 - 2 ** 1.5) ** (2 / 3)   # ball radius: its near end is at r = 0 when its middle crosses 2M
HALO = {FAR: 0.29, MID: 0.19}              # M: the light leaves from this far outside ball and egg
RINGS = {FAR: 18, MID: 11, NEAR: 5}        # shells drawn in each body
STRANDS = 4                                # on each side of the fall
LAND = [(3.24, 3.02), (3.2, 2.84), (3.12, 2.66), (3.04, 2.46)]     # M: where each strand starts to close on the needle, and joins it
FRONTS, EGG_FRONTS, EGG_END = 20, 5, 2.55  # light fronts of the ball; of the egg; r where the egg's last drawn front ends
SPLIT = 11                                 # how many of the ball's fronts pass before the egg's flash


def place(q): return C + S * (np.asarray(q) @ np.array([U, N]))


def ease(t): t = np.clip(t, 0, 1); return t * t * (3 - 2 * t)


def body(r, s=1.0, n=1441):
    """Shell s of a ball of free dust, round at 8M, when its middle is at r: r^(3/2) falls equally for every grain. Exact."""
    a = np.linspace(0, 2 * np.pi, n); q = np.column_stack([FAR + s * A * np.cos(a), s * A * np.sin(a)]); r0 = np.hypot(*q.T)
    return q / r0[:, None] * np.maximum(r0 ** 1.5 - FAR ** 1.5 + r ** 1.5, 0)[:, None] ** (2 / 3)


def rays(x, p, tmax, nt, sub=6):
    """Light sent from points x with covectors p (H = |p| - v p.rhat). Returns positions (nt+1, n, 2) and the times."""
    def f(x, p):
        r = np.maximum(np.hypot(*x.T), 1e-6)[:, None]; h = x / r; v = np.sqrt(2 / r); pr = (p * h).sum(1, keepdims=True)
        return p / np.hypot(*p.T)[:, None] - v * h, v / r * (p - 1.5 * pr * h)
    h = tmax / nt / sub; out = [x]
    for _ in range(nt):
        for _ in range(sub):
            k1 = f(x, p); k2 = f(x + h / 2 * k1[0], p + h / 2 * k1[1]); k3 = f(x + h / 2 * k2[0], p + h / 2 * k2[1]); k4 = f(x + h * k3[0], p + h * k3[1])
            x = x + h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]); p = p + h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        out.append(x)
    return np.array(out), np.linspace(0, tmax, nt + 1)


def escapes(x, p):
    """Signed: positive where the ray gets away. b = L / E; from outside 3M a ray is kept if it goes in with b < 3 sqrt 3."""
    r = np.hypot(*x.T); pr = (p * x).sum(1) / r; E = np.hypot(*p.T) - np.sqrt(2 / r) * pr
    b = np.abs(x[:, 0] * p[:, 1] - x[:, 1] * p[:, 0]) / E
    inward = pr - np.sqrt(2 / r) * np.hypot(*p.T) < 0      # dr/dT < 0
    return np.where(inward, b / BC - 1, 1.0 if r.min() > 3 else 1 - b / BC)


def arrival(P, val, e, X, Y):
    """Front number val[i] of fronts P (nt, n, 2) at every grid point, and whether the light there gets away."""
    f = LinearNDInterpolator(P.reshape(-1, 2), np.column_stack([np.repeat(val, P.shape[1]), np.tile(np.clip(e, -.5, .5), len(val))]))
    Z = f(X, np.abs(Y)); return np.where(np.isfinite(Z[..., 0]), Z[..., 0], val[-1]), np.nan_to_num(Z[..., 1])


def ball_flash(X, Y):
    """Flash from the ball's middle at 8M. Exact for the outermost front (1), which arrives at the horizon; the skin is front 0, and the
    fronts between pass evenly from one to the other along each ray."""
    a = np.linspace(0, 2 * np.pi, 3001)[:-1]; n = np.column_stack([np.cos(a), np.sin(a)]); q = np.array([FAR, 0.0]) + 1e-3 * n
    skin = np.array([FAR, 0.0]) + (A + HALO[FAR]) * n; last = rays(q, n, travel(FAR, 2.0), 60)[0][-1]
    v = np.linspace(0, 1.12, 57); F, E = arrival(skin + v[:, None, None] * (last - skin), v, escapes(q, n), X, Y)
    F[np.hypot(X - FAR, Y) < A + HALO[FAR]] = 0; return F, E


def egg_flash(X, Y, tmax):
    """Exact arrival time of light that leaves the whole skin of the egg at once."""
    q = body(MID, 1.0, 1201)[:-1]; t = np.roll(q, -1, 0) - np.roll(q, 1, 0); n = np.column_stack([t[:, 1], -t[:, 0]]) / np.hypot(*t.T)[:, None]
    q = q + HALO[MID] * n; P, T = rays(q, n, tmax, 60); F, E = arrival(P, T, escapes(q, n), X, Y)
    F[MPath(q).contains_points(np.column_stack([X.ravel(), Y.ravel()])).reshape(X.shape)] = 0; return F, E


def travel(r1, r2, n=20001):
    u = np.linspace(np.sqrt(r1), np.sqrt(r2), n); f = 2 * u ** 2 / (-u - np.sqrt(2))
    return float(np.sum((f[1:] + f[:-1]) / 2 * np.diff(u)))


def softmin(a, b, w):
    m = np.minimum(a, b); return m - w * np.log(np.exp(-(a - m) / w) + np.exp(-(b - m) / w))


def bodies():
    """Exact shells of the falling ball, closed and nested. Ring spacing opens from the skin to the heart."""
    out = []
    for r, n in RINGS.items():
        t = np.arange(n) / n; s = 1 - (0.6 * t + 0.4 * t * t) if r != NEAR else 1 - t
        out += [place(body(r, k)) for k in s]
    return out


def stream():
    """The path: level lines of u, which counts strands from the axis. On the bare path u = |y| / spacing; beside a body u counts the
    clearance from its exact outline; a soft minimum joins the two, so the strands part and close again. At the far end the pairs
    close to a point; at the needle each strand comes down onto the outline and joins it tangentially."""
    X, Y = grid((1.7, -1.5, 11.7, 1.5), 1300); Q = np.column_stack([X.ravel(), Y.ravel()])
    sp = (0.62 + 0.42 * (1 - np.exp(-np.clip(X - 3.3, 0, 9) / 1.2))) / S
    u = np.hypot(Y / sp, 0.2) + (STRANDS - 0.5) * np.clip((X - 9.0) / (11.42 - 9.0), 0, None) ** 3.6
    for rb, clear in ((FAR, 1.0), (MID, 0.85), (NEAR, 0.62)):
        o = body(rb, 1.0, 6001); d = cKDTree(o).query(Q)[0].reshape(X.shape)
        d[MPath(o[::6]).contains_points(Q).reshape(X.shape)] *= -1
        u = softmin(u, (d - clear / S) / (0.66 / S) + 0.5, 2.8)
    o = body(NEAR, 1.0, 20001); tree = cKDTree(o); out = []
    for k in range(STRANDS):
        a, b = LAND[k]
        for q in level_lines(u, X, Y, [k + 0.5], minlen=1.0):
            q = densify(q, 0.005)
            for i, j in runs(q[:, 0] > b):
                p = q[i:j]; near = o[tree.query(p)[1]]; w = ease((p[:, 0] - b) / (a - b))[:, None]
                out.append(place(np.where(p[:, :1] < a, near + (p - near) * w, p)))
    return out


def relax(T, F, fixed):
    """F on the fixed cells; elsewhere T plus the smoothest change that fits (Laplace)."""
    D = np.where(fixed, F - T, 0.0); idx = -np.ones(F.shape, int); free = ~fixed; idx[free] = np.arange(free.sum()); r, c = np.nonzero(free); k = idx[r, c]
    rows, cols, vals, rhs = [k], [k], [np.full(len(k), 4.0)], np.zeros(len(k))
    for dr, dc in ((1, 0), (-1, 0), (0, 1), (0, -1)):
        j = idx[r + dr, c + dc]; a = j >= 0; rows.append(k[a]); cols.append(j[a]); vals.append(np.full(a.sum(), -1.0))
        rhs[~a] += D[(r + dr)[~a], (c + dc)[~a]]
    D[free] = spsolve(coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(len(k), len(k))).tocsc(), rhs)
    return T + D


def light():
    """The ball's fronts are level lines of the front number T1. T1 is bent (Laplace) so that one of the egg's own fronts
    is itself a level: the ball's fronts part round the egg's flash and close behind. The outermost front is untouched. Inside: the egg's true fronts."""
    X, Y = grid((-0.2, -4.9, 12.2, 4.9), 620)
    t2 = travel(body(MID)[720, 0] - HALO[MID], EGG_END); T1, E1 = ball_flash(X, Y); T2, E2 = egg_flash(X, Y, t2 * 1.3)
    lev = np.linspace(0.02, 0.995, FRONTS); egg = T2 <= t2; F = T1.copy(); F[egg] = lev[SPLIT - 1:SPLIT + 1].mean()
    F = relax(T1, F, (T1 >= 1) | (T1 <= 0) | egg)
    red, blue = [], []
    for f, e, lv in ((F, E1, lev[:-1]), (T1, E1, lev[-1:]), (T2, E2, t2 * np.linspace(0.02, 0.88, EGG_FRONTS))):
        fate = RegularGridInterpolator((Y[:, 0], X[0]), e, bounds_error=False, fill_value=0)
        for q in level_lines(f, X, Y, lv, minlen=2.0):
            q = densify(q, 0.01); s = fate(q[:, ::-1]) > 0
            i = np.argmax(s[1:] != s[:-1]) + 1 if (s[1:] != s[:-1]).any() else 0
            q = np.vstack([q[i:-1], q[:i + 1]]) if i else q; s = np.r_[s[i:-1], s[:i + 1]] if i else s
            for a, b in runs(s) + runs(~s):                          # no colour for a run too short to read
                if (b - a) * 0.01 * S < 5 and b - a < len(s): s[a:b] = ~s[a:b]
            cut = np.r_[0, np.flatnonzero(s[1:] != s[:-1]) + 1, len(q)]
            for a, b in zip(cut[:-1], cut[1:]):
                if b - a > 2: (blue if s[a] else red).append(place(q[a:min(b + 1, len(q))]))
    return red, blue


def leaf(times):
    """Fronts of the flash sent from the body's middle at 2M; all stay pinned there."""
    a = np.linspace(0, 2 * np.pi, 2881); x = np.column_stack([np.full(len(a), 2.0), 0 * a]); p = np.column_stack([np.cos(a), np.sin(a)])
    P, T = rays(x, p, travel(2, 0) - 0.02, 84, 4)
    return [P[int(round(f * 84))] for f in times]


ROUND = 1.7                                # M: no line of the hole is flatter than this radius


def throat(lobe, near=0.54, far=1.5, clear=1.6):
    """The hole. Its lines ring the light and matter inside it; the spacing opens steadily from near at the rim to far at r = 0. Towards the
    entry there is no room for them, so one after another they come out to the rim and join it tangentially (over the depth w)."""
    X, Y = grid((-2.1, -2.1, 2.1, 2.1), 900); Q = np.column_stack([X.ravel(), Y.ravel()])
    lobe = np.vstack([lobe[::6], [[0, 0]]]); a = np.linspace(0, 2 * np.pi, 361)[:-1]; mid = np.array([1.0, 0.0]); K = []
    for h in np.column_stack([np.cos(a), np.sin(a)]):         # K: middles of the discs of radius ROUND that hold the lobe
        lo, hi = 0.0, ROUND
        for _ in range(30): m = (lo + hi) / 2; lo, hi = (m, hi) if np.hypot(*(lobe - mid - m * h).T).max() <= ROUND else (lo, m)
        K.append(mid + lo * h)
    D = np.max([np.hypot(X - x, Y - y) for x, y in K], axis=0) * S - ROUND * S       # distance from what all those discs share
    D = gaussian_filter(D, 1.8 / S / (X[0, 1] - X[0, 0]))
    t = np.linspace(0, 2 * np.pi, 1441); out = [place(2 * np.column_stack([np.cos(t), np.sin(t)]))]
    full = 2 * S; d, stops = 0.0, []                              # depth below the rim on the far side
    while True:
        d += near + (far - near) * (d / full) ** 1.5
        if d > full - clear: break
        stops.append(full - d)
    for v, q in [(v, q) for v in stops for q in level_lines(D, X, Y, [v], minlen=0.3)]:
        w = 0.35 + 2.85 * (1 - v / full) ** 1.5; depth = 2 * S - np.hypot(*q.T) * S
        for a, b in runs(depth > -w):
            p, e = q[a:b], depth[a:b]; e = np.where(e < w, (e + w) ** 2 / (4 * w), e)
            out.append(place(p / np.hypot(*p.T)[:, None] * ((2 * S - e) / S)[:, None]))
    return out


def title(x, y, h=7.5, w=4.5, gap=3.9):
    a = 2 * np.sqrt(8.0 ** 2 - h ** 2); out = []             # strokes in whole half-millimetres, so the corners stay sharp
    for wide, g in ((w, [[(1, 1), (0, 1), (0, 0)], [(0, .5), (.8, .5)]]), (a, [[(0, 0), (.5, 1), (1, 0)]]), (w, [[(0, 1), (0, 0), (1, 0)]]), (w, [[(0, 1), (0, 0), (1, 0)]])):
        out += [np.array(p, float) * [wide, h] + [x, y] for p in g]; x += wide + gap
    return out


def pinned(lines, gap=0.14):
    """The third flash is sent at 2M, so its fronts all share that point. Nearing it they run together; each stops where it lies on
    the next one out."""
    out = [lines[0]]
    for q in lines[1:]:
        p = densify(q, 0.1); free = cKDTree(np.vstack([densify(o, 0.1) for o in out])).query(p)[0] > gap
        i = int(np.argmin(free)); p = np.vstack([p[i:-1], p[:i + 1]]); free = np.r_[free[i:-1], free[:i + 1]]
        out += [p[a:b] for a, b in runs(free) if (b - a) * 0.1 > 6]
    return out


def piece():
    red, blue = light()
    lv = leaf((1.0, .87, .73, .58, .42))
    return {"layers": [("light the hole keeps", RED, red + pinned([place(q) for q in lv])), ("light that gets away", BLUE, blue),
                       ("matter and hole", BLACK, throat(lv[0]) + stream() + bodies() + title(0, 0))], "bounds": (0, 0, FW, FH)}
