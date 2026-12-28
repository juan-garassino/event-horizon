"""BAUHAUS FALL r10. One bundle of matter falls down one diagonal; light and hole are drawn as fields that close round it.
World unit = 1 mm on the drawing area (267 x 180, origin bottom left). Painleve-Gullstrand, M = 1: space flows inward at
v = sqrt(2/r) and light moves at 1 through it. All fields are built in the falling frame's plane q = (x outward along the fall,
y across), in M, symmetric about the fall; place() puts them on the sheet. NOTES.md says which function each family levels."""
import numpy as np
from scipy.interpolate import LinearNDInterpolator, RegularGridInterpolator
from lens import *
from field import *
from forms import *

FW, FH, S = 267.0, 180.0, 21.9             # sheet, mm per M
C = np.array([FW - 2 * S, 2 * S])          # the hole touches the right and the bottom margin
TILT = np.radians(153.0)
U = np.array([np.cos(TILT), np.sin(TILT)]); N = np.array([-U[1], U[0]])
FAR, MID = 8.0, 4.5
A = FAR - (FAR ** 1.5 - 2 ** 1.5) ** (2 / 3)   # ball radius: its near end is at r = 0 when its middle crosses 2M
STRANDS = 5                                # strands of the bundle on each side of the fall
HALO = {FAR: 0.25, MID: 0.175}              # M: thickness of the strands round ball and egg; the light leaves from this skin
GAP = 0.47                                 # no line runs closer than this beside another, mm
FRONTS = 23                                # light fronts
CELL = 0.012                               # M


def place(q): return C + S * (np.asarray(q) @ np.array([U, N]))


def body(r, s=1.0, n=1441):
    """Shell s of a ball of free dust, round at 8M, when its middle is at r: r^(3/2) falls equally for every grain. Exact."""
    a = np.linspace(0, 2 * np.pi, n); q = np.column_stack([FAR + s * A * np.cos(a), s * A * np.sin(a)]); r0 = np.hypot(*q.T)
    return q / r0[:, None] * np.maximum(r0 ** 1.5 - FAR ** 1.5 + r ** 1.5, 0)[:, None] ** (2 / 3)


def spacing(r):
    """Distance between strands, M: proportional to r far out, as grains on fixed bearings close up; floored for the pen;
    from the needle's blunt end inward it goes to zero with the needle, so the strands run onto its edge."""
    t = np.clip((r - 0.3) / 2.5, 0, 1)
    return np.hypot(0.0036 * r, 0.45 / S) * (0.02 + 0.98 * t * t * (3 - 2 * t))


def thin(lines, gap, minlen=5.0, longest=False):
    """Lines keep their true course; one that is squeezed below gap beside a line already drawn ends there, side by side, for
    good: an open line keeps only the stretch from its outer end, a loop its longest stretch."""
    kept, pool = [], []
    for q in lines:
        p = densify(q, 0.12); closed = np.hypot(*(p[0] - p[-1])) < 0.2; best = closed or longest
        if not closed and np.hypot(*(p[0] - C)) < np.hypot(*(p[-1] - C)): p = p[::-1]
        free = np.ones(len(p), bool) if not pool else cKDTree(np.vstack(pool)).query(p)[0] >= gap
        if closed and not free.all() and free.any():
            i = int(np.argmin(free)); p = np.vstack([p[i:-1], p[:i + 1]]); free = np.r_[free[i:-1], free[:i + 1]]
        new = runs(free)
        new = sorted(new, key=lambda ab: ab[0] - ab[1])[:1] if best else new[:1]
        new = [p[a:b] for a, b in new if (b - a) * 0.12 > minlen]
        kept += new; pool += new
    return kept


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


def flash(r0, X, Y, tmax):
    """Arrival time at every grid point of light that leaves the whole skin of the body at once, and whether it gets away."""
    q = body(r0, 1.0, 2401)[:-1]; t = np.roll(q, -1, 0) - np.roll(q, 1, 0); n = np.column_stack([t[:, 1], -t[:, 0]]) / np.hypot(*t.T)[:, None]
    q = q + HALO[r0] * n; P, T = rays(q, n, tmax, 60); e = np.clip(escapes(q, n), -.5, .5)
    keep = slice(None, None, 2); pts = P[:, keep].reshape(-1, 2)
    f = LinearNDInterpolator(pts, np.column_stack([np.repeat(T, P[:, keep].shape[1]), np.tile(e[keep], len(T))]))
    Z = f(X, np.abs(Y)); t = Z[..., 0]
    inside = MPath(q).contains_points(np.column_stack([X.ravel(), Y.ravel()])).reshape(X.shape)
    t[inside] = 0.0
    return np.where(np.isfinite(t), t, 9.0), np.nan_to_num(Z[..., 1]), inside


def travel(r1, r2, n=20001):
    u = np.linspace(np.sqrt(r1), np.sqrt(r2), n); f = 2 * u ** 2 / (-u - np.sqrt(2))
    return float(np.sum((f[1:] + f[:-1]) / 2 * np.diff(u)))


def softmin(a, b, w):
    m = np.minimum(a, b); return m - w * np.log(np.exp(-(a - m) / w) + np.exp(-(b - m) / w))


def light():
    """F = smooth union of the two flashes; its level lines are the fronts. Coloured by the fate of the light."""
    X, Y = grid((-0.2, -4.9, 12.2, 4.9), int(12.4 / 0.02))
    near = lambda r: body(r)[720, 0] - HALO[r]
    t1, t2 = travel(near(FAR), 2.0), travel(near(MID), 2.0)              # light time from each skin to the horizon
    T1, E1, _ = flash(FAR, X, Y, t1); T2, E2, _ = flash(MID, X, Y, t2 * 2.2)
    g = lambda k: (GROW ** k - 1) / (GROW - 1); k = np.arange(FRONTS)
    lev = FIRST + (REACH * t1 - 0.012 - FIRST) * g(k) / g(FRONTS - 1)
    start = lev[OWN - 1:OWN + 1].mean()                                  # the egg's skin sits between two levels
    G2 = start + (REACH * t1 - start) * T2 / t2
    F = softmin(T1, G2, 0.2); E = np.where(T1 < G2, E1, E2)
    lines = level_lines(F, X, Y, lev, minlen=2.0)
    fate = RegularGridInterpolator((Y[:, 0], X[0]), E, bounds_error=False, fill_value=0)
    red, blue = [], []
    for q in lines:
        q = densify(q, 0.01); s = fate(q[:, ::-1]) > 0
        i = np.argmax(s[1:] != s[:-1]) + 1 if (s[1:] != s[:-1]).any() else 0
        q = np.vstack([q[i:-1], q[:i + 1]]) if i else q; s = np.r_[s[i:-1], s[:i + 1]] if i else s
        for a, b in runs(s) + runs(~s):                          # no colour for a run too short to read
            if (b - a) * 0.01 * S < 5 and b - a < len(s): s[a:b] = ~s[a:b]
        cut = np.r_[0, np.flatnonzero(s[1:] != s[:-1]) + 1, len(q)]
        for a, b in zip(cut[:-1], cut[1:]):
            if b - a > 2: (blue if s[a] else red).append(place(q[a:min(b + 1, len(q))]))
    return red, blue

OWN, REACH, FIRST, GROW = 8, 0.775, 0.11, 1.05          # hand-set clock: the egg's light starts after OWN fronts of the ball's; when both end


def leaf(times):
    """Fronts of the flash sent from the body's middle at 2M; all stay pinned there."""
    a = np.linspace(0, 2 * np.pi, 2881); x = np.column_stack([np.full(len(a), 2.0), 0 * a]); p = np.column_stack([np.cos(a), np.sin(a)])
    P, T = rays(x, p, travel(2, 0) - 0.02, 84, 4)
    return [P[int(round(f * 84))] for f in times]


def matter():
    """Path and bodies as one function u, and its level lines. On the bare path u = |y| / spacing(r). In and round a body u follows its
    shells: u = -1/2 on the exact outline, falling to the heart along the exact shells s, rising outside with the clearance.
    Softmin (width BLEND, in strands) joins them, so the outer shells are drawn out into the path and the path opens into the shells."""
    X, Y = grid((0.02, -1.4, 12.3, 1.4), int(12.28 / CELL)); r = np.hypot(X, Y); Q = np.column_stack([X.ravel(), Y.ravel()])
    u = np.hypot(np.abs(Y) / spacing(r), 0.35) - 0.1             # rounded on the axis, so closed shells end round
    for rb, k in SHELLS.items():
        o = body(rb, 1.0, 6001); d = cKDTree(o).query(Q)[0].reshape(X.shape) / spacing(r)
        r0 = np.maximum(r ** 1.5 + FAR ** 1.5 - rb ** 1.5, 0) ** (2 / 3); s = np.hypot(X / r * r0 - FAR, Y / r * r0) / A
        u = softmin(u, np.where(s < 1, -k * (1 - np.minimum(s, 1) ** 1.35), d) - 0.5, BLEND)
    lev = sorted(np.arange(-max(SHELLS.values()), STRANDS) + 0.5, key=lambda v: abs(v + 0.4))
    out = []
    for v in lev:
        for q in level_lines(u, X, Y, [v], minlen=0.25):
            out += [place(p) for p in split(densify(q, 0.01), np.hypot(*densify(q, 0.01).T) > TIPS.get(v, 0))]
    return out

TIPS = {0.5: 1.35, 1.5: 1.8, 2.5: 2.2, 3.5: 2.55, 4.5: 2.85}     # M: where each strand runs out along the needle, by hand

SHELLS, BLEND = {FAR: 15, MID: 12, 2.0: 4}, 3.2


def throat(lobe, near=0.64, far=1.12):
    """The hole: level lines of the potential V that is 0 on the horizon and 1 on the light and matter inside it (Laplace). On the
    side away from the fall the spacing opens from near at the rim to far at r = 0; towards the entry the lines close up."""
    n = 460; X, Y = grid((-2.05, -2.05, 2.05, 2.05), n); Q = np.column_stack([X.ravel(), Y.ravel()])
    core = MPath(lobe).contains_points(Q) | MPath(body(2.0, 1.0, 6001)).contains_points(Q); core = core.reshape(X.shape)
    core |= np.hypot(X, Y) < 0.02
    V = np.zeros(X.shape); free = ~core & (np.hypot(X, Y) < 2)
    idx = -np.ones(V.shape, int); idx[free] = np.arange(free.sum()); r, c = np.nonzero(free); k = idx[r, c]
    rows, cols, vals = [k], [k], [np.full(len(k), 4.0)]
    edge = np.zeros(len(k))
    for dr, dc in ((1, 0), (-1, 0), (0, 1), (0, -1)):
        j = idx[r + dr, c + dc]; a = j >= 0; rows.append(k[a]); cols.append(j[a]); vals.append(np.full(a.sum(), -1.0)); edge += core[r + dr, c + dc]
    M = coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(len(k), len(k))).tocsc()
    V[free] = spsolve(M, edge); V[core] = 1
    x = np.arange(2.0, 0.0, -0.001); v = RegularGridInterpolator((Y[:, 0], X[0]), V)(np.column_stack([0 * x, -x])); d, stops = 0.0, []
    while True:
        d += (near + (far - near) * (d / 2) ** 1.3) / S
        if d > 2 - 1.1 * far / S: break
        stops.append(d)
    rank = lambda i: -(i + 1 & -(i + 1))                       # every 32nd line first, then every 16th ...: survivors stay even
    stops = np.array(stops)[sorted(range(len(stops)), key=rank)]
    t = np.linspace(0, 2 * np.pi, 1441); rim = 2 * np.column_stack([np.cos(t), np.sin(t)])
    lines = [rim]
    for lv in np.interp(stops, 2 - x, v): lines += level_lines(V, X, Y, [lv], minlen=0.1)
    return [place(q) for q in lines]


def title(x, y, h):
    w, gap = 0.58 * h, 0.50 * h; out = []
    for k, g in enumerate(([[(1, 1), (0, 1), (0, 0)], [(0, .5), (.82, .5)]], [[(0, 0), (.5, 1), (1, 0)]], [[(0, 1), (0, 0), (1, 0)]], [[(0, 1), (0, 0), (1, 0)]])):
        out += [np.array(p, float) * [w, h] + [x + k * (w + gap), y] for p in g]
    return out


def piece():
    red, blue = light()
    lv = leaf((1.0, .92, .82, .70, .56, .42, .30))
    inner = thin([place(q) for q in lv], GAP)
    path = thin(matter(), 0.45, minlen=6.0)
    hole = thin(throat(lv[0]), GAP, longest=True)
    return {"layers": [("light the hole keeps", RED, red + inner), ("light that gets away", BLUE, blue),
                       ("matter and hole", BLACK, hole + path + title(0, 0, 7.3))], "bounds": (0, 0, FW, FH)}
