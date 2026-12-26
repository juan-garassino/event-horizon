"""THE WAVE THAT NEVER LANDS, round 4. One field, one wave, and the hole is what bends it.

The disk plane carries a calm sea: straight, parallel swell that parts round a clearing of radius a about the hole (ideal flow past
a disc, with circulation ``lift``). The gas then turns at the true orbital rate r^-1.5 for a time t. The depth of a disk point is
    D(r, phi) = -(r - a^2 / r) sin(phi - turn - t r^-1.5) + lift ln(r / a),
and the sheet shows the level lines of D through the exact Schwarzschild light bending. D = shore is the bold contour; it curls into the
big claw by itself. By hand: three foam fingers on the leading edge of that contour. Near them D gets the smoothest correction that makes
the drawn edge a level line, so the same swell lines run on into the fingers and turn back there.
Lengths are in M in the disk, in mm (y down) on the page."""
from lens import *
from field import *
from scipy.ndimage import map_coordinates, spline_filter, gaussian_filter1d
from scipy.interpolate import PchipInterpolator
from scipy.sparse.linalg import splu
from PIL import Image, ImageDraw

d = np.radians
P = dict(inc=57, scale=4.15, cx=116.0, cy=103.5, roll=-15.0, t=125.0, a=11.0, turn=26.0, lift=8.5, shore=.12)
W0, H0, PB, PEN = 267.0, 180.0, .52, .47

# foam fingers, in mm along the exact lip (0 where it passes x = 85): tip, its height, hook (deg); curve handles; opening (deg), handle;
# then where the finger parts from the next one: place, height, handle, turn (deg)
FINGERS = [(24, 8.6, 22, 16, 12, 32, 9, 11, -2.5, 5, 28), (49, 11, 28, 14, 17, 30, 15, 32, -2, 6, 26), (74, 12.5, 36, 16, 18, 32, 18, 55, -.5, 8.5, 18)]
FOLDS = [(6, 9), (8, 10), (12, 8)]                      # length (mm) and bend (deg) of the crease in which the next finger's edge begins, inside the wave
START, LAND = -8, 90
RED_ENDS = 22, 158                                  # degrees on the page, clockwise from the right

NQ, NP = 1601, 1441
QS, PS = np.linspace(0, 1 / 1.2, NQ), np.linspace(0, 2 * np.pi, NP)


def orbits(sub=4):
    k, u, v, out = PS[1] / sub, np.zeros(NQ), QS.copy(), [np.zeros(NQ)]
    g = lambda u: -u + 3 * u * u
    for _ in range(NP - 1):
        for _ in range(sub):
            a1, b1 = v, g(u); a2, b2 = v + k / 2 * b1, g(u + k / 2 * a1); a3, b3 = v + k / 2 * b2, g(u + k / 2 * a2)
            a4, b4 = v + k * b3, g(u + k * a3)
            u = np.clip(u + k / 6 * (a1 + 2 * a2 + 2 * a3 + a4), -3, 1.5); v = np.clip(v + k / 6 * (b1 + 2 * b2 + 2 * b3 + b4), -9, 9)
        out.append(u.copy())
    return np.array(out).T


TAB = spline_filter(orbits(), order=3)
look = lambda q, psi: map_coordinates(TAB, [q / QS[1], psi / PS[1]], order=3, mode="nearest", prefilter=False)
ease = lambda x: (lambda x: x * x * (3 - 2 * x))(np.clip(x, 0, 1))
arc = lambda c: np.r_[0, np.cumsum(np.hypot(*np.diff(c, axis=0).T))]
rot = lambda v, g: np.array([v[0] * np.cos(d(g)) - v[1] * np.sin(d(g)), v[0] * np.sin(d(g)) + v[1] * np.cos(d(g))])


def tangents(c):
    t = np.gradient(c, axis=0); return t / np.maximum(np.hypot(*t.T), 1e-9)[:, None]


def bez(p0, t0, p1, t1, n=200):
    u = np.linspace(0, 1, n)[:, None]; return (1 - u) ** 3 * p0 + 3 * u * (1 - u) ** 2 * (p0 + t0) + 3 * u * u * (1 - u) * (p1 - t1) + u ** 3 * p1


def sea(X, Y, n=0, p=P):
    """Depth of the wound sea at the point of the disk plane that each page point (mm, y down) looks at; also its radius."""
    i, c, k = d(p["inc"]), np.cos(d(p["roll"])), np.sin(d(p["roll"]))
    x, y = (X - p["cx"]) / p["scale"], (p["cy"] - Y) / p["scale"]; x, y = c * x + k * y, -k * x + c * y
    b = np.hypot(x, y) + 1e-9; ex, ey = x / b, y / b; al = np.arctan2(1 / np.tan(i), np.abs(ey) + 1e-12)
    psi = np.where(ey >= 0, np.pi - al, al) + n * np.pi; u = look(np.clip(1 / b, 0, QS[-1]), psi)
    r = np.where(u > 1e-6, 1 / np.maximum(u, 1e-6), np.nan); phi = np.arctan2(np.sin(psi) * ey * np.cos(i) - np.cos(psi) * np.sin(i), np.sin(psi) * ex)
    return -(r - p["a"] ** 2 / r) * np.sin(phi - d(p["turn"]) - p["t"] * r ** -1.5) + p["lift"] * np.log(r / p["a"]) - p["shore"], r


def shore():
    X, Y = grid((-24, -8, W0 + 24, H0 + 8), 1400); F, r = sea(X, Y); F[r < P["a"] * .985] = np.nan
    S = max(level_lines(F, X, Y, [0.0], minlen=60), key=len); S = densify(S if S[0, 1] < S[-1, 1] else S[::-1], .1)
    t = tangents(S); e = 16 + int(np.argmin((t[:-32] * t[32:]).sum(1))); i, j = e - 16, e + 16                    # the claw's end is the sharpest turn
    tip = S[e] + 1.4 * (t[i] - t[j]) / np.hypot(*(t[i] - t[j])); a, b = bez(S[i], t[i], tip, t[i] * .6, 30), bez(tip, t[j] * .6, S[j], t[j], 30)      # the claw's end, brought to one point
    return np.vstack([S[:i], a, b[1:], S[j + 1:]])


def lip(S):
    """The exact shore, with its leading edge parted into fingers. Returns whole strokes; each ends on the next one's fold."""
    t = tangents(S); N = np.column_stack([-t[:, 1], t[:, 0]]); A = arc(S); A = A - A[np.argmax((S[:, 0] < 85) & (S[:, 1] < 70))]; at = lambda s: int(np.argmin(np.abs(A - s)))
    k = at(START); cur, dr, stroke, out, hand, tips, hollows = S[k], t[k], [S[:k + 1]], [], [], [], []
    for (st, h, hook, ho, ha, op, hb, sn, hn, hi, turn), fold in zip(FINGERS, FOLDS):
        i, j = at(st), at(sn); T = S[i] + N[i] * h; g = rot(t[i], -hook); H = S[j] + N[j] * hn; dd = rot(t[j], turn)
        a, b = bez(cur, dr * ho, T, g * ha), bez(T, -rot(g, op) * hb, H, dd * (-hi if fold else hi)); stroke += [a, b[1:]]; hand += [a, b]
        cur, dr = H, dd
        if fold:                                                       # the next finger's edge starts inside the wave, as a crease
            K = H - rot(dd, fold[1]) * fold[0]; f = bez(K, rot(dd, 2 * fold[1]) * fold[0] / 3, H, dd * fold[0] / 3); out.append(np.vstack(stroke)); stroke = [f]; hand.append(f)
        tips.append(T); hollows.append(H)
    j = at(LAND); a = bez(cur, dr * 12, S[j], t[j] * 12); hand.append(a); stroke += [a[1:], S[j + 1:]]; out.append(np.vstack(stroke))
    e = int(np.argmin(np.where((A > LAND) & (A < LAND + 40), S[:, 0] * -1, 0))); return out, np.vstack(hand), out_edge(out), tips + [S[e]], hollows


def out_edge(strokes):
    """The wave's outline as one curve (folds left out), for the mask."""
    c = strokes[0]
    for q in strokes[1:]:
        k = int(np.argmin(np.hypot(*(q - c[-1]).T))); c = np.vstack([c, q[k + 1:]])
    return c


def field(C, hand, creases, s=.16, foam=.5, L=13.0, h=.25, box=(14, 6, 215, 132), steep=.70, rounds=14):
    """The exact depth, except near the fingers: there the smoothest field that is zero on the drawn edge. Where that would be steeper
    than ``steep`` (M per mm: lines closer than the pen allows) it is relaxed again with a stiffer weight, so the lines spread out."""
    X, Y = np.meshgrid(np.linspace(0, W0, int(round(W0 / h)) + 1), np.linspace(0, H0, int(round(H0 / h)) + 1)); F, _ = sea(X, Y)
    im = Image.new("1", X.shape[::-1]); ImageDraw.Draw(im).polygon([tuple(q) for q in np.vstack([C, [C[-1, 0], 900], [C[0, 0], 900]]) / h], fill=1); M = np.array(im)
    ij = np.unique(np.round(densify(hand, .1)[:, ::-1] / h).astype(int), axis=0); wall = np.zeros(M.shape, bool); wall[ij[:, 0], ij[:, 1]] = True
    for q in creases: wall |= np.hypot(X - q[0], Y - q[1]) < 1.75               # a crease ends as a free tip in a little white foam
    I, J = slice(int(box[1] / h), int(box[3] / h) + 1), slice(int(box[0] / h), int(box[2] / h) + 1)
    G, free = np.nan_to_num(F[I, J]), (M & ~wall)[I, J]; m = free.copy(); m[[0, -1]] = False; m[:, [0, -1]] = False
    w = ease((cKDTree(hand).query(np.column_stack([X[I, J][m], Y[I, J][m]]))[0] - 1) / 24)
    idx = -np.ones(m.shape, int); idx[m] = np.arange(m.sum()); a, c = np.nonzero(m); k = idx[m]; near = ((1, 0), (-1, 0), (0, 1), (0, -1))
    s = np.where(G[m] < 0, foam, s) if foam else s; lap = np.clip(sum(G[a + da, c + dc] - G[a, c] for da, dc in near), -1, 1)
    hold = w * (h / L) ** 2; B = np.where(free, G, 0.); far = cKDTree(hand).query(np.column_stack([X[I, J].ravel(), Y[I, J].ravel()]))[0].reshape(m.shape) > .8; B[far & ~free] = np.clip(G, -1, 0)[far & ~free]; K = np.ones(m.shape); loose = np.zeros(m.shape); loose[m] = np.maximum(1 - w, ease((12 - G[m]) / 5) * ease((178 - X[I, J][m]) / 25))          # also under the crest, where the lifted sheet is squeezed most
    for _ in range(rounds):
        rows, cols, vals, diag, rhs = [k], [k], [], hold.copy(), -w * lap + hold * G[m] + (1 - w) * s * h * h
        for da, dc in near:
            e = (K[a, c] + K[a + da, c + dc]) / 2; q = idx[a + da, c + dc]; ok = q >= 0; diag += e; rows.append(k[ok]); cols.append(q[ok]); vals.append(-e[ok]); rhs[~ok] += (e * B[a + da, c + dc])[~ok]
        B[m] = splu(coo_matrix((np.concatenate([diag] + vals), (np.concatenate(rows), np.concatenate(cols))), shape=(len(k),) * 2).tocsc(), permc_spec="MMD_AT_PLUS_A").solve(rhs)
        K = np.sqrt(K * (1 + loose * np.minimum(np.hypot(*np.gradient(B, h)) / steep, 4) ** 6))
    U = np.where(M, F, np.nan); U[I, J] = np.where(M[I, J], B, np.nan); return X, Y, U


TONE = PchipInterpolator([0, 12.5, 15, 17.5, 20.3, 25, 30, 35, 60, 95], [.35, .36, .60, 1.45, .56, .58, 1.0, .74, .80, .95])


def levels(U, h, top=95):
    """Depths to draw. TONE is the wanted step (M): dense band, wipe to paper, mid band, wipe, pale sea. Never closer than the pen allows
    at the tightest place of that depth."""
    g = np.hypot(*np.gradient(U, h)); bins = np.arange(0, 41, 1.); ok = np.isfinite(g)
    tight = np.array([np.percentile(g[ok & (U > v) & (U < v + 1)], 98.5) for v in bins[:-1]]); floor = lambda v: PEN * 1.02 * np.interp(v, bins[:-1] + .5, tight)
    out = [.72]
    while out[-1] < top: out.append(out[-1] + max(float(TONE(out[-1])), floor(out[-1])))
    return out


def swell(c, passes):
    """A cut-block line: added passes lie outside c, each leaving its neighbour and coming back to it on a long tangent curve.
    passes: (start, end, length of the first join, of the last), mm along c; None = the line runs off the page there."""
    c = densify(c, .2); s = arc(c); t = tangents(c); n = np.column_stack([-t[:, 1], t[:, 0]]); out, off = [], np.zeros(len(s))
    for a, b, la, lb in passes:
        up = np.ones(len(s)) * (1 if a is None else ease((s - a) / la)) * (1 if b is None else ease((b - s) / lb)); off = off + PB * up
        out += [(c + n * off[:, None])[i:j] for i, j in runs(up > .03)]
    return out


def land(x, soft):
    """x, but reaching zero on a tangent instead of at an angle."""
    return np.where(x > soft, x, (np.maximum(x, -soft) + soft) ** 2 / (4 * soft))


def second_image():
    """The same shore seen by light that went once round the hole: a crescent between its two true edges."""
    b = np.linspace(BC * 1.001, 10, 4000) * P["scale"]; th = np.arange(RED_ENDS[0], RED_ENDS[1] + .1, .5); lo, hi = [], []
    for g in th:
        F, r = sea(P["cx"] + b * np.cos(d(g)), P["cy"] + b * np.sin(d(g)), 1); ok = np.isfinite(r) & (r < 170) & (r > P["a"] * .99) & (F > 0)
        i, j = max(runs(ok), key=lambda q: q[1] - q[0]); lo.append(b[i]); hi.append(b[j - 1])
    lo, hi = gaussian_filter1d(lo, 3), gaussian_filter1d(hi, 3); w = (hi - lo) * ease((th[-1] - th) / 60) ** .75 * ease((th - th[0]) / 40) ** .6
    ring = lambda q: np.column_stack([P["cx"] + q * np.cos(d(th)), P["cy"] + q * np.sin(d(th))])
    k = len(th) // 2; edge = np.vstack([ring(lo + w), ring(lo)[::-1]]); out, step, off = [np.vstack([edge[k:], edge[1:k + 1]])], .52, .52
    while off < w.max() - .45:
        x = w - off; q = lo + land(x, .5); i, j = runs(x > -.42)[0]; out.append(ring(q)[i:j]); step *= 1.12; off += step
    return out


def outline(strokes, tips, hollows):
    """The key block: three strokes from edge to edge, each with the passes that make it swell."""
    out = list(strokes); at = lambda q, z: arc(q)[int(np.argmin(np.hypot(*(q - z).T)))]
    z, a, b, c = strokes; t1, h1, t2, h2 = at(z, tips[0]), at(a, hollows[0]), at(a, tips[1]), at(a, hollows[1])
    out += swell(z, [(None, t1 - 1.5, 0, 12), (40, t1 - 9, 22, 14), (66, t1 - 19, 22, 16), (92, t1 - 31, 22, 18), (118, t1 - 45, 22, 20)])
    out += swell(a, [(h1 + 2, t2 - 1.5, 9, 9), (h1 + 9, t2 - 8, 8, 8)]) + swell(a, [(t2 + 2, h2 - 1, 7, 7)])
    t3, h3, h2 = at(b, tips[2]), at(b, hollows[2]), at(b, hollows[1])
    out += swell(b, [(h2 + 2, t3 - 1.5, 9, 9), (h2 + 9, t3 - 8, 9, 9)]) + swell(b, [(t3 + 2, h3 - 1, 7, 7)])
    t4, h3, e = at(c, tips[3]), at(c, hollows[2]), arc(c)[-1]
    out += swell(c, [(h3 + 3, t4 - 1.5, 10, 12), (h3 + 9, t4 - 9, 12, 12)])
    out += swell(c, [(t4 + 4, None, 16, 0), (t4 + 50, e - 60, 20, 22), (t4 + 68, e - 88, 20, 22), (t4 + 86, e - 112, 20, 22), (t4 + 104, e - 136, 20, 22)])
    return out


def piece(p=P):
    sc = p["scale"]; world = lambda q: np.column_stack([(q[:, 0] - p["cx"]) / sc, (p["cy"] - q[:, 1]) / sc])
    strokes, hand, C, tips, hollows = lip(shore()); X, Y, U = field(C, hand, [q[0] for q in strokes[1:]])
    blue = [q for q in level_lines(U, X, Y, levels(U, X[0, 1]), minlen=8) if np.hypot(*(q[0] - q[-1])) > .5 or arc(q)[-1] > 40]
    black = outline(strokes, tips, hollows)
    red = second_image()
    disc = lambda far: graded_disc((p["cx"], p["cy"]), BC * sc, .461, far, (.02, .025)); far = min(np.linspace(.466, .485, 81), key=lambda f: np.ptp(disc(f)[-1][:, 0]))
    hole = disc(far)                                                                       # the darkest form: as tight as the pen allows, no open centre
    hole = [np.vstack([q[g:-1], q[:g + 1]]) for g, q in ((int(720 * (.382 * n % 1)), q) for n, q in enumerate(hole))]
    return {"layers": [("sea", BLUE, [world(q) for q in blue]), ("second image", RED, [world(q) for q in red]), ("key block and hole", BLACK, [world(q) for q in black + hole])],
            "bounds": (-p["cx"] / sc, (p["cy"] - H0) / sc, (W0 - p["cx"]) / sc, p["cy"] / sc)}
