"""THE WAVE THAT NEVER LANDS, round 6. One field, one wave, one lip that rolls over and closes into its tube.

The disk plane carries a calm sea with a straight shore and one smooth round bay, where the hole is. Every ring of gas then turns at its
true orbital rate r^-1.5 for a time t. In the unturned frame, x = r cos(phi - turn - t r^-1.5), y = r sin(phi - turn - t r^-1.5), the depth is
    D = level - y - bay exp(-((x - bx)^2 + (y - by)^2) / 2 s^2),
and the sheet shows it through the exact Schwarzschild light bending. D = 0 is the bold shore. The inner rings turn faster,
so the edge of the bay is drawn out into one long tapering lip: the crest is that contour. Between the contour and the ridge the lines are level
lines of a drawn height V (shade, carve): D bent smoothly so lines gather on the breaking side, reach the tip and open white channels.
Lengths are in M in the disk, in mm (y down) on the page."""
from lens import *
from field import *
from scipy.ndimage import distance_transform_edt, gaussian_filter, map_coordinates, spline_filter, gaussian_filter1d
from scipy.interpolate import PchipInterpolator
from scipy.spatial import cKDTree

d = np.radians
P = dict(inc=50, scale=3.4, cx=108.0, cy=92.0, roll=-2.5, t=400.0, turn=-38.0, bay=16.3, s=19.4, bx=-4.9, by=-10.1, level=0.0)
W0, H0, PB, PEN = 267.0, 180.0, .50, .475
BANK = dict(start=(150, 10), width=6.5, slope=1.62)       # the breaking side, from here round to the tip: spread (mm), least slope at the contour (M/mm)
LIP = [0, 8, 20, 34, 50], [0, 1.0, 1.45, 2.3, 3.4]        # height of the lip's middle line at these distances (mm) from the tip, in units of the first level
# white channels: level, from, to (mm on the page), half width in depth, strength
CHANNELS = [(4.3, (108, 14), (225, 50), 2.1, .94), (12.8, (112, 24), (240, 78), 1.85, .92), (5.5, (150, 48), (170, 152), 1.9, .92)]
RED_ENDS = 7, 165                                  # degrees on the page, clockwise from the right: where the second image is drawn
# wanted step in depth (M) at each depth: dense band, wipe to paper, mid band, wipe, pale sea
TONE = PchipInterpolator([0, 13, 16, 18.5, 21.5, 27, 32, 36, 60, 110], [.36, .40, .70, 1.6, .62, .62, 1.05, .78, .85, 1.0])

NQ, NP = 1601, 1441
QS, PS = np.linspace(0, 1 / 1.2, NQ), np.linspace(0, 2 * np.pi, NP)


def orbits(sub=4):
    """u(psi) = 1/r along every light ray that reaches the eye with 1/b = q: u'' = 3u^2 - u."""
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


def disk(X, Y, n=0, p=P):
    """The disk point (r, phi) that each page point (mm, y down) looks at; n = 1: by light that went once round the hole."""
    i, c, k = d(p["inc"]), np.cos(d(p["roll"])), np.sin(d(p["roll"]))
    x, y = (X - p["cx"]) / p["scale"], (p["cy"] - Y) / p["scale"]; x, y = c * x + k * y, -k * x + c * y
    b = np.hypot(x, y) + 1e-9; ex, ey = x / b, y / b; al = np.arctan2(1 / np.tan(i), np.abs(ey) + 1e-12)
    psi = np.where(ey >= 0, np.pi - al, al) + n * np.pi; u = look(np.clip(1 / b, 0, QS[-1]), psi)
    r = np.where((u > 1e-6) & (b > BC * (1 if n else 1.03)), 1 / np.maximum(u, 1e-6), np.nan)
    return r, np.arctan2(np.sin(psi) * ey * np.cos(i) - np.cos(psi) * np.sin(i), np.sin(psi) * ex)


def sea(X, Y, n=0, p=P):
    """Depth D of the turned sea at that disk point, and its radius."""
    r, phi = disk(X, Y, n, p); a = phi - d(p["turn"]) - p["t"] * r ** -1.5; x, y = r * np.cos(a), r * np.sin(a)
    return p["level"] - y - p["bay"] * np.exp(-((x - p["bx"]) ** 2 + (y - p["by"]) ** 2) / 2 / p["s"] ** 2), r


def levels(U, h, top=110):
    """Depths to draw: TONE, but never closer on the page than the pen allows at the tightest place of that depth."""
    g = np.hypot(*np.gradient(U, h)); bins = np.arange(0, top + 1, 1.); ok = np.isfinite(g)
    tight = np.array([np.percentile(q, 97) if len(q := g[ok & (U > v) & (U < v + 1)]) > 9 else 0 for v in bins[:-1]]); tight = gaussian_filter1d(tight, 1.2)
    floor = lambda v: PEN * np.interp(v, bins[:-1] + .5, tight); out = [1.1 * floor(0)]
    while out[-1] < min(top, np.nanmax(U)): out.append(out[-1] + max(float(TONE(out[-1])), floor(out[-1])))
    return out


def swell(c, passes):
    """A cut-block line: added passes lie outside c, each leaving its neighbour and coming back to it on a long tangent curve.
    passes: (start, end, length of the first join, of the last), mm along c; None = the line runs off the page there."""
    c = densify(c, .2); s = arc(c); t = np.gradient(c, axis=0); t /= np.maximum(np.hypot(*t.T), 1e-9)[:, None]; n = np.column_stack([t[:, 1], -t[:, 0]])
    out, off = [], np.zeros(len(s))
    for a, b, la, lb in passes:
        up = np.ones(len(s)) * (1 if a is None else ease((s - a) / la)) * (1 if b is None else ease((b - s) / lb)); off = off + PB * up
        out += [(c + n * off[:, None])[i:j] for i, j in runs(up > .03)]
    return out


def outline(S):
    """The shore as one unbroken stroke from the left frame round the lip to the right frame, and the passes that make it swell."""
    S = point(S); s = arc(S); tip = s[tip_of(S)]; e = s[-1]
    lower = [(None, tip - 30, 0, 19)] + [(45 + 24 * n, tip - 56 - 18 * n, 19, 19) for n in range(4)]
    upper = [(tip + 20, None, 19, 0)] + [(tip + 42 + 14 * n, e - 14 - 24 * n, 19, 19) for n in range(4)]
    return [S] + swell(S, lower) + swell(S, upper)


def point(S, L=24.0):
    """The last L mm of the lip: both sides lean towards the middle line and meet on one tangent at the tip."""
    S = densify(S, .1); t = tip_of(S); m = np.arange(0, int(L / .1)); a, b = S[t - m], S[t + m]; mid = (a + b) / 2
    k = np.sin(np.pi / 2 * m / m[-1])[:, None]; S = S.copy(); S[t - m] = mid + (a - mid) * k; S[t + m] = mid + (b - mid) * k
    return S


def near(q, X, Y, reach):
    """Page points within reach of curve q: their mask, distance to q, and the index of the nearest point of q."""
    lo, hi = q.min(0) - reach, q.max(0) + reach; box = (X > lo[0]) & (X < hi[0]) & (Y > lo[1]) & (Y < hi[1])
    dist, n = cKDTree(q).query(np.column_stack([X[box], Y[box]]), workers=1); return box, dist, n


def shade(D, X, Y, S, first):
    """The drawn height V: depth D, made steeper beside the outer contour from the top of the crest to the tip of the lip, so that the lines
    gather against that contour, and follow the lip almost to its end. V = 0 is still exactly D = 0. first: the first level drawn."""
    h = X[0, 1] - X[0, 0]; at = lambda A, c: map_coordinates(A, [c[:, 1] / h, c[:, 0] / h], order=1, mode="nearest")
    tip = tip_of(S); q = S[tip:tip + int(np.argmin(np.hypot(*(S[tip:] - BANK["start"]).T)))]; s = arc(q)
    m = np.arange(len(q)); mid = (q + S[tip - np.minimum(m, tip)]) / 2
    gy, gx = np.gradient(D, h); g = gaussian_filter1d(at(np.hypot(gx, gy), q), 40)
    crest = np.maximum(BANK["slope"] / g, 1); lip = first * np.interp(s, *LIP) / np.maximum(at(D, mid), .02)
    f = ease((s - 34) / 20); gain = np.where(s < 60, gaussian_filter1d(np.maximum(lip, 1) * (1 - f) + crest * f, 12), crest) - 1
    box, dist, n = near(q, X, Y, 25); V = D.copy(); V[box] *= 1 + gain[n] * ease((s[-1] - s[n]) / 60) * np.exp(-(dist / BANK["width"]) ** 2)
    round_ = gaussian_filter(np.nan_to_num(V), 1.0 / h)                       # the turns of the lines on the ridge, rounded like a gouge cut
    far = distance_transform_edt(np.isfinite(V)) * h
    edge = np.minimum.reduce([X, W0 - X, Y, H0 - Y])                          # but not at the frame, where the filter has nothing beyond
    return V + (np.nan_to_num(round_) - V) * ease((V - 3) / 3) * ease((far - 4) / 4) * ease((edge - 3) / 8)


def carve(V, X, Y, lv):
    """White channels as a woodcutter leaves them: lines on both sides of one level lean apart over a stretch of its length and close again."""
    out = V.copy()
    for v, a, b, w, k in CHANNELS:
        j = int(np.argmin(np.abs(np.array(lv) - v))); v0 = (lv[j] + lv[j + 1]) / 2
        q, i0, i1 = min(((c, *(int(np.argmin(np.hypot(*(c - e).T))) for e in (a, b))) for c in level_lines(V, X, Y, [v0], minlen=30)),
                        key=lambda z: np.hypot(*(z[0][z[1]] - a)) + np.hypot(*(z[0][z[2]] - b)))
        q = q[min(i0, i1):max(i0, i1) + 1]; s = arc(q) / arc(q)[-1]
        box, dist, n = near(q, X, Y, 16)
        win = np.sin(np.pi * s[n]) ** 1.5 * np.exp(-(dist / 9) ** 4); x = (V[box] - v0) / w
        out[box] -= k * w * win * x * np.exp(-x * x / 2)
    return out


def tip_of(S):
    """The end of the lip: the sharpest turn of the shore."""
    q = densify(S, .1); t = np.gradient(q, axis=0); t /= np.hypot(*t.T)[:, None]; k = 15 + int(np.argmin((t[:-30] * t[30:]).sum(1)))
    return int(np.argmin(np.hypot(*(S - q[k]).T)))


def land(x, soft):
    """x, but reaching zero on a tangent instead of at an angle."""
    return np.where(x > soft, x, (np.maximum(x, -soft) + soft) ** 2 / (4 * soft))


def second_image():
    """The same wave seen by light that went once round the hole: a crescent on its true inner edge, its width the true width times a taper
    that puts the weight on the approaching (left) side and lets one long tail run out on the right."""
    b = np.linspace(BC * 1.001, 10, 4000) * P["scale"]; th = np.arange(RED_ENDS[0], RED_ENDS[1] + .1, .5); lo, hi = [], []
    for g in th:
        F, r = sea(P["cx"] + b * np.cos(d(g)), P["cy"] + b * np.sin(d(g)), 1); ok = np.isfinite(r) & (r < 170) & (F > 0)
        i, j = max(runs(ok), key=lambda q: q[1] - q[0]) if ok.any() else (0, 1); lo.append(b[i]); hi.append(b[j - 1])
    lo, hi = gaussian_filter1d(lo, 6), gaussian_filter1d(hi, 6)
    w = (hi - lo) * 1.95 * ease((th[-1] - th) / 42) ** .8 * ease((th - th[0]) / 125) ** 1.1
    ring = lambda q: np.column_stack([P["cx"] + q * np.cos(d(th)), P["cy"] + q * np.sin(d(th))])
    k = int(np.argmax(w)); edge = np.vstack([ring(lo + w), ring(lo)[::-1]]); out, step, off = [np.vstack([edge[k:], edge[1:k + 1]])], .48, .48
    while off < w.max() - .4:
        x = w - off; q = lo + np.maximum(land(x, .3), .02); i, j = runs(x > -.1)[0]; out.append(ring(q)[i:j]); off += step
    return out


def hole():
    """The dark disc: rings 0.48 mm apart on the side they crowd to, opening steadily to a small smooth ring whose centre lies up and left."""
    R, c, f = BC * P["scale"], np.array([P["cx"], P["cy"]]), np.array([-1.7, -1.9]); lean = 1 - np.hypot(*f) / R; r, out = R, []
    while r > .45:
        t = np.linspace(0, 2 * np.pi, max(int(r * 40), 90)) + 2.4 * len(out); k = 1 - r / R
        out.append(c + f * k + r * np.column_stack([np.cos(t), np.sin(t)])); r -= (.472 + .15 * k) / lean
    return out


def field(h=.12):
    X, Y = np.meshgrid(np.linspace(0, W0, int(round(W0 / h)) + 1), np.linspace(0, H0, int(round(H0 / h)) + 1)); return X, Y, sea(X, Y)[0]


def shore():
    X, Y = grid((-6, -6, W0 + 6, H0 + 6), 3000); F, _ = sea(X, Y); S = densify(max(level_lines(F, X, Y, [0.0], minlen=60), key=len), .15)
    return S if S[0, 0] < S[-1, 0] else S[::-1]


def piece(p=P):
    sc = p["scale"]; world = lambda q: np.column_stack([(q[:, 0] - p["cx"]) / sc, (p["cy"] - q[:, 1]) / sc])
    X, Y, U = field(); S = shore(); lv = levels(np.where(U > 0, U, np.nan), X[0, 1]); V = shade(U, X, Y, S, lv[0])
    blue = level_lines(carve(V, X, Y, lv), X, Y, lv, minlen=25)
    blue = [q for q in blue if not (q[:, 0].max() < 75 and q[:, 1].min() > H0 - 9)]      # no slivers in the lower left corner
    return {"layers": [("sea", BLUE, [world(q) for q in blue]), ("second image", RED, [world(q) for q in second_image()]),
                       ("shore and hole", BLACK, [world(q) for q in outline(S) + hole()])],
            "bounds": (-p["cx"] / sc, (p["cy"] - H0) / sc, (W0 - p["cx"]) / sc, p["cy"] / sc)}
