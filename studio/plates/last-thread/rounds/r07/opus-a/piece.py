"""THREAD r07 opus-a, "The last thread": the striped body of r06, drawn out form after form into one black line that leaves the sheet.

Inside the hole r is the time and space is a tube. Lay every moment of one comoving piece of space, t = -T..T, on one axis
at one true scale: hoop radius r = 1 + cos(eta), distance along the axis x = T tan(eta/2), so r(x) = 2 T^2 / (T^2 + x^2).
eta = 0 is the horizon (widest hoop), eta = pi the last moment (r = 0: a line without end).
Five pieces of space (SHELLS) stand on the same axis and share the horizon hoop, each slimmer than the one around it. The four long
ones are cut open (far wall only, up to their own outline). The shortest is whole: disc, shoulder, thread.
Skin: light sent one way round, phi + eta = const, in equal sheaves, inked and bare. The edges of the sheaves are exact rays.
Red: one sheaf, followed from the horizon hoop on the far side of the body (starts at the right, behind the thread) to the near side
of the thread: its whole half turn is on the sheet. It ends where the body closes over it.
The thread is drawn at its true girth: its strands are the same rays, squeezed, and they merge until one is left.

Method: the sheet is ray cast (which surface, which place on it); outlines and rays are exact curves, kept where they are what
the viewer sees; tone lines are level curves of the distance to a sheaf's edge, and end on the ink they meet.
"""
import numpy as np
from contourpy import contour_generator
from scipy.ndimage import distance_transform_edt as edt, gaussian_filter1d
from lens import *

MM, VIEW, TILT = 72.0, 44.0, 12.0          # mm per M; lean of the tail to the viewer; axis angle on the sheet (degrees)
CX, CY = 0.285, 0.43                       # centre of the horizon hoop in the frame
RES, PAD = 0.14, 5.0                       # mm: raster cell; how far the raster goes on outside the frame
TOUCH = 0.30                               # mm: a line this close to a drawn line has met it (the pen is 0.3 wide), and ends
TIP = 0.375                                # mm: a tone line that arrives at a very small angle ends here, its ink touching the other's
HALO = 0.95                                # mm: what a nearer form hides stops this far from its outline
CHANNEL = (0.45, 1.25)                     # mm: the same for the thread: at the shoulder, and from 45 mm further on
LIFT = 10.0                                # mm of extra distance for 1 M along the axis, to tell two passages of one ray apart
TAIL = 0.40                                # M along the axis: beyond this the body is the drawn-out tail
A0 = 45.0                                  # mm along the axis: from here on the tail is drawn as strands
LIP = 1.0                                  # M along the axis: nearer to the hoop the sleeve shows only as a thin lip round the body, left bare
PITCHES = [0.47, 0.48, 0.52, 0.57, 0.60]   # mm between strands where the body is 1.7, 3, 5, 8, 12 mm wide
CLOSE = 1.70                               # mm: where the body is this narrow it closes over the red
HOLD = 2.50                                # mm: where the body is this narrow, no black strand leaves any more until their ink has closed
SHUT = 0.30                                # mm: then one leaves only if the others, spread over the whole width, still touch (this far apart)
BESIDE = 2.4                               # mm: a tone line runs no longer than this beside the edge it ends on
PEN = 0.30                                 # mm
RED = RED
#         T   sheaves inked  phase (in sheaves; None: set in piece())  mm between the tone lines
SHELLS = [(0.175, 18, 0.72, None, 0.56), (0.75, 4, 0.36, None, 0.60), (1.65, 8, 0.62, 0.20, 0.68), (3.2, 11, 0.72, 0.72, 0.76), (9.0, 12, 0.74, 0.02, 0.84)]
RED_SHEAF = 5                              # leaves the hoop at 190 to 204 degrees: the far side, just under the axis

BW, BH = 267 / MM, 180 / MM
BOUNDS = (-CX * BW, -CY * BH, (1 - CX) * BW, (1 - CY) * BH)
C, S = np.cos(np.radians(VIEW)), np.sin(np.radians(VIEW))
CT, ST = np.cos(np.radians(TILT)), np.sin(np.radians(TILT))
LO, HI = np.array(BOUNDS[:2]) * MM, np.array(BOUNDS[2:]) * MM                 # the frame, paper mm, origin at the horizon hoop
XS, YS = np.arange(LO[0] - PAD, HI[0] + PAD, RES), np.arange(LO[1] - PAD, HI[1] + PAD, RES)
_x, _y = np.meshgrid(XS / MM, YS / MM)
U, V = _x * CT + _y * ST, -_x * ST + _y * CT                                  # along and across the axis on paper


def prof(x, T): return 2 * T * T / (T * T + x * x)
def slope(x, T): return -4 * T * T * x / (T * T + x * x) ** 2
def cell(q): return ((q[:, 1] - YS[0]) / RES).round().astype(int).clip(0, len(YS) - 1), ((q[:, 0] - XS[0]) / RES).round().astype(int).clip(0, len(XS) - 1)
def inside(q, pad=0.0): return ((q >= LO - pad) & (q <= HI + pad)).all(1)
def on_sheet(a, v): return np.column_stack([a * CT - v * ST, a * ST + v * CT])
def on_axis(q): return q[:, 0] * CT + q[:, 1] * ST, -q[:, 0] * ST + q[:, 1] * CT
def smooth(s): s = np.clip(s, 0, 1); return s * s * (3 - 2 * s)


def paper(x, r, phi):
    """Point of a hoop on the sheet (mm), its place (along, across) the axis there, and its nearness to the viewer (M)."""
    w = r * np.cos(phi); u, v = (x * C - w * S) * MM, r * np.sin(phi) * MM
    return np.column_stack([u * CT - v * ST, u * ST + v * CT]), np.column_stack([u, v]), x * S + w * C


def cast(T, front, n):
    """Nearness d of the first wall met by each line of sight (front), or of the last one (far wall). NaN where there is none.
    A line of sight is followed by its place x along the axis: d = (x - U C) / S. Two sets of steps: fine near the horizon hoop (thin rim
    of the disc) and fine where the line passes the axis (thin thread)."""
    u, v2, best = U.astype(np.float32), (V * V).astype(np.float32), None
    f = lambda x: ((x * C - u) / S) ** 2 + v2 - (2 * T * T / (T * T + x * x)) ** 2
    g = np.unique(np.r_[np.sinh(np.linspace(-5, 5, n)) * 9 * S / np.sinh(5), np.linspace(-9, 9, n // 2)])[::-1].astype(np.float32)
    for grid, base in ((g, u / C), (0.03 * np.sinh(np.linspace(-6.4, 6.4, 2 * n))[::-1].astype(np.float32), None)):
        lo = np.full(U.shape, np.nan, np.float32); hi = lo.copy(); at = lambda c: c if base is None else base + c; p = f(at(grid[0]))
        for a, b in zip(grid[:-1], grid[1:]):
            q = f(at(b)); m = ((p > 0) & (q <= 0) & np.isnan(lo)) if front else ((p <= 0) & (q > 0))
            lo[m], hi[m] = (a, b) if base is None else (base[m] + a, base[m] + b); p = q
        ok = np.isfinite(lo); a, b, uu, vv = (z[ok].astype(float) for z in (lo, hi, U, V * V)); s = 1 if front else -1
        for _ in range(24):
            c = 0.5 * (a + b); out = s * (((c * C - uu) / S) ** 2 + vv - (2 * T * T / (T * T + c * c)) ** 2) > 0; a, b = np.where(out, c, a), np.where(out, b, c)
        x = np.full(U.shape, np.nan); x[ok] = 0.5 * (a + b); best = x if best is None else (np.fmax if front else np.fmin)(best, x)
    return (best - U * C) / S


def ray(phi0, T, walls):
    """One light ray, phi = phi0 - eta, on paper. Kept: the side of the surface that is shown, also where something hides it."""
    e = np.unique(np.r_[np.linspace(0 if not walls else -2.2, np.pi - 1e-3, 9000), np.pi - np.geomspace(1e-3, 1.2, 9000)])
    x, r = T * np.tan(e / 2), 1 + np.cos(e); q, uv, d = paper(x, r, phi0 - e)
    face = np.cos(phi0 - e) * C - slope(x, T) * S; ok = (face < 0 if walls else face > 0) & inside(q, 60)
    return q, uv, d, ok, x, phi0 - e


class Ink:
    def __init__(self): self.pts, self.tree = [], None
    def add(self, qs):
        qs = [densify(q, 0.07) for q in qs if len(q) > 1]
        if qs: self.pts += qs; self.tree = cKDTree(np.vstack(self.pts))
    def dist(self, q): return np.minimum(self.tree.query(q, distance_upper_bound=2.0)[0], 2.0)
    def far(self, q, touch): return self.dist(q) > touch


def pieces(q, ok, shortest):
    """Runs of ok along q; breaks shorter than 0.4 mm are raster noise and are closed."""
    ok = ok.copy(); s = np.r_[0, np.cumsum(np.hypot(*np.diff(q, axis=0).T))]
    for a, b in runs(~ok):
        if a > 0 and b < len(ok) and s[b] - s[a - 1] < 0.4: ok[a:b] = True
    return [q[a:b] for a, b in runs(ok) if b - a > 2 and s[b - 1] - s[a] > shortest]


def settle(q, ink, clear):
    """End a tone line on the ink it runs into: buried in it when it arrives steeply, just touching it when it arrives at a small angle."""
    d = ink.dist(q); parts = [(i, j) for i, j in runs(d > 0.10)]
    if not parts: return None
    i, j = max(parts, key=lambda z: z[1] - z[0]); q, d = q[i:j], d[i:j]; n = len(q)
    if n < 10: return None
    for end in (0, 1):
        dd = d[::-1] if end else d; near = np.flatnonzero(dd[:int(6 / 0.1)] > 0.45)
        if len(near) == 0 or near[0] == 0: continue                            # does not end on ink (frame, or a nearer form)
        j = min(near[0] + 10, n - 1); sine = np.clip((dd[j] - dd[0]) / (0.1 * j + 1e-6), 0, 1)
        stop = np.clip(0.45 - 2.7 * sine, 0.12, max(TIP, 0.45 - 6 * sine)); cut = int(np.argmax(dd >= stop)); dd = dd[cut:]
        q, d = (q[:n - cut], d[:n - cut]) if end else (q[cut:], d[cut:]); n = len(q)
    if clear != 1.0:                                                           # not where it goes on into the thread
        for _ in (0, 1):
            q, d = q[::-1], d[::-1]; k = int(np.argmax(d > 0.45)); m = max(k - int(BESIDE / 0.1), 0); q, d = q[m:], d[m:]
    return q if (d > 0.42).sum() * 0.1 > clear else None                       # a line that never gets clear of the ink adds nothing


def uncurl(q, ink):
    """A border that reaches an outline ends at the first touch, also where it would bend and run on beside it."""
    d = ink.dist(q); m = int(8 / 0.05)
    if len(q) > 2 * m:
        for _ in (0, 1):
            q, d = q[::-1], d[::-1]; e = d[-m:]; low = np.flatnonzero((e[1:-1] < 0.55) & (e[1:-1] <= e[:-2]) & (e[1:-1] < e[2:]))
            if len(low) and len(e) - low[0] > 10: q, d = q[:len(q) - m + low[0] + 2], d[:len(d) - m + low[0] + 2]
    return q


def shown(q, x, i, surf, place, tol=0.15):
    """True where the point of surface i at the place x along the axis is what the viewer sees (3 x 3 cells, to be safe on edges)."""
    j, k = cell(q); out = np.zeros(len(q), bool)
    for dj in (-1, 0, 1):
        for dk in (-1, 0, 1):
            a, b = (j + dj).clip(0, len(YS) - 1), (k + dk).clip(0, len(XS) - 1); out |= (surf[a, b] == i) & (np.abs(place[a, b] - x) < (tol * (1 + abs(x)) if i == 0 else 1.0))
    return out & inside(q)


def outline(i, T, surf, place):
    """Where surface i turns away from the viewer: cos(phi) = r'(x) tan(VIEW). The parts that show, and the whole curves."""
    x = np.sort(np.r_[np.sinh(np.linspace(-7, 7, 60001)) * T / 40, np.linspace(-9, 9, 30001)]); c = slope(x, T) * S / C; out, whole = [], []
    for a, b in runs(np.abs(c) <= 1):
        for sg in (1, -1):
            q, _, _ = paper(x[a:b], prof(x[a:b], T), sg * np.arccos(c[a:b]))
            for m, n in runs(inside(q, 40)):
                if n - m > 5: whole.append(lift(np.column_stack([q, x[a:b]])[m:n]))
            for m, n in runs(inside(q, 2)):
                if n - m < 3: continue
                qq = densify(q[m:n], 0.05); xx = x[a:b][m:n][cKDTree(q[m:n]).query(qq)[1]]
                out += pieces(qq, shown(qq, xx, i, surf, place), 1.5)
    return out, whole


def girth(T):
    """Half width of the tail on paper (mm) at the distance a along the axis, from its true outline."""
    x = np.linspace(0.05, 9, 400000); c = slope(x, T) * S / C; ok = (np.abs(c) <= 1) & (x > 1.5 * T); x, c = x[ok], c[ok]
    uv = paper(x, prof(x, T), np.arccos(c))[1]; i = int(np.argmin(uv[:, 0]))
    return uv[i, 0], lambda a: np.interp(a, uv[i:, 0], uv[i:, 1], left=0.0)


def strands(v0, red, half, light, end):
    """The thread. Strands start at the places v0 (sorted) where lines cross a = A0 and keep the whole girth filled: the gaps between them are shares
    of the true width. When they get closer than the pen needs, a gap closes over a few mm and one of the two strands ends on the other.
    light(a): true place and width of the red sheaf there; the black strands are taken out above and below it so that red stays in its place.
    Returns a, the paths (one column per strand), where each strand ends, where red ends, and the true width."""
    a = np.arange(A0, end, 0.1); W = 2 * half(a); H = W - PEN * smooth((a - A0) / 25); v0 = np.asarray(v0, float); n = len(v0)
    g0 = np.diff(v0); g0 = g0 / g0.mean(); free = list(range(n - 1)); left = np.ones(n - 1); going = {}; share = np.zeros((len(a), n - 1)); redend = None
    want = np.array([1.1 if red[j] != red[j + 1] else 1.0 for j in free]); rank = np.random.default_rng(5).permutation(n - 1)
    pitch = lambda w: np.interp(w, [1.7, 3.0, 5.0, 8.0, 12.0], PITCHES)
    for t in range(len(a)):
        mix = smooth((a[t] - A0) / 22); base = g0 * (1 - mix) + want * mix
        for j, t0 in going.items(): left[j] = 1 - smooth((a[t] - a[t0]) / (14.0 if v0[j] > max(v0[red]) else 8.0))
        w = base * left; share[t] = w / w.sum() * H[t]; place, wide = light(a[t])
        while len(free) > 2:                                                   # time for one strand less?
            now = {j: H[t] * base[j] / base[free].sum() for j in free}; moving = [j for j in going if left[j] > 0.02]
            clear = lambda j: all(any(min(j, b) < c < max(j, b) for c in free) for b in moving)
            can = [j for j in free if (redend is not None or red[j] == red[j + 1]) and clear(j)]
            if not can: break
            j = min(can, key=now.get)
            if redend is not None and H[t] / (len(free) - 1) > SHUT: break                     # after the light: no strand leaves before the ink of all has closed
            if redend is None and now[j] > (0.33 if W[t] > HOLD else 0.29):
                if H[t] / len(free) >= pitch(W[t]): break
                reds = [j for j in can if red[j]]; up = [j for j in can if v0[j] > max(v0[red])]; down = [j for j in can if v0[j + 1] < min(v0[red])]
                nu, nd = sum(v0[j] > max(v0[red]) for j in free) + 1, sum(v0[j + 1] < min(v0[red]) for j in free) + 1
                if reds and wide < 0.8 * pitch(W[t]) * sum(red[j] and red[j + 1] for j in free): pick = reds
                elif W[t] < HOLD: break
                else: pick = up if (nu / (nu + nd) > (1 - place) / 2 and up and nu > 1) or not down else down
                j = min(pick, key=lambda k: rank[k]) if pick else min(can, key=now.get)
            going[j] = t; free.remove(j)
        if redend is None and W[t] < CLOSE: redend = t
    y = np.column_stack([np.zeros(len(a)), np.cumsum(share, axis=1)]) - (H / 2)[:, None]
    off = 1 - smooth((a - A0) / 22); f = (v0 - v0[0]) / (v0[-1] - v0[0]); y += off[:, None] * ((v0[0] - y[0, 0]) * (1 - f) + (v0[-1] - y[0, -1]) * f)
    stop = np.full(n, len(a)); head = list(range(n))                           # head[m]: the strand that is drawn for m
    for j, t0 in sorted(going.items(), key=lambda z: z[1]):
        p, q = head[j], head[j + 1]; shut = np.flatnonzero(np.abs(y[:, p] - y[:, q]) < 0.22)
        keep, lose = (p, q) if min(p, n - 1 - p) <= min(q, n - 1 - q) else (q, p); stop[lose] = shut[0] if len(shut) else len(a)
        head = [keep if h == lose else h for h in head]
    return a, y, stop, redend, W


def unhook(q, bend=12.0):
    """An outline has a cusp where the wall folds away from the viewer: take off the last mm where it turns sharply."""
    q = densify(q, 0.05)
    for _ in (0, 1):
        q = q[::-1]
        if len(q) < 120: continue
        t = np.diff(gaussian_filter1d(q, 2, axis=0)[-50:], axis=0); g = np.unwrap(np.arctan2(t[:, 1], t[:, 0])); far = np.flatnonzero(np.abs(g - g[:8].mean()) > np.radians(bend))
        if len(far): q = q[:len(q) - 50 + far[0]]
    return q


def best_pitch(width, pitch):
    """The pitch, at most 5.5 % closer or 1.5 % wider than the wanted one, for which the last tone line runs least beside the far edge of the sheaf at less than the pen needs."""
    if len(width) < 50: return pitch
    def cost(p): d = width % p; return ((d > TIP - 0.02) & (d < 0.47)).mean() + 0.35 * ((d > 0.22) & (d <= TIP - 0.02)).mean()
    return min(pitch * np.linspace(0.945, 1.015, 36), key=cost)


def lift(p, step=0.05):
    """Points along a border, evenly spaced, with their place x along the axis as a third number: LIFT mm for 1 M, so that two passages of one ray stay apart."""
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(p[:, :2], axis=0).T))]; t = np.arange(0, s[-1] + step, step)
    return np.column_stack([np.interp(t, s, p[:, 0]), np.interp(t, s, p[:, 1]), LIFT * np.interp(t, s, p[:, 2])])


def back(p, reach=25.0):
    """The same for a border that comes out from behind the body: straight on behind it, so that the tone lines beside it start straight."""
    p = p if p[0, 2] < p[-1, 2] else p[::-1]; t = p[0] - p[min(20, len(p) - 1)]; t = t / np.hypot(*t[:2]); s = np.arange(reach, 0, -0.05)[:, None]
    return lift(np.vstack([p[0] + s * t * [1, 1, 0], p]))


def along(p, limbs, reach=40.0):
    """A border that leaves over the outline touches it there; for the tone lines beside it, go on along the outline."""
    for end in (0, -1):
        t = p[end, :2] - p[min(40, len(p) - 1) if end == 0 else -min(41, len(p)), :2]
        for l in limbs:
            d, j = cKDTree(l[:, :2]).query(p[end, :2])
            if d > 0.5 or j < 20 or j > len(l) - 21: continue
            up = (l[j + 20, :2] - l[j - 20, :2]) @ t > 0; n = int(reach / 0.05); more = l[j:j + n] if up else l[max(j - n, 0):j][::-1]
            p = np.vstack([p, more]) if end else np.vstack([more[::-1], p]); break
    return p


def side_score(p, other):
    """How sharply a border bends towards the stripe it bounds, times the width there: lines are laid from the border with the lower score."""
    p = p[::max(1, len(p) // 1500)]; w, j = cKDTree(other[:, :2]).query(p[:, :2]); p = p[:, :2]; t = np.gradient(gaussian_filter1d(p, 2, axis=0), axis=0)
    ds = np.hypot(*t.T) + 1e-9; t = t / ds[:, None]; k = (t[:, 0] * np.gradient(t[:, 1]) - t[:, 1] * np.gradient(t[:, 0])) / ds
    v = other[j, :2] - p; s = np.sign(t[:, 0] * v[:, 1] - t[:, 1] * v[:, 0]); return np.percentile(k * s * w, 95)


def order(strokes):
    """Shorter pen travel: next stroke is the nearest one left."""
    left, at, out = list(strokes), LO, []
    while left:
        e = np.array([[q[0], q[-1]] for q in left]); d = np.hypot(*(e - at).transpose(2, 0, 1))
        i, j = np.unravel_index(d.argmin(), d.shape); q = left.pop(i); q = q[::-1] if j else q; out.append(q); at = q[-1]
    return out


def scene():
    """Who is seen where: surface, place along the axis, sheaf (-1 bare), distance to the nearest form in front."""
    surf, place = np.full(U.shape, -1, np.int8), np.full(U.shape, np.nan); stripe = np.full(U.shape, -1, np.int16); fields = []
    for i, (T, n, share, phase, _) in enumerate(SHELLS):
        d = cast(T, i == 0, 200); mine = np.isfinite(d) & (surf < 0); x = U * C + d * S; surf[mine] = i; place[mine] = x[mine]
        e = 2 * np.arctan(x / T); phi = np.arctan2(V, d * C - U * S); D = 2 * np.pi / n
        if i == 0: phase = np.pi / 2 / D                                       # as in r06: one sheaf edge starts at the very top of the horizon hoop
        if i == 1:                                                             # the end of the thread runs in the middle of a bare sheaf of the sleeve
            t = np.linspace(0.3, 9, 9000); m = np.interp([135 / MM, HI[0] / CT / MM], t * C + prof(t, T) * S, t)
            phase = (np.pi + 2 * np.arctan(m / T).mean()) / D - (1 + share) / 2
        SHELLS[i] = (T, n, share, phase, SHELLS[i][4]); A = (phi + e) / D - phase; A = np.where(np.isfinite(A), A, 0.0)
        ink = mine & (A % 1 < share) & ((i != 1) | (x > LIP)); stripe[ink] = (np.floor(A[ink]).astype(int) % n)
        bad = ~np.isfinite(x); fields.append(x[tuple(edt(bad, return_distances=False, return_indices=True))])
    clear = [np.full(U.shape, 9.0)] * 2                                        # at the horizon hoop the forms meet: no gap there, lines run onto the hoop's lip
    for i in range(2, len(SHELLS)): clear.append(edt(~(((surf == 1) & (place > LIP)) | ((surf > 1) & (surf < i)))) * RES)
    return surf, place, stripe, fields, clear


def piece():
    surf, place, stripe, fields, ahead = scene()
    T = SHELLS[0][0]; cusp, half = girth(T)
    def held(q, tail):
        """True where a line stays clear of the thread in front of it."""
        a, v = on_axis(q); gap = CHANNEL[0] + (CHANNEL[1] - CHANNEL[0]) * smooth((a - cusp) / 45)
        return (a > cusp) & (np.abs(v) < half(a) + gap) & ~tail

    ink, black, red = Ink(), [], []
    rims, limbs = zip(*[outline(i, sh[0], surf, place) for i, sh in enumerate(SHELLS)])
    first = []
    for q in rims[0]:                                                          # beyond A0 the outline is the outer strand
        a, v = on_axis(q); gone = (a > A0) & (np.abs(v) < half(a) + 0.4)
        gone |= (np.gradient(a) < 0) & (a > 30) & (np.abs(v) < 12)             # the outline turns back in a cusp: only its outer branch can be seen
        first += [q[i:j] for i, j in runs(~gone) if length([q[i:j]]) > 0.6]
    a = np.arange(A0, 300, 0.1); body = [on_sheet(a, s * half(a)) for s in (1, -1)]
    ink.add(first + body); strokes0 = [(q, False) for q in first]              # strokes of the body, with their pen (red or not)
    for i, qs in enumerate(rims[1:], 1):
        for q in sorted(qs, key=lambda q: np.ptp(q[:, 0])):                    # the lip first: the sleeve's two outlines come out from behind it
            new = pieces(q, (ahead[i][cell(q)] > HALO) & ~held(q, False) & ink.far(q, 0.14), 2); new = [unhook(z) for z in new] if i > 1 else new; black += new; ink.add(new)

    borders = {}                                                               # the two edges of every sheaf: true light rays
    for i, (T, n, share, phase, _) in enumerate(SHELLS):
        D = 2 * np.pi / n
        for k in range(n):
            for h, f in enumerate((0, share)):
                q, w, d, ok, x, psi = ray((phase + k + f) * D, T, i > 0)
                vis = ok & shown(q, x, i, surf, place); tail = (x > TAIL) & (w[:, 0] > cusp - 5) if i == 0 else np.zeros(len(q), bool)
                vis &= ~(tail & (w[:, 0] > A0)) & ((i != 1) | (x > LIP))
                borders[(i, k, h)] = [(back if i == 1 else lift)(p) for p in (np.column_stack([q, x])[s:e] for s, e in runs(ok & ((i != 1) | (x > 1.5 * LIP)))) if len(p) > 5]
                for s, e in runs(vis):
                    if e - s < 3: continue
                    p = densify(q[s:e], 0.05); tl = tail[s:e][cKDTree(q[s:e]).query(p)[1]]
                    new = [(unhook if i > 1 else lambda z: z)(uncurl(z, ink)) for z in pieces(p, ink.far(p, TOUCH) & ~held(p, tl) & (ahead[i][cell(p)] > HALO), 9.0 if i == 0 else 2.5)]
                    if i == 0: strokes0 += [(z, k == RED_SHEAF) for z in new]
                    else: black += new
                    ink.add(new)

    for i, (T, n, share, phase, pitch) in enumerate(SHELLS):                   # tone between the edges
        for k in range(n):
            here = (surf == i) & (stripe == k)
            if not here.any(): continue
            jj, kk = np.flatnonzero(here.any(1)), np.flatnonzero(here.any(0)); g = int(1.6 / RES)
            w = (slice(max(jj[0] - g, 0), jj[-1] + g + 1), slice(max(kk[0] - g, 0), kk[-1] + g + 1)); m = here[w]; near_m = edt(~m) * RES
            b = [np.vstack(borders[(i, k, h)] or [np.zeros((0, 3))]) for h in (0, 1)]
            if min(map(len, b)) < 6: continue
            vis = [q[(lambda c: near_m[(c[0] - w[0].start).clip(0, m.shape[0] - 1), (c[1] - w[1].start).clip(0, m.shape[1] - 1)] < 0.4)(cell(q)) & inside(q[:, :2], PAD)] for q in b]
            sc = [side_score(b[h] if len(vis[h]) < 40 else vis[h], b[1 - h]) for h in (0, 1)]; lead = LEAD.get((i, k), int(sc[1] < sc[0]))
            if i: b[lead] = np.vstack([along(p, limbs[i]) for p in borders[(i, k, lead)]])
            deep = 0 if i == 1 else 1                                          # the sleeve's borders pass once: no need to tell passages apart
            j, l = np.nonzero(near_m < 1.2); q = np.column_stack([XS[w[1]][l], YS[w[0]][j]])
            u = np.full(m.shape, np.nan); z = LIFT * np.nan_to_num(fields[i][w][j, l]); u[j, l] = np.hypot(*(b[lead][cKDTree(b[lead] * [1, 1, deep]).query(np.column_stack([q, z * deep]))[1], :2] - q).T)
            c = cell(vis[1 - lead]); c = (c[0] - w[0].start).clip(0, m.shape[0] - 1), (c[1] - w[1].start).clip(0, m.shape[1] - 1)
            fit = best_pitch(u[c][np.isfinite(u[c])] if len(vis[1 - lead]) else np.zeros(0), pitch)
            z = np.ma.masked_invalid(u / fit); cg = contour_generator(XS[w[1]], YS[w[0]], z); okay = (near_m < 0.2) & (surf[w] == i); xw = place[w]
            for level in range(1, int(z[m].max()) + 1):
                for s in cg.lines(level):
                    s = densify(gaussian_filter1d(densify(s, 0.1), 3, axis=0, mode="nearest"), 0.1); c = cell(s)
                    c = (c[0] - w[0].start).clip(0, m.shape[0] - 1), (c[1] - w[1].start).clip(0, m.shape[1] - 1)
                    aa, vv = on_axis(s); tail = (xw[c] > TAIL) & (aa > cusp - 5) if i == 0 else np.zeros(len(s), bool)
                    ok = okay[c] & inside(s) & ink.far(s, 0.10) & ~held(s, tail) & (ahead[i][cell(s)] > HALO) & ~(tail & (aa > A0))
                    for p in pieces(s, ok, 5.0 if i == 0 else 3.0):
                        cross = [abs(on_axis(p[e:e + 1])[0][0] - A0) < 0.3 and abs(on_axis(p[e:e + 1])[1][0]) < half(A0) + 0.3 for e in (0, len(p) - 1)]
                        p = settle(p, ink, 1.0 if any(cross) else 4.0 if i == 0 else 2.0)
                        if p is None: continue
                        if i == 0: strokes0.append((p, k == RED_SHEAF))
                        else: black.append(unhook(p))

    ends = []                                                                  # what crosses into the thread
    for s, (q, r) in enumerate(strokes0):
        for e in (0, -1):
            aa, vv = on_axis(q[[e]]); near = place[cell(q[[e]])][0]
            if abs(aa[0] - A0) < 0.3 and abs(vv[0]) < half(A0) + 0.3 and near > TAIL: ends.append((vv[0], s, e, r))
    ends.sort(); STATE["ends"] = ends
    T, n, share, phase = SHELLS[0][:4]; D = 2 * np.pi / n; u, v = [], []           # the red sheaf's true place on the tail
    for f in (0, share):
        q, w, d, ok, x, psi = ray((phase + RED_SHEAF + f) * D, T, False); m = ok & (x > 1.5 * T) & (w[:, 0] > cusp); u.append(w[m, 0]); v.append(w[m, 1])
    def light(at):
        p, q = (np.interp(at, u[h], v[h]) for h in (0, 1)); return (p + q) / 2 / half(at), abs(q - p)
    a, y, stop, redend, W = strands([z[0] for z in ends], [z[3] for z in ends], half, light, HI[0] / CT + 60 * ST)
    STATE.update(a=a, y=y, stop=stop, redend=redend, W=W); follow = {}
    for m, (v, s, e, r) in enumerate(ends):
        k = min(stop[m], redend) if r else stop[m]
        path = on_sheet(a[:k], y[:k, m]); q = strokes0[s][0]; q = q[::-1] if e == 0 else q; follow[s] = np.vstack([follow.get(s, q), path[1:]])
    strokes0 += [(on_sheet(a[redend + 4:stop[m]], y[redend + 4:stop[m], m]), False) for m, z in enumerate(ends) if z[3] and stop[m] > redend + 20]   # no light goes further: its strand runs on as space
    for s, (q, r) in enumerate(strokes0): (red if r else black).append(follow.get(s, q))
    clip = lambda qs: [q[i:j] for q in qs for i, j in runs(inside(q)) if j - i > 2]
    L = lambda qs: [q / MM for q in order(clip(qs))]
    return {"layers": [("space", BLACK, L(black)), ("light", RED, L(red))], "bounds": BOUNDS}


LEAD, STATE = {}, {}                                                           # sheaves whose tone is laid from the other edge, by hand; numbers for check.py
