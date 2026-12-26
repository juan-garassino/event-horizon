"""THREAD r06 opus-a, "Down to one line": five forms, each slimmer than the one around it, end in one line that leaves the sheet.

Inside the hole r is the time and space is a tube. Lay every moment of one comoving piece of space, t = -T..T, on one axis
at one true scale: hoop radius r = 1 + cos(eta), distance along the axis x = T tan(eta/2), so r(x) = 2 T^2 / (T^2 + x^2).
eta = 0 is the horizon (widest hoop), eta = pi the last moment (r = 0: a line without end).
Five pieces of space, T = 12, 4.5, 2.6, 1.65 and 0.175, stand on the same axis and share the horizon hoop. The four long ones
are cut open (far wall only, clipped by their own outline). The shortest is whole: disc, thread, and before the frame one line.
Skin: light sent one way round, phi + eta = const, in equal sheaves, inked and bare. The edges of the sheaves are exact rays.
Red: the sheaf whose first ray leaves the very top of the horizon hoop. That ray is the lower edge of the thread at the end:
half a turn, no more. It stops where the body closes into the last line.
Tone between the edges: lines parallel to the inner edge of the sheaf. Body: one even dark. Walls: pitch WALL * sqrt(2 / r).

Method: the sheet is ray cast (which surface, which place on it); outlines and rays are exact curves, kept where they are what
the viewer sees; tone lines are level curves of the distance to a sheaf's edge, and end on the edge, outline or frame they meet.
"""
import numpy as np
from contourpy import contour_generator
from scipy.ndimage import distance_transform_edt as edt, gaussian_filter1d
from lens import *

MM, VIEW, TILT = 72.0, 44.0, 12.0          # mm per M; lean of the tail to the viewer; axis angle on the sheet (degrees)
CX, CY = 0.285, 0.43                       # centre of the horizon hoop in the frame
RES, PAD = 0.14, 5.0                       # mm: raster cell; how far the raster goes on outside the frame
PITCH, WALL = 0.56, 0.62                   # mm: hatch pitch on the body; on the walls at the horizon hoop
START = 14.0                               # mm along the axis: from here on the tail is drawn as a thread
LAST = 157.0                               # mm along the axis: from about here the body is one line
TIP = 0.34                                 # mm: a tone line ends this close to the edge it runs into
TOUCH = 0.30                               # mm: a line that comes this close to a drawn line has met it, and ends
LIFT = 10.0                                # mm of extra distance for 1 M along the axis, to tell two passages of one ray apart
# mm, thread: strands closer than GAP (GAP2 further out) join over about GLIDE; where the body is narrower than FUSE it is one line; POINT: length of the closing
GAP, GAP2, GLIDE, FUSE, POINT = 0.58, 0.46, 3.0, 1.10, 18.0
#         T   sheaves inked  phase (in sheaves; None: set in piece())
SHELLS = [(0.175, 18, 0.72, None), (1.65, 7, 0.48, None), (2.6, 13, 0.74, 0.36), (4.5, 16, 0.76, 0.24), (12.0, 18, 0.78, 0.28)]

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
    for grid, base in ((g, u / C), (0.03 * np.sinh(np.linspace(-6.4, 6.4, 2 * n))[::-1].astype(np.float32), None))[:2 if front else 1]:
        lo = np.full(U.shape, np.nan, np.float32); hi = lo.copy(); at = lambda c: c if base is None else base + c; p = f(at(grid[0]))
        for a, b in zip(grid[:-1], grid[1:]):
            q = f(at(b)); m = ((p > 0) & (q <= 0) & np.isnan(lo)) if front else ((p <= 0) & (q > 0))
            lo[m], hi[m] = (a, b) if base is None else (base[m] + a, base[m] + b); p = q
        ok = np.isfinite(lo); a, b, uu, vv = (z[ok].astype(float) for z in (lo, hi, U, V * V)); s = 1 if front else -1
        for _ in range(24):
            c = 0.5 * (a + b); out = s * (((c * C - uu) / S) ** 2 + vv - (2 * T * T / (T * T + c * c)) ** 2) > 0; a, b = np.where(out, c, a), np.where(out, b, c)
        x = np.full(U.shape, np.nan); x[ok] = 0.5 * (a + b); best = x if best is None else np.fmax(best, x)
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
        self.pts += [densify(q, 0.07) for q in qs if len(q) > 1]; self.tree = cKDTree(np.vstack(self.pts))
    def far(self, q, touch): return self.tree.query(q, distance_upper_bound=1.0)[0] > touch


def pieces(q, ok, shortest):
    """Runs of ok along q; breaks shorter than 0.4 mm are raster noise and are closed."""
    ok = ok.copy(); s = np.r_[0, np.cumsum(np.hypot(*np.diff(q, axis=0).T))]
    for a, b in runs(~ok):
        if a > 0 and b < len(ok) and s[b] - s[a - 1] < 0.4: ok[a:b] = True
    return [q[a:b] for a, b in runs(ok) if b - a > 2 and s[b - 1] - s[a] > shortest]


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


def on_tail(uv, ok, psi, x, T):
    """The part of a ray that lies on the drawn-out tail, seen from the front: from there on it runs more along the axis than across."""
    du = np.diff(uv, axis=0); back = np.flatnonzero(du[:, 0] < np.abs(du[:, 1]) - 1e-7); m = ok & (np.cos(psi) > np.cos(np.radians(100))) & (x > 1.2 * T) & (uv[:, 0] > START)
    if len(back): m[:back[-1] + 2] = False
    return m


def thread(rays, reds, T):
    """The tail of the body. Its strands are the edges of the sheaves. Where two come closer than GAP they join into one, midway, over a few mm;
    the two outlines stay where they are. Below FUSE everything runs together into the last line.
    Returns places along the axis, paths across it, for each strand the bundle it is part of, its kind, where the last line starts, and the true width."""
    a = np.arange(START, 400.0, 0.2); x = np.linspace(0.05, 9, 200000); r = prof(x, T); c = slope(x, T) * S / C
    ok = (np.abs(c) <= 1) & (x > T * 1.5); x, r, c = x[ok], r[ok], c[ok]
    edge = [np.interp(a, uv[:, 0], uv[:, 1], left=np.nan) for uv in (paper(x, r, sg * np.arccos(c))[1] for sg in (1, -1))]
    Y, kind = [edge[0], edge[1]], ["top", "bottom"]
    for (q, uv, d, ok, x, psi), red in zip(rays, reds):
        m = on_tail(uv, ok, psi, x, T); y = np.full(len(a), np.nan)
        for i, j in runs(m)[-1:]:
            w = (a >= uv[i, 0]) & (a <= uv[j - 1, 0]); y[w] = np.interp(a[w], uv[i:j, 0], uv[i:j, 1])
        Y.append(y); kind.append("red" if red else "black")
    Y = np.array(Y); n = len(Y); group = np.arange(n); P = np.full(Y.shape, np.nan); G = np.zeros(Y.shape, int)
    top, bottom = edge
    for t in range(len(a)):
        y = Y[:, t]
        while True:
            pos = {}
            for g in np.unique(group[np.isfinite(y)]):
                m = (group == g) & np.isfinite(y); pos[g] = y[0] if m[0] else y[1] if m[1] else y[m].mean()
            o = sorted(pos, key=pos.get); gaps = [pos[o[k + 1]] - pos[o[k]] for k in range(len(o) - 1)]
            if len(o) <= 2 or min(gaps) >= np.interp(a[t], [55, 80], [GAP, GAP2]): break
            k = int(np.argmin(gaps)); group[group == o[k + 1]] = o[k]
        P[:, t] = [pos.get(g, np.nan) for g in group]; G[:, t] = group
    for m in range(2, n):
        for i, j in runs(np.isfinite(P[m])):
            w = ((a[i:j] - a[i]) / 12).clip(0, 1); w = w * w * (3 - 2 * w); y = Y[m, i:j].copy(); e = np.flatnonzero(np.isfinite(y))
            if len(e): y[e[-1] + 1:] = P[m, i + e[-1] + 1:j] + y[e[-1]] - P[m, i + e[-1]]        # past its end a strand keeps its distance, then closes in
            y = np.where(np.isfinite(y), y, P[m, i:j])
            P[m, i:j] = y + gaussian_filter1d(w * (P[m, i:j] - y), GLIDE / 0.2, mode="nearest")
    wide = top - bottom; f = int(np.flatnonzero((wide < FUSE) & (a > 60))[0])
    s = ((a - (a[f] - POINT)) / POINT).clip(0, 1); return a, P * (1 - s * s * (3 - 2 * s)), G, kind, f, wide


def lift(p, step=0.05):
    """Points along a border, evenly spaced, with their place x along the axis as a third number: LIFT mm for 1 M, so that two passages of one ray stay apart."""
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(p[:, :2], axis=0).T))]; t = np.arange(0, s[-1] + step, step)
    return np.column_stack([np.interp(t, s, p[:, 0]), np.interp(t, s, p[:, 1]), LIFT * np.interp(t, s, p[:, 2])])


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


def weld(strokes, tol=0.9):
    """One pen stroke where a border goes on as a strand of the thread."""
    out = [q for q in strokes if len(q) > 1]; i = 0
    while i < len(out):
        q = out[i]; hit = None
        for j in range(len(out)):
            if j == i: continue
            g = out[j]; a, b = q[-1] - q[-min(len(q), 25)], g[min(len(g), 25) - 1] - g[0]
            d = g[0] - q[-1]
            if np.hypot(*d) < tol and abs(d[0] * a[1] - d[1] * a[0]) < 0.2 * np.hypot(*a) and a @ b > 0.97 * np.hypot(*a) * np.hypot(*b): hit = j; break
        if hit is None: i += 1; continue
        g = out[hit]; f = g[int(np.argmax((g - q[-1]) @ a > 0)):]; out[i] = np.vstack([q, f]); del out[hit]; i = max(i - (hit < i), 0)
    return out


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


def piece():
    surf, place = np.full(U.shape, -1, np.int8), np.full(U.shape, np.nan); stripe, girth = np.full(U.shape, -1, np.int16), []; fields = []
    for i, (T, n, share, phase) in enumerate(SHELLS):                          # who is seen where
        d = cast(T, i == 0, 200 if i == 0 else 70); mine = np.isfinite(d) & (surf < 0); x = U * C + d * S; surf[mine] = i; place[mine] = x[mine]
        e = 2 * np.arctan(x / T); phi = np.arctan2(V, d * C - U * S); D = 2 * np.pi / n
        if i == 0: phase = np.pi / 2 / D                                       # sheaf 0, the red one, starts at the very top of the horizon hoop
        if i == 1:                                                             # the last line runs in the middle of a bare sheaf of the wall behind it
            t = np.linspace(0.5, 9, 9000); m = np.interp([LAST / MM, HI[0] / CT / MM], t * C + prof(t, T) * S, t)
            phase = (np.pi + 2 * np.arctan(m / T).mean()) / D - (1 + share) / 2
        SHELLS[i] = (T, n, share, phase); A = (phi + e) / D - phase; A = np.where(np.isfinite(A), A, 0.0)
        ink = mine & (A % 1 < share); stripe[ink] = (np.floor(A[ink]).astype(int) % n)
        r = prof(x, T); bad = ~np.isfinite(r); fill = tuple(edt(bad, return_distances=False, return_indices=True)); girth.append(r[fill]); fields.append(x[fill])

    ink, black, red = Ink(), [], []
    T, n, share, phase = SHELLS[0]; D = 2 * np.pi / n
    body = [ray((phase + k + f) * D, T, False) for k in range(n) for f in (0, share)]
    a, P, G, kind, fuse, wide = thread(body, [m < 2 for m in range(2 * n)], T)
    stripe[(surf == 0) & (place > 3 * T) & (U * MM > a[fuse] - POINT - 6)] = -1            # no tone where the strands close into the last line
    on = lambda u, v: np.column_stack([u * CT - v * ST, u * ST + v * CT])
    axis = on(np.arange(a[fuse], 300, 0.1), np.zeros(len(np.arange(a[fuse], 300, 0.1)))); axis = axis[inside(axis)]
    first_of = lambda k: ({"red": 0, "top": 1, "bottom": 1, "black": 2}[kind[k]], k)
    keep = np.zeros(P.shape, bool)                                             # strands of one bundle that lie on each other are one pen line
    for t in range(fuse + 1):
        for g in np.unique(G[:, t][np.isfinite(P[:, t])]):
            for k in sorted(np.flatnonzero((G[:, t] == g) & np.isfinite(P[:, t])), key=first_of):
                keep[k, t] = all(abs(P[k, t] - P[o, t]) > 0.04 for o in np.flatnonzero(keep[:, t] & (G[:, t] == g)))
    drawn = {m: [on(a[i:j], P[m, i:j]) for i, j in runs(keep[m]) if j - i > 25 or m < 2] for m in range(len(P))}
    path = {m: on(a[:fuse + 1][np.isfinite(P[m, :fuse + 1])], P[m, :fuse + 1][np.isfinite(P[m, :fuse + 1])]) for m in range(len(P))}

    rims, limbs = zip(*[outline(i, sh[0], surf, place) for i, sh in enumerate(SHELLS)])
    uv = lambda q: np.column_stack([q[:, 0] * CT + q[:, 1] * ST, -q[:, 0] * ST + q[:, 1] * CT])
    first = []
    for q in rims[0]:                                                          # the tail's own outline is taken over by the thread
        w = uv(q); tail = (w[:, 0] > a[np.isfinite(P[0])][0]) & (np.abs(w[:, 1]) < 0.62 * np.interp(w[:, 0], a, np.nan_to_num(wide, nan=60.0)) + 0.3)
        tail |= (np.gradient(w[:, 0]) < 0) & (w[:, 0] > 30) & (np.abs(w[:, 1]) < 12)         # the outline turns back in a cusp: only its outer branch can be seen
        first += [q[i:j] for i, j in runs(~tail) if length([q[i:j]]) > 0.6]
    black += first + drawn[0] + drawn[1] + [axis]; ink.add(black)
    for qs in rims[1:]:
        new = [p for q in qs for p in pieces(q, ink.far(q, TOUCH), 2)]; black += new
        if new: ink.add(new)

    borders = {}                                                               # the two edges of every sheaf: true light rays
    for i, (T, n, share, phase) in enumerate(SHELLS):
        D = 2 * np.pi / n
        for k in range(n):
            for h, f in enumerate((0, share)):
                q, w, d, ok, x, psi = body[2 * k + h] if i == 0 else ray((phase + k + f) * D, T, True)
                vis = ok & shown(q, x, i, surf, place); target = red if (i, k) == (0, 0) else black
                if i == 0:
                    m = 2 * k + h + 2; tail = on_tail(w, ok, psi, x, T); vis &= ~tail; tk = [np.column_stack([path[m], np.interp(uv(path[m])[:, 0], w[tail, 0], x[tail])])] if len(path[m]) and tail.any() else []; ok = ok & ~tail
                    new = drawn[m]; target += new
                    if new: ink.add(new)
                else: tk = []
                full = [np.column_stack([q, x])[s:e] for s, e in runs(ok)] + tk; full = [lift(p) for p in full if len(p) > 5]
                borders[(i, k, h)] = full
                for s in runs(vis):
                    p = densify(q[s[0]:s[1]], 0.05) if s[1] - s[0] > 2 else None
                    if p is None: continue
                    new = pieces(p, ink.far(p, TOUCH), 2.5); target += new
                    if new: ink.add(new)

    black, red = weld(black), weld(red)
    for i, (T, n, share, phase) in enumerate(SHELLS):                          # tone between the edges
        for k in range(n):
            here = (surf == i) & (stripe == k)
            if not here.any(): continue
            jj, kk = np.flatnonzero(here.any(1)), np.flatnonzero(here.any(0)); g = int(1.6 / RES)
            w = (slice(max(jj[0] - g, 0), jj[-1] + g + 1), slice(max(kk[0] - g, 0), kk[-1] + g + 1)); m = here[w]; near_m = edt(~m) * RES
            b = [np.vstack(borders[(i, k, h)] or [np.zeros((0, 3))]) for h in (0, 1)]
            if min(map(len, b)) < 6: continue
            vis = [q[(lambda c: near_m[(c[0] - w[0].start).clip(0, m.shape[0] - 1), (c[1] - w[1].start).clip(0, m.shape[1] - 1)] < 0.4)(cell(q)) & inside(q[:, :2], PAD)] for q in b]
            sc = [side_score(b[h] if len(vis[h]) < 40 else vis[h], b[1 - h]) for h in (0, 1)]; lead = int(sc[1] < sc[0])
            if i: b[lead] = np.vstack([along(p, limbs[i]) for p in borders[(i, k, lead)]])
            j, l = np.nonzero(near_m < 1.2); q = np.column_stack([XS[w[1]][l], YS[w[0]][j]])
            u = np.full(m.shape, np.nan); z = LIFT * np.nan_to_num(fields[i][w][j, l]); u[j, l] = np.hypot(*(b[lead][cKDTree(b[lead]).query(np.column_stack([q, z]))[1], :2] - q).T)
            p = np.full(m.shape, PITCH) if i == 0 else WALL * np.sqrt(2 / np.maximum(girth[i][w], 1e-4))
            z = np.ma.masked_invalid(u / p); cg = contour_generator(XS[w[1]], YS[w[0]], z); okay = (near_m < 0.12) & (surf[w] == i)
            target = red if (i, k) == (0, 0) else black
            for level in range(1, int(z[m].max()) + 1):
                for s in cg.lines(level):
                    s = densify(gaussian_filter1d(densify(s, 0.1), 3, axis=0, mode="nearest"), 0.1); c = cell(s)
                    ok = okay[(c[0] - w[0].start).clip(0, m.shape[0] - 1), (c[1] - w[1].start).clip(0, m.shape[1] - 1)] & inside(s) & ink.far(s, TIP)
                    target += pieces(s, ok, 5.0)
    L = lambda qs: [q / MM for q in order(qs)]
    return {"layers": [("space", BLACK, L(black)), ("light", RED, L(red))], "bounds": BOUNDS}
