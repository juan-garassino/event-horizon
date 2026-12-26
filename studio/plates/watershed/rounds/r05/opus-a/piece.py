"""LIGHT STANDS STILL, round 5 (opus-a). Two flashes a hair apart, one just outside the horizon, one just inside, in three
dimensions: the page plane is space, height is time. Every line is one light ray. Black: rays of the outer flash that escape.
Red: rays of the inner flash, all of which end at r = 0. Where two neighbours have opened far enough, the ray halfway between
them is drawn too and branches off its neighbour. Checked in check.py; see NOTES.md."""
import sys
from pathlib import Path
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq
from scipy.spatial import cKDTree
from scipy.ndimage import gaussian_filter, gaussian_filter1d, minimum_filter
from contourpy import contour_generator
from PIL import Image, ImageDraw
sys.path.insert(0, str(Path(__file__).resolve().parent))
from lens import *
from cone import cone, rays
from physics import G_out

W, H = 267.0, 180.0
P = dict(rb=2.035, rr=1.978,                      # where the two flashes go off (M)
         elev=63.0, azim=20.0, kT=0.35,           # view; height of T = 1 M in units of r = 1 M
         k=38.3, ox=94.7, oy=-6.0,                 # mm per M; page place of r = 0, T = 0 (k, azim, elev, ox: the owner's v1)
         T1=34.0, Te=17.5, sb=1.2, sr=1.1, tol=0.15,        # rays drawn sb mm apart where they leave the sheet (black), sr mm where widest (red)
         sf=0.5, L=3.4, sr0=0.55, sr1=0.47, Lr=3.2, rblock=64, block=64, blur=4)                    # a new ray starts where it is sf mm from its neighbours, branching off over L mm
PX = 0.06


def escape_angle(r0):
    """Widest direction (lamp frame, from straight out) that still escapes: impact parameter L/E = 3 sqrt(3)."""
    return brentq(lambda a: r0 * np.sin(a) / (1 - np.sqrt(2 / r0) * np.cos(a)) - 27 ** 0.5, 1e-9, np.arccos(np.sqrt(2 / r0)))


def arclen(q): return np.r_[0, np.cumsum(np.hypot(*np.diff(q[:, :2], axis=0).T))]


def runs_of(v):
    f = np.flatnonzero(np.diff(np.r_[0, v.astype(int), 0])); return list(zip(f[::2], f[1::2]))


class TopMost:
    """Page raster of the greatest T (= nearest to the eye) among opaque sheets. Looking down, higher is nearer."""
    def __init__(self, F, T, end=None):
        """F: (rays, times, 2) page points of a sheet; quads between neighbouring rays, painted from low to high."""
        im = Image.new("F", (int(W / PX) + 1, int(H / PX) + 1), -1e9); d = ImageDraw.Draw(im)
        for g in range(F.shape[1] - 1):
            q = np.concatenate([F[:-1, g], F[:-1, g + 1], F[1:, g + 1], F[1:, g]], axis=1).reshape(-1, 4, 2)
            on = (q[..., 0].max(1) > 0) & (q[..., 0].min(1) < W) & (q[..., 1].max(1) > 0) & (q[..., 1].min(1) < H)
            for p in q[on]: d.polygon([tuple(t) for t in p / PX], fill=float(T[g] + T[g + 1]) / 2)
        self.a = minimum_filter(np.asarray(im), 5)                   # 0.15 mm in favour of what is seen, so that lines reach the edge
    def at(self, q):
        i = np.rint(q / PX).astype(int); ok = (i >= 0).all(1) & (i[:, 0] < self.a.shape[1]) & (i[:, 1] < self.a.shape[0])
        out = np.full(len(q), -1e9); out[ok] = self.a[i[ok, 1], i[ok, 0]]; return out


def gap_between(A, B, T, ok, w=1.0):
    """Distance on paper from each point of ray A to ray B (inf where not ok). w (mm per M) keeps places apart that only cross on paper."""
    d = np.full(len(A), np.inf)
    if ok.any(): d[ok] = cKDTree(np.column_stack([B, w * T])[ok]).query(np.column_stack([A, w * T])[ok])[0]
    return d


def even(al, Q, T, seen, target, how, block, blur):
    """Signed directions that leave the rays about `target` mm apart on paper, their number a multiple of `block` (so that all forks of one
    generation lie on one smooth curve). how: 'exit' = measured where a ray is last seen; 'wide' = where the fan is widest."""
    w = np.full(len(al) - 1, np.nan)
    for i in range(len(al) - 1):
        d = gap_between(Q[i][::3], Q[i + 1][::3], T[::3], (seen[i] & seen[i + 1])[::3]); f = np.flatnonzero(np.isfinite(d))
        if len(f) > 3: w[i] = np.median(d[f[-12:]]) if how == "exit" else np.quantile(d[f], 0.95)
    f = np.isfinite(w)
    if how == "exit": z = np.linspace(-1, 1, len(w)); w = np.exp(np.polyval(np.polyfit(z[f], np.log(w[f]), int(blur)), z))
    else: w = np.where(f, w, 0); w = np.maximum(gaussian_filter1d(w, blur, mode="nearest"), 1e-6)
    g = np.r_[0, np.cumsum(w)]; n = max(int(round(g[-1] / target / block)), 1) * block
    return n, lambda x: np.interp(np.asarray(x) * g[-1], g, al)


def halving(n, step):
    """0..n: every step-th first, then the ones halfway between, and so on (n a multiple of step, step a power of two)."""
    out = list(range(0, n + 1, step))
    while step > 1: out += list(range(step // 2, n, step)); step //= 2
    return out


def lay(drawn, strokes, sf, L, minrun, keep=None, lens=0.0, free_end=None, left_first=False, legit=None):
    """Add strokes one by one to the lines `drawn`. A stroke is drawn where it is at least sf away from what is there already. At an end where
    it closes on a drawn line at a small angle it runs into that line over about L mm; where it meets one squarely it stops on it. So it has no
    loose end. lens: shorter strokes that would close at both ends are left out. free_end(point): ends to leave alone. left_first: between
    two lines about as near, always join the one on the left. legit(point): a stroke whose end is on no line and not legit is left out. keep: how
    many of the first drawn lines count as `there already` (default: all, growing)."""
    drawn = list(drawn)
    for q in strokes:
        if len(q) < 4: continue
        ink = drawn if keep is None else drawn[:keep]
        A = np.vstack(ink); who = np.concatenate([np.full(len(d), i) for i, d in enumerate(ink)]); idx = np.concatenate([np.arange(len(d)) for d in ink])
        tree = cKDTree(A); dist, at = tree.query(q); s = arclen(q); free = [r for r in runs_of(dist >= sf) if r[1] - r[0] > 1]
        if not free: continue
        a, b = max(free, key=lambda r: s[r[1] - 1] - s[r[0]]); b -= 1
        if s[b] - s[a] < minrun: continue
        def small(j, k): i, l = idx[at[j]], ink[who[at[j]]]; t = l[min(i + 3, len(l) - 1)] - l[max(i - 3, 0)]; v = q[j] - q[k]; return abs(t @ v) > 0.87 * np.linalg.norm(t) * np.linalg.norm(v)
        if s[b] - s[a] < lens and a > 0 and b < len(q) - 1 and small(a, a + 4) and small(b, b - 4): continue
        def tail(j, end):                                            # j: last free point; end: the stroke's own end on that side
            step = 1 if end > j or (end == j and j > 0) else -1; back = np.clip(j - 4 * step, 0, len(q) - 1)
            v = q[j] - q[back]; v = v / (np.linalg.norm(v) + 1e-12); m = at[j]; g = dist[j]
            near = tree.query_ball_point(q[j], 1.4 * g + 0.05); fwd = v * step           # between two lines about as near, always the one on the left
            left = [p for p in near if fwd[0] * (A[p] - q[j])[1] - fwd[1] * (A[p] - q[j])[0] > 0]
            if left and left_first: m = min(left, key=lambda p: np.hypot(*(A[p] - q[j]))); g = np.hypot(*(A[m] - q[j]))
            line = ink[who[m]]; i = idx[m]; gap = line[i] - q[j]
            t = line[min(i + 3, len(line) - 1)] - line[max(i - 3, 0)]; t = t / (np.linalg.norm(t) + 1e-12); c = t @ v; ahead = gap @ v
            if g > 1.6 or (j == end and free_end is not None and free_end(q[j]) and abs(c) >= 0.87): return np.empty((0, 2))                      # ends by itself: at the frame, at r = 0, behind the lip
            if abs(c) < 0.87:
                if ahead < 0.3 * g: return np.empty((0, 2)) if j == end else q[j + step: end + step if end + step >= 0 else None: step]
                n = gap / g; return (q[j] + v * min(g / max(v @ n, 0.3), 2.5))[None]          # meets it squarely: straight on to the line
            run = L * max(g / sf, 1.0); on = line[i:] if c > 0 else line[i::-1]; d = arclen(on); on = on[: np.searchsorted(d, run) + 1]; d = arclen(on)
            if len(on) < 3 or d[-1] < 0.6 * run: return np.empty((0, 2)) if j == end else q[j + step: end + step if end + step >= 0 else None: step]
            u = np.clip(d / d[-1], 0, 1)[:, None]; t0 = on[1] - on[0]; t0 = t0 / np.linalg.norm(t0)
            slope = v - t0 * (v @ t0); return (on + (q[j] - line[i]) * (2 * u ** 3 - 3 * u ** 2 + 1) + slope * d[-1] * (u ** 3 - 2 * u ** 2 + u))[1:][u[1:, 0] < 0.93]
        new = np.vstack([tail(a, 0)[::-1], q[a:b + 1], tail(b, len(q) - 1)])
        if legit is not None and any(tree.query(p)[0] > 0.35 and not legit(p) for p in (new[0], new[-1])): continue
        drawn.append(new)
    return drawn


def piece(**kw):
    c = dict(P, **kw); a, e, k = np.radians(c["azim"]), np.radians(c["elev"]), c["k"]
    def page(x, y, T):
        return np.stack([(x * np.cos(a) - y * np.sin(a)) * k + c["ox"],
                         ((x * np.sin(a) + y * np.cos(a)) * np.sin(e) + T * c["kT"] * np.cos(e)) * k + c["oy"]], axis=-1)
    def fan(r0, al, T, closing=None):
        """Page points of the rays with signed directions al at the times T. After a ray has ended it follows the end of the front
        (closing: times, x of the crease behind the hole and then of r = 0), so that the sheet stays closed."""
        u, inv = np.unique(np.abs(al), return_inverse=True); R = rays(r0, u, T[-1]); F = np.empty((len(al), len(T), 2)); E = np.array([w[-1, 2] for w in R])
        for i, (j, s) in enumerate(zip(inv, np.sign(al) + (al == 0))):
            w = R[j]; m = np.r_[True, np.diff(w[:, 2]) > 1e-12]; q = PchipInterpolator(w[m, 2], w[m, :2])(np.minimum(T, E[j]))
            if closing is not None: z = T > E[j]; q[z] = np.column_stack([np.interp(T[z], *closing), 0 * T[z]])
            F[i] = page(q[:, 0], s * q[:, 1], T if closing is not None else np.minimum(T, E[j]))
        return F, E[inv]
    ab = escape_angle(c["rb"]); life = -G_out(c["rr"]); T = np.arange(0, c["T1"], 0.02)
    on = lambda F: (F[..., 0] > 0) & (F[..., 0] < W) & (F[..., 1] > 0) & (F[..., 1] < H)

    # the two sheets as opaque surfaces
    (h, al), = cone(c["rb"], [c["Te"]], 0.01, angles=True); d = arclen(h); top = np.interp(ab, al, d)
    x = np.linspace(-top, top, 401); ang = np.interp(np.abs(x), d, al) * np.sign(x); ang[0], ang[-1] = -ab, ab
    B, _ = fan(c["rb"], ang, T); blk = TopMost(B[:, ::4], T[::4])
    x = np.r_[0, np.geomspace(1e-4, np.pi, 1500)]; w = rays(c["rr"], x, life + 1); te = np.array([v[-1, 2] for v in w]); xe = np.array([v[-1, 0] for v in w])
    te[0] = life; o = np.argsort(te); closing = (te[o], xe[o]); TR = np.arange(0, life, 0.005)
    half = np.r_[0, np.geomspace(3e-5, np.pi, 700)]; half[-1] = np.pi
    R, ER = fan(c["rr"], np.r_[-half[::-1], half[1:]], TR, closing); red_ = TopMost(R[:, ::8], TR[::8])
    hide_b = lambda q, t: (t < blk.at(q) - 0.5) | (t < red_.at(q))
    def seen(F, t, hide, E=None): return np.array([on(q) & ~hide(q, t) & (t < (np.inf if E is None else E[i])) for i, q in enumerate(F)])

    def show(strokes, hide):
        out = []
        for q, t in strokes:
            d = arclen(q); m = np.r_[True, np.diff(d) > 1e-9]; e = np.arange(0, d[-1], 0.08); q, t = np.column_stack([np.interp(e, d[m], q[m, i]) for i in (0, 1)]), np.interp(e, d[m], t[m])
            v = (q[:, 0] > -1) & (q[:, 0] < W + 1) & (q[:, 1] > -1) & (q[:, 1] < H + 1) & ~hide(q, t)
            for s0, s1 in runs_of(v):
                p = q[s0:s1]; keep = np.r_[True, np.diff((arclen(p) / 0.2).astype(int)) > 0]; keep[-1] = True
                if arclen(p)[-1] > 1.0: out.append(p[keep])
        return out
    # black: the two last rays that still escape (L/E = 3 sqrt 3), the edges of the white; then whole rays from the lamp to the frame,
    # evenly spaced where they leave the sheet
    n, at = even(ang, B, T, seen(B, T, hide_b), c["sb"], "exit", c["block"], c["blur"])
    F, _ = fan(c["rb"], at(np.arange(n + 1) / n), T); edges = show([(F[0], T), (F[-1], T)], hide_b)
    black = lay(edges, show([(F[i], T) for i in halving(n, c["block"]) if 0 < i < n], hide_b), c["sf"], c["L"], 15.0, free_end=lambda p: True, left_first=True)
    # red: first the two edges of the sheet, its outline and the line along which its near half turns under, up to the last light at r = 0
    im = gaussian_filter((red_.a > -1).astype(float), 3); edge = max(contour_generator(z=im).lines(0.5), key=len)[::3] * PX
    pole = page(np.array([0.0]), np.array([0.0]), life)[0]; mid = len(half) - 1; near, far = TopMost(R[:mid + 1, ::8], TR[::8]), TopMost(R[mid:, ::8], TR[::8])
    rows = np.arange(0, int(pole[1] / PX)); g = (near.a[rows] > -1).any(1); y = rows[g] * PX
    fold = np.vstack([np.column_stack([gaussian_filter1d((near.a[rows[g]] > -1).argmax(1) * PX, 30, mode="nearest"), y])[::4], pole])
    lip = cKDTree(np.vstack(edges))
    def cut(q):                                                      # an edge line is cut only by the black lip in front of it
        t = red_.at(q); i = np.flatnonzero(t < 0); ok = np.flatnonzero(t > 0)
        if len(i): t[i] = t[ok[cKDTree(q[ok]).query(q[i])[1]]]
        v = (t > blk.at(q)) & on(q) & (lip.query(q)[0] > 0.1); j = np.flatnonzero(~v)
        if len(j) and np.hypot(*(q[0] - q[-1])) < 1: q = np.vstack([q[j[0]:-1], q[:j[0] + 1]]); v = np.r_[v[j[0]:-1], v[:j[0] + 1]]
        return [q[s0:s1] for s0, s1 in runs_of(v) if arclen(q[s0:s1])[-1] > 5]
    frame = cut(edge) + cut(fold); red = list(frame); m = []
    def under(q, t): return ((q[:, 1] < pole[1]) & (np.abs(q[:, 0] - np.interp(q[:, 1], fold[:, 1], fold[:, 0]) - 1.5) < 1.5)) | (near.at(q) > -1)      # behind the near half
    near_lip = lambda p: lip.query(p)[0] < 0.8
    def beside(q):                                                   # runs along the lip, almost touching it
        v = np.gradient(q, axis=0) if len(q) > 2 else q; d, i = lip.query(q); l = np.vstack(edges); w = l[np.minimum(i + 1, len(l) - 1)] - l[np.maximum(i - 1, 0)]
        return (d < 0.3) & (np.abs((v * w).sum(1)) > 0.97 * np.hypot(*v.T) * np.hypot(*w.T))
    for sgn, side in ((-1, near), (1, far)):
        def hide(q, t): return (t < side.at(q) - c["tol"]) | (t < red_.at(q) - 0.3) | (t < blk.at(q)) | (lip.query(q)[0] < 0.1) | (under(q, t) if sgn > 0 else False)
        ang = (sgn * half)[:: sgn]; F, E = fan(c["rr"], ang, TR, closing); k_, at = even(ang, F, TR, seen(F, TR, hide, E), c["sr"], "wide", c["rblock"], 4)
        F, E = fan(c["rr"], at(np.arange(k_ + 1) / k_), TR, closing); m.append(k_); mine = list(frame) if sgn < 0 else frame + red[len(frame):len(frame) + 1]          # the ray aimed straight out belongs to both
        base = len(mine)
        for i in halving(k_, c["rblock"])[0 if sgn < 0 else 1:]:
            g = TR < E[i]; q, t = np.vstack([F[i][g], page(np.array([0.0]), np.array([0.0]), E[i])]), np.r_[TR[g], E[i] + 0.3]          # up to its own end at r = 0
            mine = lay(mine, [p[s0:s1] for p in show([(q, t)], hide) for s0, s1 in runs_of(~beside(p))], c["sr0"] if sgn < 0 else c["sr1"], c["Lr"], 6.0 if sgn < 0 else 3.0, lens=25.0, free_end=near_lip, legit=lambda p: near_lip(p) or np.hypot(*(p - pole)) < 1.5)
        red += mine[base:]
    print("leaves", n, m)
    return {"layers": [("light that leaves", BLACK, black), ("light that does not", RED, red)], "bounds": (0, 0, W, H)}
