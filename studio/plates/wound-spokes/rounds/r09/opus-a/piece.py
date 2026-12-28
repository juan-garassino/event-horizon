"""Wound Spokes, r09 opus-a: THE WHIRL DOES NOT STOP AT THE HORIZON. Built on r08/opus-a.

Outside, as before: two fans of gas ruled with nested chevrons, wound by the orbit, seen by a far camera (bent light, light delay).
New: every caught line is carried on through the horizon to the singularity. The camera's picture ends where its gas is seen at R_J,
just outside 2M; from there the same gas is followed on a surface that starts on the camera's own light cone and stays spacelike down
to r = 0 (ingoing Eddington-Finkelstein time v, in which nothing special happens at 2M). See `inside`.
  BLACK free chevrons   BLUE chevrons whose tip is through the horizon   RED any stretch falling between 6M and 2M."""
import importlib.util
from pathlib import Path

import lens
import numpy as np
from lens import BLACK, BLUE, RED, densify
from scipy.spatial import cKDTree

DATA = next(p for p in Path(__file__).resolve().parents if p.name == "wound-spokes") / "data" / "physics.py"
_s = importlib.util.spec_from_file_location("wound_physics", DATA)
ph = importlib.util.module_from_spec(_s); _s.loader.exec_module(ph)

# Smooth join of slow drift and free fall at 6M: r03/opus, unchanged (tested there in drafts/check_join.py).
WIDTH = 0.3


def drift(r):
    """Inward speed -dr/dt outside 6M."""
    x = np.asarray(r, float) / 6 - 1
    return ph.DRIFT * (1 + x) ** -ph.POW * (1 + (ph.POW + 0.5) * x * np.exp(-x / WIDTH))


def _join():
    from scipy.interpolate import CubicSpline
    r = np.geomspace(6, 200, 60001); f = 1 / drift(r); g = r ** -1.5 * f
    c = lambda y: np.r_[0, np.cumsum((y[1:] + y[:-1]) / 2 * np.diff(r))]
    R = np.r_[2 + np.exp(ph._z), r[1:]]
    A, B = np.r_[ph._A, c(f)[1:]], np.r_[ph._B, c(g)[1:]]
    z = np.log(R - 2); a, b = CubicSpline(z, A), CubicSpline(z, B)
    clock = lambda q: (lambda t: (a(t), b(t)))(np.log(np.asarray(q, float) - 2))
    return clock, lambda q, t: 2 + np.exp(np.interp(clock(q)[0] + t, A, z))


clock, start_radius = _join()
R_MAX = 380.0      # painted lines run this far; the page frame does the cutting


def seen(r0, phi_p, T, inc):
    """Where the camera sees, at time T, the gas painted at (r0, phi_p) at time 0: solves t + delay(phi, r) = T by bisection.
    Beyond 40M the drift moves gas by under 0.005M: bare orbits there. (r05/opus-a, unchanged.)"""
    far = r0 > 40; q0 = np.minimum(r0, 60); A0, B0 = clock(q0)
    def state(t):
        q = np.maximum(start_radius(q0, -t), 2 + 2e-5)
        return np.where(far, r0, q), phi_p + np.where(far, t * r0 ** -1.5, B0 - clock(q)[1])
    lo, hi = np.full(r0.shape, T - 900.0), np.full(r0.shape, T + 900.0)
    for _ in range(30):
        t = 0.5 * (lo + hi); r, phi = state(t); late = t + ph.delay(0, phi, r, inc) > T
        hi = np.where(late, t, hi); lo = np.where(late, lo, t)
    return state(0.5 * (lo + hi))



# ---- through the horizon ------------------------------------------------------------------------------------------------
# Free fall with the momentum of the 6M orbit, u = |dr/dtau|: dphi/dtau = L/r^2 and dv/dtau = (1 + L^2/r^2)/(E + u), v = t + r*,
# both regular at 2M. Tables of what the gas gains from R_J down to r.
R_J, W2 = 2.05, 2 * ph.DRIFT ** 2
_r = R_J * (1 - np.linspace(0, 1, 20001)) ** 2; _r[-1] = 0; _m = (_r[1:] + _r[:-1]) / 2; _dr = -np.diff(_r)
_u = np.sqrt(W2 + (6 / _m - 1) ** 3 / 9)
V_IN = np.r_[0, np.cumsum((1 + 12 / _m ** 2) / (np.sqrt(8 / 9 + W2) + _u) / _u * _dr)]
B_IN = np.r_[0, np.cumsum(ph.L0 / _m ** 2 / _u * _dr)]
S0, FADE, SOFT = 3.2, 1.2, 0.07           # slope dv/dr of the surface deep inside; depth over which it leaves the light cone


class Inside:
    """The surface v(r, phi) that carries the picture from the camera's light cone at R_J to r = 0, and its place on the page.
    Slope at R_J is the cone's own, so lines cross without a corner; the cone's dependence on phi fades with depth."""
    def __init__(self, T, inc):
        p = np.linspace(0, 2 * np.pi, 721); cone = lambda r: T - ph.delay(0, p, np.full(721, r), inc) + ph.tortoise(r)
        self.p, self.v, self.slope = p, cone(R_J), (cone(R_J + 5e-4) - cone(R_J - 5e-4)) / 1e-3; self.mean = self.v[:-1].mean()
        self.rim = ph.sky(0, p, np.full(721, R_J), inc); q = self.rim
        w = q[:-1, 0] * q[1:, 1] - q[:-1, 1] * q[1:, 0]; self.c = ((q[:-1] + q[1:]) * w[:, None]).sum(0) / (3 * w.sum())      # centroid of the horizon's image
    def at(self, y, phi): return np.interp(np.mod(phi, 2 * np.pi), self.p, y)
    def time(self, r, phi):
        x = R_J - r; w = np.exp(-(x / FADE) ** 2)
        return self.mean + w * (self.at(self.v, phi) - self.mean) - S0 * x - (self.at(self.slope, phi) - S0) * SOFT * (1 - np.exp(-x / SOFT))
    def place(self, r, phi):                      # the ring r of the disk plane, laid to scale inside the seen rim
        rim = np.c_[self.at(self.rim[:, 0], phi), self.at(self.rim[:, 1], phi)]; return self.c + (r / R_J)[:, None] * (rim - self.c)
    def fall(self, r0, phi_p):
        """Where on the surface is the gas painted at (r0, phi_p)? r = 0 if it has already met the singularity."""
        A0, B0 = clock(r0); Aj, Bj = clock(R_J); v0, p0 = A0 - Aj + ph.tortoise(R_J), phi_p + B0 - Bj
        lo, hi = np.zeros(r0.shape), np.full(r0.shape, R_J)          # the surface is still ahead of the gas at hi, passed at lo
        g = lambda r: (np.interp(-r, -_r, V_IN), np.interp(-r, -_r, B_IN))
        for _ in range(40):
            m = (lo + hi) / 2; dv, db = g(m); ahead = v0 + dv < self.time(m, p0 + db); hi = np.where(ahead, m, hi); lo = np.where(ahead, lo, m)
        r = (lo + hi) / 2; return np.where(r < 1e-6, 0, r), p0 + g(r)[1]


HOLE = None


ROUND = 0.45       # tip rounding of a painted chevron, as a fraction of its distance from the hole


def chevron(d, mid, half, T, inc, scale, box, r_in, tol, rounds=8):
    """Seen image of one painted chevron: tip at distance d from the hole on the fan's middle azimuth `mid`, both arms
    parallel to the fan's edges at mid +- half. Returns (pieces, fell): two pieces if its tip has met the singularity. fell: its tip is through the horizon."""
    e = ROUND * d                                             # rounded tip, so that shear does not pull it into a needle
    def place(s):
        x = d + (np.sqrt(s * s + e * e) - e) * np.cos(half); y = s * np.sin(half)
        r, phi = seen(np.maximum(np.hypot(x, y), 2.0001), mid + np.arctan2(y, x), T, inc)
        xy = ph.sky(0, phi, r, inc); k = np.flatnonzero(r < R_J)
        if len(k):
            r[k], phi[k] = HOLE.fall(np.maximum(np.hypot(x, y), 2.0001)[k], (mid + np.arctan2(y, x))[k]); xy[k] = HOLE.place(r[k], phi[k])
        return r, xy
    s = 3.0 * np.sinh(np.linspace(-1, 1, 401) * np.arcsinh((R_MAX - d) / 3.0)); r, xy = place(s)
    for _ in range(rounds):
        gap = np.hypot(*np.diff(xy, axis=0).T) * scale; live = np.maximum(r[1:], r[:-1]) > r_in - 0.02
        side = [(xy[:, 0] < box[0]), (xy[:, 0] > box[2]), (xy[:, 1] < box[1]), (xy[:, 1] > box[3])]
        off = np.any([q[1:] & q[:-1] for q in side], axis=0)
        need = np.flatnonzero((gap > tol) & live & ~(off & (gap < 40)))
        if not len(need): break
        k = np.clip(np.ceil(gap[need] / tol).astype(int), 2, 12)
        new = np.concatenate([s[i] + (s[i + 1] - s[i]) * np.arange(1, m) / m for i, m in zip(need, k)])
        rn, xn = place(new); order = np.argsort(np.r_[s, new], kind="stable")
        s, r, xy = np.r_[s, new][order], np.r_[r, rn][order], np.vstack([xy, xn])[order]
    ok = r >= r_in; idx = np.flatnonzero(np.diff(np.r_[0, ok.astype(int), 0])); q = np.c_[xy, r]; out = []
    at = lambda i, j: q[i] + (r_in - r[i]) / (r[j] - r[i]) * (q[j] - q[i])                                  # the point exactly at r_in
    for a, b in zip(idx[::2], idx[1::2]):
        if b - a > 1: out.append(np.vstack(([at(a, a - 1)] if a else []) + [q[a:b]] + ([at(b - 1, b)] if b < len(q) else [])))
    return out, r.min() < 2


def window(width, ex, ey):
    """Page rectangle in M; the hole sits at fractions (ex, ey) from the left and the bottom."""
    h = width * 180 / 267
    return (-ex * width, -ey * h, (1 - ex) * width, (1 - ey) * h)


def on_page(q, b, scale, step=0.05):
    """Points every `step` mm along strokes, in mm, those inside the page only."""
    out = []
    for p in q:
        p = densify(p * scale, step); k = (p[:, 0] > b[0] * scale) & (p[:, 0] < b[2] * scale) & (p[:, 1] > b[1] * scale) & (p[:, 1] < b[3] * scale)
        out.append(p[k])
    return np.vstack(out)


def ruling(fans, d0, d1, gap, draw, b, scale, share=0.05):
    """Tip distances of the chevrons, one list for every fan. The painted step at d is the one that brings neighbours to `gap`
    mm apart on the page at their tightest (all but `share` of their length is wider), measured on trial pairs of chevrons."""
    grid = np.r_[np.linspace(d0, 12, 14), np.geomspace(13.5, d1, 16)]; need = np.full((len(fans), len(grid)), np.nan)
    for i, (mid, half) in enumerate(fans):
        for j, d in enumerate(grid):
            e = 0.03 * d ** 0.5; P, Q = (on_page([q[:, :2] for q in draw(x, mid, half, 0.3)[0]], b, scale) for x in (d, d + e))
            if len(P) < 300 or len(Q) < 300: continue
            need[i, j] = gap * e / np.quantile(cKDTree(Q).query(P)[0], share)
    worst = np.nanmax(np.where(np.isfinite(need), need, 0), axis=0); ok = worst > 0
    k = np.array([1, 2, 1]) / 4; law = np.interp(grid, grid[ok], worst[ok]); law = np.convolve(np.pad(law, 1, mode="edge"), k, "valid")
    return lambda d: float(np.interp(d, grid, law))


def fold(q, scale, back=4.0):
    """How open a hairpin is on the page: its narrowest width in mm, `back` mm behind its tip (the sharpest bend near its innermost gas)."""
    p = q[:, :2] * scale; L = np.r_[0, np.cumsum(np.hypot(*np.diff(p, axis=0).T))]; u = np.arange(max(L[np.argmin(q[:, 2])] - 30, 0), min(L[np.argmin(q[:, 2])] + 30, L[-1]), 0.1)
    P = np.c_[np.interp(u, L, p[:, 0]), np.interp(u, L, p[:, 1])]; w = 8                 # 0.1 mm steps; the turn made within 1.6 mm marks the tip
    a = P[w:-w] - P[:-2 * w]; c = P[2 * w:] - P[w:-w]; k = w + np.argmax(np.abs(np.arctan2(a[:, 0] * c[:, 1] - a[:, 1] * c[:, 0], (a * c).sum(1))))
    m = int(back * 10); return float(np.hypot(*(P[k + 1:k + 5 * m] - P[max(k - m, 0)]).T).min())


def jump_law(out, law, relax=0.12):
    """Step after the last level: the law's, but a wide gap behind it closes gradually, so the ruling ramps instead of jumping."""
    return law + relax * max(out[-1] - out[-2] - law, 0) if len(out) > 1 else law


def levels(before, step, d1, draw, mid, half, scale, w_min):
    """Whole chevrons outward from the fallen ones, one law step apart; a tip that would be sheared into a needle (fold narrower than
    w_min mm on the page) is not painted there but at the next distance where its fold is open."""
    out, d = [], before[-1] + jump_law(before, step(before[-1]))
    while d < d1:
        if d < 16:
            while True:
                p, fell = draw(d, mid, half, 0.3)
                if not fell and fold(p[0], scale) >= w_min: break
                d += 0.1
        out.append(d); d += jump_law((before + out)[-2:], step(d))
    return out


R_FELL = 6.9       # painted radius of the gas now arriving at the horizon


def fallen(half, n, first, last, even=0.6):
    """Tip distances of the n chevrons that have lost their tip. Spaced between two laws: even steps of azimuth where their sides
    cross R_FELL (hooks evenly spaced round the hole, weight `even`) and even steps of distance (an even ruling at the frame)."""
    a = np.sin(np.radians(np.linspace(first, last, n))); return list(R_FELL / np.sin(np.radians(half)) * (even * a + (1 - even) * np.linspace(a[0], a[-1], n)))


def cut(q, r_c):
    """Cut a line (x, y, r) exactly where its gas crosses r = r_c. Returns (outside pieces, inside pieces) that share the point."""
    r = q[:, 2] - r_c; k = np.flatnonzero(r[1:] * r[:-1] < 0); out, ins = [], []
    f = r[k] / (r[k] - r[k + 1]); P = q[k] + f[:, None] * (q[k + 1] - q[k]); start = 0; head = np.empty((0, 3))
    for j, p in list(zip(k, P)) + [(len(q) - 1, None)]:
        seg = np.vstack([head, q[start:j + 1]] + ([p[None]] if p is not None else []))
        (ins if np.median(seg[:, 2]) < r_c else out).append(seg)
        if p is not None: head = p[None]
        start = j + 1
    return out, ins


def gather(lines, scale, touch=0.38, blend=2.5):
    """Lines that end at r = 0 all aim at one point. So that they do not blot, they are gathered like threads: walking inward, a line that
    comes within `touch` mm of one of higher rank ends on it (led there over its last `blend` mm). Rank: every second one gives way first."""
    ends = []
    for i, q in enumerate(lines):
        for flip in (0, 1):
            p = q[::-1] if flip else q
            if p[0, 2] < 0.02: ends.append((i, flip, p))
    ang = [np.arctan2(*(p[np.argmax(p[:, 2] > 0.5), :2] - HOLE.c)[::-1]) for *_, p in ends]; order = np.argsort(ang); n = len(ends)
    rank = np.empty(n, int); rank[order] = [next((b for b in range(5) if (k >> b) & 1), 5) for k in range(n)]
    lines = list(lines); kept = []
    for j in sorted(range(n), key=lambda j: (-rank[j], ang[j])):
        i, flip, p = ends[j]; k = int(np.argmax(p[:, 2] > 1.4)); mm = p[:k, :2] * scale
        if kept:
            tree = cKDTree(np.vstack(kept)); gap, at = tree.query(mm); hit = np.flatnonzero(gap < touch); a = int(hit[-1]) if len(hit) else 0
            end = tree.data[at[a]] / scale; new = p[a:].copy(); L = np.r_[0, np.cumsum(np.hypot(*np.diff(new[:, :2], axis=0).T))] * scale
            w = np.clip(1 - L / blend, 0, 1); w = w * w * (3 - 2 * w); new[:, :2] += w[:, None] * (end - p[a, :2]); p = new
        kept.append(densify(p[p[:, 2] < 1.45][:, :2] * scale, 0.02)); cur = lines[i]
        cur = cur[::-1] if flip else cur; m = len(cur) - len(p); assert m >= 0; lines[i] = p[::-1] if flip else p
        for jj in range(n):                                              # the other end of the same line must see the new points
            if jj != j and ends[jj][0] == i: ends[jj] = (i, ends[jj][1], lines[i][::-1] if ends[jj][1] else lines[i])
    return lines


def fine(p, step):
    """Stands in for the kit's `densify` in this plate only. The kit puts a point every 0.25 mm and then writes every second one, so a
    hook 1 mm across comes out as a polygon. Here a point falls every 0.5 mm on straight runs, as before, and wherever the line has
    turned 6 degrees; a midpoint goes between any two, because the kit drops every second point."""
    p = p[np.r_[True, np.hypot(*np.diff(p, axis=0).T) > 1e-6]]; v = np.diff(p, axis=0); L = np.hypot(*v.T)
    turn = np.abs(np.angle(np.exp(1j * np.diff(np.arctan2(v[:, 1], v[:, 0]))))); bend = np.r_[0, turn] / 2 + np.r_[turn, 0] / 2
    c = np.r_[0, np.cumsum(np.maximum(L / 0.5, np.minimum(bend / np.radians(6), L / 0.08)))]; n = max(int(np.ceil(c[-1])), 2)
    s = np.interp(np.arange(2 * n + 1) / (2 * n) * c[-1], c, np.r_[0, np.cumsum(L)]); d = np.r_[0, np.cumsum(L)]
    return np.column_stack([np.interp(s, d, p[:, 0]), np.interp(s, d, p[:, 1])])


lens.densify = fine


def to_frame(strokes, b, eps=1e-5):
    """Cut strokes exactly on the page frame, so that every end there is flush."""
    lo, hi = np.array(b[:2]) + eps, np.array(b[2:]) - eps; out = []
    for q in strokes:
        v = np.diff(q, axis=0); t0, t1 = np.zeros(len(v)), np.ones(len(v))                      # part of every segment inside the frame
        for k in (0, 1):
            with np.errstate(divide="ignore", invalid="ignore"): a, c = (lo[k] - q[:-1, k]) / v[:, k], (hi[k] - q[:-1, k]) / v[:, k]
            flat = v[:, k] == 0; inside = (q[:-1, k] > lo[k]) & (q[:-1, k] < hi[k])
            t0 = np.maximum(t0, np.where(flat, np.where(inside, 0, 2), np.fmin(a, c))); t1 = np.minimum(t1, np.where(flat, 1, np.fmax(a, c)))
        run = []
        for i in np.flatnonzero(t0 < t1):
            if not run or t0[i] > 0: run = [q[i] + t0[i] * v[i]]; out.append(run)
            run.append(q[i] + t1[i] * v[i])
            if t1[i] < 1: run = []
    return [np.array(q) for q in out]


def shown(strokes, b, scale):
    """Length in mm of the part of the strokes that is on the page."""
    return sum(len(on_page([q], b, scale)) for q in strokes) * 0.05


def piece(incl=60, T=117, fans=((62.5, 73.5), (242.5, 73.5)), gap=0.49, d0=0.45, d1=60.0, width=35.5, ex=0.4035, ey=0.44,
          tol=0.12, share=0.06, nf=7, first=0.5, last=57.5, even=0.65, w_min=0.9, graze=40.0, show=False):
    global HOLE
    inc = np.radians(incl); b = window(width, ex, ey); box = (b[0] - 1, b[1] - 1, b[2] + 1, b[3] + 1); scale = 267 / width; HOLE = Inside(T, inc)
    draw = lambda d, mid, half, tol: chevron(d, np.radians(mid), np.radians(half), T, inc, scale, box, 0.004, tol)
    law = ruling(fans, d0, d1, gap, draw, b, scale, share); caught, free = [], []
    for mid, half in fans:
        ds = fallen(half, nf, first, last, even); more = levels(ds, law, d1, draw, mid, half, scale, w_min)
        if show: print(mid, np.round(ds, 2), np.round(more[:8], 2))
        for d in ds: caught += draw(d, mid, half, 0.05)[0]
        for d in more:
            p = draw(d, mid, half, tol)[0]
            if shown([q[:, :2] for q in p], b, scale) >= graze: free += p
    blue, black, red = [], [], []
    for group, pen in ((gather(caught, scale), blue), (free, black)):
        for q in group:
            o, i = cut(q, 6.0); pen += o
            for x in i: f, deep = cut(x, 2.0); red += f; blue += deep
    flat = lambda g: [q[:, :2] for q in g]
    return {"layers": [("free", BLACK, to_frame(flat(black), b)), ("caught", BLUE, to_frame(flat(blue), b)), ("falling", RED, to_frame(flat(red), b))], "bounds": b}
