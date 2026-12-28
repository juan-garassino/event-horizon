"""Wound Spokes, r08 opus-a: TWO FANS, WOUND, AND THE LINES THE HOLE HAS CAUGHT. Finishes r07/opus-a.

Two broad fans of gas are painted on opposite sides of the hole and ruled with nested chevrons: straight lines parallel to the
fan's two edges, meeting in a rounded tip on its middle line. The gas orbits for a time T and the sheet is what the camera sees
(bent light, light travel time). Every pen says what is happening to a line, and the code picks it from that fact alone:
  BLACK  free: chevrons still whole, tip and all, in orbit.
  BLUE   caught: chevrons whose tip has come down to the horizon. Outside they are two flanks; over the horizon each is closed again
         by the flat upright cut through the horizon that stands on the two places where its flanks are last seen.
  RED    falling: every stretch of any line whose gas is inside 6M, where no orbit holds.
So a caught line is one line: frame, 6M (turns red), hook, horizon (blue again), hook, 6M, frame. The rim of the eye is not drawn:
it is the red hooks themselves, each creeping on along the horizon, as frozen gas does, until it touches the next one."""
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


SHOW = False
ROUND = 0.45       # tip rounding of a painted chevron, as a fraction of its distance from the hole


def chevron(d, mid, half, T, inc, scale, box, r_in, tol, rounds=8):
    """Seen image of one painted chevron: tip at distance d from the hole on the fan's middle azimuth `mid`, both arms
    parallel to the fan's edges at mid +- half. Returns (pieces, fell): two pieces if its tip has gone through the horizon."""
    e = ROUND * d                                             # rounded tip, so that shear does not pull it into a needle
    def place(s):
        x = d + (np.sqrt(s * s + e * e) - e) * np.cos(half); y = s * np.sin(half)
        r, phi = seen(np.maximum(np.hypot(x, y), 2.0001), mid + np.arctan2(y, x), T, inc)
        return r, ph.sky(0, phi, r, inc)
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
    return out, not ok.all()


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


def cut(q, r_c=6.0):
    """Cut a line (x, y, r) exactly where its gas crosses r = r_c. Returns (outside pieces, inside pieces) that share the point."""
    r = q[:, 2] - r_c; k = np.flatnonzero(r[1:] * r[:-1] < 0); out, ins = [], []
    f = r[k] / (r[k] - r[k + 1]); P = q[k] + f[:, None] * (q[k + 1] - q[k]); start = 0; head = np.empty((0, 3))
    for j, p in list(zip(k, P)) + [(len(q) - 1, None)]:
        seg = np.vstack([head, q[start:j + 1]] + ([p[None]] if p is not None else []))
        (ins if np.median(seg[:, 2]) < r_c else out).append(seg[:, :2])
        if p is not None: head = p[None]
        start = j + 1
    return out, ins


_G = np.linspace(1e-3, np.pi - 0.05, 700)
_B = ph.rays._solve(_G, np.full(700, 2.0 + 1e-9))


def on_horizon(s, inc):
    """Sky image of unit vectors s on the sphere r = 2M (x to the camera's side, y right, z the disk's axis)."""
    n = np.array([np.sin(inc), 0, np.cos(inc)]); up = np.array([-np.cos(inc), 0, np.sin(inc)]); g = np.arccos(np.clip(s @ n, -1, 1))
    f = np.interp(g, _G, _B) / np.maximum(np.sin(g), 1e-9)
    return np.c_[f * s[:, 1], f * (s @ up)]


def disk_azimuth(xy, inc):
    """Azimuth on the disk (radians, 0 to 2 pi) of a point of the sky image."""
    return float(np.mod(ph.rays.azimuth(np.arctan2(xy[0], -xy[1]), inc), 2 * np.pi))


def hooks(caught, r_land, touch, inc, scale, blend=3.0):
    """The caught lines, trimmed so that the hooks close the rim themselves. A hook lands where its gas is seen at r_land; its tail then
    keeps creeping along the horizon, against the orbit, with r still falling. It is followed until it touches (`touch` mm) the
    next hook it meets, and ends there; over its last few mm (`blend` or more) it is led the remaining `touch` mm (less than a pen width) onto that
    hook, so the two run into one line. Returns the lines and, for each chevron, the two azimuths where its flanks land."""
    arm = []                                                              # (landing azimuth, chevron, points from the hole outward, landing index)
    for n, pieces in enumerate(caught):
        if len(pieces) == 1: k = int(np.argmin(pieces[0][:, 2])); pieces = [pieces[0][:k + 1], pieces[0][k:]]    # its tip is still seen, at the rim
        for q in pieces:
            q = q[::-1] if q[-1, 2] < q[0, 2] else q; i = int(np.argmax(q[:, 2] >= r_land)); arm.append((disk_azimuth(q[i], inc), n, q, i))
    arm.sort(key=lambda a: a[0]); lands = [[] for _ in caught]; N = len(arm); start = [0] * N; near = lambda q: q[q[:, 2] < 3][:, :2] * scale
    for _ in range(6):                                                    # a tail may only end on a stretch that is itself kept: repeat until nothing changes
        old = list(start)
        for j, (phi, n, q, i) in enumerate(arm):
            o = densify(near(arm[j - 1][2][old[j - 1]:]), 0.03); gap = cKDTree(o).query(q[:i + 1, :2] * scale)[0]
            hit = np.flatnonzero(gap < touch); start[j] = int(hit[-1]) if len(hit) else int(np.argmin(gap))
        if start == old: break
    raw = [a[2][k:] for a, k in zip(arm, start)]; lines = raw
    for _ in range(4):                                                    # the hook it is led onto has been led itself: repeat, so that ends lie on the final lines
        new = []
        for j, q in enumerate(raw):
            o = densify(near(lines[j - 1]), 0.02); end = o[cKDTree(o).query(q[0, :2] * scale)[1]] / scale
            L = np.r_[0, np.cumsum(np.hypot(*np.diff(q[:, :2], axis=0).T))] * scale; creep = L[arm[j][3] - start[j]] if arm[j][3] > start[j] else 0
            w = np.clip(1 - L / np.clip(0.6 * creep, blend, 9), 0, 1); w = w * w * (3 - 2 * w)                 # a long tail is led in more slowly
            new.append(np.c_[q[:, :2] + w[:, None] * (end - q[0, :2]), q[:, 2]])
        lines = new
    for phi, n, *_ in arm: lands[n].append(phi)
    return lines, lands


def upright(p1, p2, inc, n=500):
    """The flat upright cut through the horizon that stands on the azimuths p1 and p2 of its equator, as the camera sees it."""
    a, b = (np.array([np.cos(p), np.sin(p)]) for p in (p1, p2)); t = (1 - np.cos(np.linspace(0, np.pi, n)))[:, None] / 2
    q = a * (1 - t) + b * t; return on_horizon(np.c_[q, np.sqrt(np.maximum(1 - (q ** 2).sum(1), 0))], inc)


def landings(d, mid, half, T, inc, r_land):
    """Azimuths where the two flanks of the chevrons with tips at distances d are seen at r_land: rows (first flank, second flank)."""
    out, e = [], ROUND * d
    for sign in (-1, 1):
        def place(s):                                                      # s: one row of distances along the flank for every chevron
            x = d[:, None] + (np.sqrt(s * s + e[:, None] ** 2) - e[:, None]) * np.cos(half); y = sign * s * np.sin(half)
            r, phi = seen(np.maximum(np.hypot(x, y), 2.0001).ravel(), (mid + np.arctan2(y, x)).ravel(), T, inc); return r.reshape(s.shape), phi.reshape(s.shape)
        s = np.broadcast_to(np.linspace(0, 12, 121), (len(d), 121)); k = np.argmax(place(s)[0] >= r_land, axis=1); hi = s[0][k][:, None]; lo = s[0][np.maximum(k - 1, 0)][:, None]
        for _ in range(16): m = (lo + hi) / 2; far = place(m)[0] >= r_land; lo, hi = np.where(far, lo, m), np.where(far, m, hi)
        out.append(place(hi)[1][:, 0])
    return np.column_stack(out)


def close_over(rim, pair, inc, scale, ease=14.0):
    """One caught line over the horizon: its upright cut, begun and ended exactly on the red rim. The rim is the image of gas at 2.00 to 2.05M,
    not of 2M itself; that gap, at most a pen width on the page, is eased in over the first `ease` percent of the cut."""
    q = upright(*pair, inc); L = np.r_[0, np.cumsum(np.hypot(*np.diff(q, axis=0).T))] / 1.0; t = L / L[-1]; r = np.linspace(2.0002, 2.4, 400)
    for p, w in ((pair[0], t), (pair[1], 1 - t)):
        out = ph.sky(0, np.full(400, p), r, inc); e = out[np.argmax(rim.query(out * scale)[0] < 0.05)]
        q = q + (e - (q[0] if w is t else q[-1])) * np.clip(1 - w / (ease / 100), 0, 1)[:, None] ** 2
    return q


def eye(rim, dists, fans, T, inc, r_land, scale, gap, cap=3.0):
    """All lines over the horizon, as pairs of azimuths, and their images. The caught chevrons of the two fans nest from opposite sides, so their
    cuts never cross. Between two of them the ruling is carried on: inside a fan by the chevrons painted in between (their flanks would
    lie closer than a pen outside), across the unpainted gap by even steps from one fan's outermost line to the other's. Lines are
    `gap` mm apart at their tightest (all but 15 % of their length is wider), and on into the two small caps, up to the last cut longer than `cap` mm."""
    P, know = [], []
    for k, ((mid, half), ds) in enumerate(zip(fans, dists)):
        d = np.linspace(ds[0], ds[-1] + 0.5, 141); p = landings(d, np.radians(mid), np.radians(half), T, inc, r_land); ok = p[:, 1] - p[:, 0] > 0.05
        P.append(p[ok] if not k else p[ok][:, ::-1]); know.append(np.interp(ds, d[ok], np.arange(ok.sum())))    # the other fan, seen from the first one's side
    P[1] = P[0][0] + np.angle(np.exp(1j * (P[1] - P[0][0]))); f = np.linspace(0, 1, 81)[1:-1, None]; n = len(P[0])
    allp = np.vstack([P[0][::-1], P[0][0] + f * (P[1][0] - P[0][0]), P[1]])                        # one family, from the first fan's small end to the other's
    fixed = np.sort(np.r_[n - 1 - know[0], n + len(f) + know[1]]); i = np.arange(len(allp)); curves = [upright(*p, inc, 160) * scale for p in allp]
    near = [cKDTree(densify(c, 0.05)).query(densify(o, 0.25))[0] for o, c in zip(curves, curves[1:])]
    u, v = (np.r_[0, np.cumsum([np.quantile(x, k) for x in near])] for k in (0.15, 0.5)); at = np.interp(fixed, i, u); out = []
    for a, b in zip(at[:-1], at[1:]): out += list(a + (b - a) * np.arange(m := max(int(round((b - a) / gap)), 1)) / m)
    first, last = np.interp((fixed[0], fixed[-1]), i, v); caps = np.r_[np.arange(first - gap, 0, -gap), np.arange(last + gap, v[-1], gap)]
    out += [at[-1]] + list(np.interp(caps, v, u))                                                # the two small caps go by the middle of the gaps
    if SHOW: print("dome steps, mm:", np.round(np.diff(at), 2))
    pairs = [(np.interp(x, u, allp[:, 0]), np.interp(x, u, allp[:, 1])) for x in sorted(out)]; lines = [close_over(rim, p, inc, scale) for p in pairs]
    return [q for q in lines if np.hypot(*np.diff(q, axis=0).T).sum() * scale > cap], pairs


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


RULED = (0.3870, 0.4507)     # the ruling law is measured with the hole here on the page, so that moving the window by a mm changes no line


def shown(strokes, b, scale):
    """Length in mm of the part of the strokes that is on the page."""
    return sum(len(on_page([q], b, scale)) for q in strokes) * 0.05


def piece(incl=60, T=117, fans=((62.5, 73.5), (242.5, 73.5)), gap=0.478, d0=0.45, d1=60.0, width=40.75, ex=0.38625, ey=0.44376, r_land=2.05, r_deep=2.0003,
          touch=0.3, tol=0.12, share=0.06, nf=7, first=0.5, last=57.5, even=0.65, w_min=0.9, graze=8.0, eye_gap=0.6, show=False):
    inc = np.radians(incl); b = window(width, ex, ey); box = (b[0] - 1, b[1] - 1, b[2] + 1, b[3] + 1); scale = 267 / width
    draw = lambda d, mid, half, tol: chevron(d, np.radians(mid), np.radians(half), T, inc, scale, box, r_deep, tol)
    law = ruling(fans, d0, d1, gap, draw, window(width, *RULED), scale, share); caught, dists, free = [], [], []
    for mid, half in fans:
        ds = fallen(half, nf, first, last, even); more = levels(ds, law, d1, draw, mid, half, scale, w_min); dists.append(ds)
        if show: print(mid, np.round(ds + more[:8], 2), "fold mm", [round(fold(draw(d, mid, half, 0.3)[0][0], scale), 1) for d in more[:8]])
        caught += [draw(d, mid, half, 0.05)[0] for d in ds]
        for d in more:
            p = draw(d, mid, half, tol)[0]
            if shown([q[:, :2] for q in p], b, scale) >= graze: free += p                        # else only its nose touches the frame: off the page
    blue, black, red = [], [], []; lines, lands = hooks(caught, r_land, touch, inc, scale)
    for group, pen in ((lines, blue), (free, black)):
        for q in group: o, i = cut(q); pen += o; red += i
    rim = cKDTree(np.vstack([densify(q[q[:, 2] < 2.6][:, :2] * scale, 0.02) for q in lines]))
    over, pairs = eye(rim, dists, fans, T, inc, r_land, scale, eye_gap)
    if show: print("landings", [np.round(np.degrees(x), 1).tolist() for x in lands], len(over), "lines over the horizon")
    return {"layers": [("free", BLACK, to_frame(black, b)), ("caught", BLUE, to_frame(blue, b) + over), ("falling", RED, to_frame(red, b))], "bounds": b}
