"""Wound Spokes, r07 opus-a: TWO FANS, WOUND, AND WHERE THEY END. Finishes r06/opus-a.

Two broad fans of gas are painted on opposite sides of the hole and ruled with nested chevrons: straight lines parallel to the
fan's two edges, meeting in a rounded tip on its middle line. The gas orbits for a time T and the sheet is what the camera sees
(bent light, light travel time). Every pen says what is happening to a line, and the code picks it from that fact alone:
  BLACK  what stays: chevrons still whole, in orbit; and the horizon itself, whose own meridians fill the eye (no spin, no winding).
  BLUE   held by the hole: chevrons whose tip has gone through the horizon, so each is two lines running into it.
  RED    falling: every stretch of any line, blue or black, whose gas is inside 6M, where no orbit holds.
Nothing stops in the eye. A line comes from the frame, turns red at 6M, hooks back where the gas is seen to freeze, and runs on
as the horizon's meridian through that very spot, up to the pole."""
import importlib.util
from pathlib import Path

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


ROUND = 0.30       # tip rounding of a painted chevron, as a fraction of its distance from the hole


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


def iris(ends, inc, r_in, scale, step=11.5, ease=12.0, cover=0.17):
    """The eye: the horizon's own meridians, from the rim to the pole. One goes through every place where a line is last seen, so
    each hook runs on as a spoke; where bare gas fell in, the same spacing is carried on (about `step` degrees at most).
    The 0.05M between r_in and the horizon, one pen width on the page, is taken up over the first `ease` degrees of a spoke.
    At the pole every second spoke stops where its two neighbours have closed over it (`cover` mm away on both sides), then every
    second of the rest, and once more: the paper is solid ink there already, so no end shows and few passes cross one point."""
    f = np.sort(np.mod([ph.rays.azimuth(np.arctan2(e[0], -e[1]), inc) for e in ends], 2 * np.pi)); full = []
    for p, w in zip(f, np.diff(np.r_[f, f[0] + 2 * np.pi])): full += list(p + w * np.arange(m := max(int(np.ceil(np.degrees(w) / step - 0.35)), 1)) / m)
    out, th = [], np.linspace(0, np.pi / 2, 1200); rim = ph.sky(0, np.array(full), np.full(len(full), r_in), inc)
    for p, e in zip(full, rim):
        q = on_horizon(np.c_[np.cos(th) * np.cos(p), np.cos(th) * np.sin(p), np.sin(th)], inc)
        out.append(q + (e - q[0]) * np.clip(1 - th / np.radians(ease), 0, 1)[:, None] ** 2)
    near = lambda q, o: cKDTree(o).query(q)[0] * scale; live = list(range(len(out)))
    for _ in range(3):
        for i in range(1, len(live), 2):
            q, l, r = (out[live[j % len(live)]] for j in (i, i - 1, i + 1))
            out[live[i]] = q[np.maximum(near(q, l), near(q, r)) > cover]
        live = live[::2]
    return out


def shown(strokes, b, scale):
    """Length in mm of the part of the strokes that is on the page."""
    return sum(len(on_page([q], b, scale)) for q in strokes) * 0.05


def piece(incl=60, T=115, fans=((62, 72), (242, 72)), gap=0.478, d0=0.45, d1=60.0, width=40.75, ex=0.3922, ey=0.4549, r_in=2.05, tol=0.12, share=0.06,
          nf=7, first=0.5, last=58., even=0.65, w_min=1.0, graze=8.0, show=False):
    inc = np.radians(incl); b = window(width, ex, ey); box = (b[0] - 1, b[1] - 1, b[2] + 1, b[3] + 1); scale = 267 / width
    draw = lambda d, mid, half, tol: chevron(d, np.radians(mid), np.radians(half), T, inc, scale, box, r_in, tol)
    blue, black, red, ends = [], [], [], []; law = ruling(fans, d0, d1, gap, draw, b, scale, share)
    for mid, half in fans:
        steps = fallen(half, nf, first, last, even); steps += levels(steps, law, d1, draw, mid, half, scale, w_min)
        if show: print(mid, np.round(steps[:14], 2), "fold mm", [round(fold(draw(d, mid, half, 0.3)[0][0], scale), 1) for d in steps[nf:14]])
        for d in steps:
            p, fell = draw(d, mid, half, tol)
            if not fell and shown([q[:, :2] for q in p], b, scale) < graze: continue      # only its nose touches the frame: off the page
            for q in p:
                o, i = cut(q); red.extend(i); (blue if fell else black).extend(o)
                if fell: ends += [e for e in (q[0], q[-1]) if e[2] < r_in + 0.02]
    disc = iris(ends, inc, r_in, scale)
    if show: print(len(ends), "line ends at the horizon,", len(disc), "spokes in the eye")
    return {"layers": [("stays", BLACK, black + disc), ("held by the hole", BLUE, blue),
                       ("falling", RED, red)], "bounds": b}
