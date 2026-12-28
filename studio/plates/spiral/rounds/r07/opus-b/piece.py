"""One-line spiral, round 7, line B: ONE THREAD, TWO SKIES. Lengths in page mm, M = 1, seen at INCL.

A single thread of gas comes in from far behind the hole, is wound up and falls through the horizon.
Black: the thread by light that passes over the hole. Red: the same thread by light that passes under it (travel time ignored).
Each is ONE pen stroke: it crosses the page frame once, and next touches nothing but its own image of the horizon.
The disk is a gauze: nothing hides anything, so both strokes are whole."""
import sys; from pathlib import Path
import numpy as np
sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if p.name == "spiral") / "data"))
import physics as P

TAU = 2 * np.pi
INCL = np.radians(77)
S, AT, ROLL = 6.8, (178.5, 114.0), np.radians(30)    # mm per M; the hole's centre on the page; the camera's roll
TURNS = 4.75                              # turns from the entrance to r = 6M
P0, P1, BOW = 2.0, 17.0, 1.0              # inner lane (M per turn at 6M), semi-latus rectum of the outermost turn, its growth law
ECC, EPOW, APSE = .45, 1.0, np.radians(9)     # eccentricity of the outermost turn; azimuth of the far end: pi + APSE
INTO = .10                                # radians of azimuth over which the straight arrival bends into the winding
PHIN = np.pi + np.radians(3)              # azimuth from which it arrives (pi = straight behind the hole)
WAVE, CLEAR, POWER = 1.05, 1.1, .2         # wavelength at the peak; bare paper between turns; tone = (F/Fmax)^POWER
CAP, OPEN = 40., .30                       # mm: widest lane used for the swing; how fast the lane opens after the frame
DIM = .003                                # light level where the trembling sets in
PEAK = P.flux_peak(INCL)

_fr = np.linspace(6, 2, 4001); _fall = P.plunge(_fr, P.inflow(P0))      # free fall from 6M, same slope as the winding there
PHI0 = PHIN; PHI6 = PHI0 + TAU * TURNS; PHI1 = PHI6 + _fall[-1] * (1 - 1e-6)


def radius(phi, t=0.0):
    """t shifts the line outward by t turns (0 = the thread itself). r of the thread at unwrapped azimuth phi (r falls as phi grows). 1/r = (1 + e cos)/p, turns shrinking and rounding to r = 6."""
    here, phi = phi, phi - TAU * t
    x = np.clip((PHI6 - phi) / TAU, 0, None); f = x / TURNS
    q = P0 * TURNS / (P1 - 6)
    p = 6 + (P1 - 6) * (q * f + (1 - q) * f ** (1 + BOW))
    e = ECC * f ** EPOW * np.clip(x / .6, 0, 1) ** 2 
    u = (1 + e * np.cos(here - APSE)) / p * -np.expm1(-np.clip(here - PHI0, 0, None) / INTO)
    out = 1 / np.maximum(u, 1 / 400)
    return np.where(phi < PHI6, out, np.interp(phi - PHI6, _fall, _fr))


def cum(y, a): return np.r_[0, np.cumsum((y[1:] + y[:-1]) / 2 * np.diff(a))]


def page(xy):
    c, q = np.cos(ROLL), np.sin(ROLL)              # y runs down the page; positive roll lifts the right-hand side
    return np.column_stack([AT[0] + c * xy[:, 0] + q * xy[:, 1], AT[1] - q * xy[:, 0] + c * xy[:, 1]])


def mean(n, step=1e-3):
    a0, a1 = P.sky_angle(np.array([PHI0 + 1e-4, PHI1]) - n * np.pi, INCL)
    a = np.linspace(a0, a1, int((a1 - a0) / step)); r = radius(P.azimuth(a, INCL) + n * np.pi)
    m = P.b(n, a, r, INCL) * S; return a, r, page(np.column_stack([m * np.sin(a), m * np.cos(a)]))


def horizon(n):
    a = np.linspace(0, TAU, 1441); m = P.b(n, a, np.full_like(a, 2.), INCL) * S
    return page(np.column_stack([m * np.sin(a), m * np.cos(a)]))


def thread(n):
    """The trembling thread in image n (0 over the hole, 1 under it): one polyline on the page, ending with one lap of the horizon."""
    a0, a1 = P.sky_angle(np.array([PHI0 + 1e-4, PHI1]) - n * np.pi, INCL)
    phi = lambda a: P.azimuth(a, INCL) + n * np.pi
    lnb = lambda a, t: np.log(P.b(n, a, np.clip(radius(phi(a), t), 2, 400), INCL) * S)
    slope = lambda a, t: (lnb(a + 2e-3, t) - lnb(a - 2e-3, t)) / 4e-3
    rise = lambda a, t: (lnb(a, t + 2e-3) - lnb(a, t - 2e-3)) / 4e-3
    def drift(a, t):                               # the swing runs square to the turns
        k = slope(a, t); return -k * rise(a, t) / (1 + k * k)

    a = np.linspace(a0, a1, int((a1 - a0) / 1e-3)); m = np.exp(lnb(a, 0)); k = slope(a, 0)
    along = m * np.sqrt(1 + k * k)                 # mm of line per radian
    s = cum(along * 26 / WAVE, a); a = np.interp(np.arange(0, s[-1]), s, a)
    m = np.exp(lnb(a, 0)); k = slope(a, 0); r = radius(phi(a)); along = m * np.sqrt(1 + k * k)
    F = P.flux(n, a, r, INCL)[0] / PEAK; tone = F ** POWER * F / (F + DIM)    # rises with the light we receive, softly from zero
    gap = [m * np.abs(np.exp(lnb(a, t) - lnb(a, 0)) - 1) / np.sqrt(1 + k * k) for t in (1, -1)]      # mm to each neighbour
    mid = page(np.column_stack([m * np.sin(a), m * np.cos(a)]))
    off = np.flatnonzero((mid[:, 0] <= 15) | (mid[:, 0] >= 282) | (mid[:, 1] <= 15) | (mid[:, 1] >= 195))
    since = cum(along, a); since = np.maximum(since - since[off[-1] if len(off) else 0], 0)
    lane = np.minimum(CAP, OPEN * since)           # the first turn has no outer neighbour: its lane opens from nothing at the frame
    share = [.5 * np.clip(1 - CLEAR / np.maximum(g, 1e-6), 0, 1) * np.minimum(1, lane / np.maximum(g, 1e-6)) for g in gap]
    swing = sum(h * g for h, g in zip(share, gap)) * tone                 # mm, crest to trough
    f = np.clip((swing - .1) / .3, 0, 1); f = f * f * (3 - 2 * f)         # thinner than the pen: drawn straight
    d1, d2 = [np.gradient(v, a) for v in (m * np.sin(a), m * np.cos(a))]; bend = np.abs(np.gradient(np.unwrap(np.arctan2(d2, d1)), a)) / along
    pack = np.clip(1 - bend * share[1] * gap[1] * tone, .35, 1)           # round the tips the strands fan: count them where they are closest
    x = TAU * cum(along * pack / WAVE, a)
    c = .42 * np.clip(swing / WAVE - .9, 0, 1.6) / 1.6                    # tall waves: parallel strands, round crests
    th = x.copy()
    for _ in range(40): th -= (th - c * np.sin(2 * th) - x) / (1 - 2 * c * np.cos(2 * th) + .15)
    w = np.sin(th); goal = np.where(w > 0, share[0], share[1]) * tone * f * w
    b, h = a.copy(), goal / 8
    for i in range(8): b += h * drift(b + h / 2 * drift(b, i * h), (i + .5) * h)
    q = np.exp(lnb(b, goal))
    e = np.linspace(a[-1], a[-1] + TAU, 1441); z = P.b(n, e, np.full_like(e, 2.), INCL) * S       # one lap of the horizon, closed
    xy = page(np.vstack([np.column_stack([q * np.sin(b), q * np.cos(b)]), np.column_stack([z * np.sin(e), z * np.cos(e)])]))
    on = (xy[:, 0] > 15) & (xy[:, 0] < 282) & (xy[:, 1] > 15) & (xy[:, 1] < 195)
    cuts = np.flatnonzero(np.diff(on.astype(int)))
    global LOG; LOG = "no crossing" if not len(cuts) else (f"{len(cuts)} crossings at {xy[cuts[0]].round(0)} r {r[cuts[0]]:.0f}, x {xy[cuts[0]+1:, 0].min():.0f}..{xy[cuts[0]+1:, 0].max():.0f} y {xy[cuts[0]+1:, 1].min():.0f}..{xy[cuts[0]+1:, 1].max():.0f}")
    if len(cuts) == 1: print("black red".split()[n], "frame crossings", [(xy[i].round(1).tolist(), round(float(r[min(i, len(r) - 1)]), 1)) for i in cuts],
          f"end {xy[-1].round(1)}, tallest swing {(swing * f)[on[:len(a)]].max():.1f}")
    first = 0 if not len(cuts) else max(cuts[-1] + 1, int(np.argmax(r < 395)))
    return xy[first:] * [1, -1]


def piece():
    return {"layers": [("over", "#111111", [thread(0)]), ("under", "#c8102e", [thread(1)])], "bounds": P.BOUNDS}
