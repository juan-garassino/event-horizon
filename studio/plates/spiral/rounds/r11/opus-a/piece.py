"""One-line spiral, round 11, line opus-a: TWO THREADS, ONE HOLE, finished. Follows r10/opus-a. Lengths in page mm, M = 1.

Black: a thread on the disk, by light that reaches us before it crosses the disk's plane. Red: a second thread on the same
disk, by light that crossed that plane once (it went round the hole). One pen stroke each. Tremor height is one scale for
both pens: TALL * (F / Fmax)^POWER, F the observed flux, measured across the thread. No light below 6M: the threads go still and fall.
Along any line of sight the first crossing of the plane is nearer than the second, so black lies in front: a black band
runs whole over the red, its strands part, and the red band goes on beneath it as threads along its own path, one between
each two black strands, together as wide as its light makes it (7 threads at the lower left, 1 where the red is narrow).
On the hole nothing is seen to cross. Black lands on the horizon's equator (the oval) and is wound on over the near half of
the horizon up to its pole. Red lands on the same equator as seen round the back, runs over the dark underside and closes on
the oval, which is exactly where the light that crossed the plane once ends."""
import sys; from pathlib import Path
import numpy as np
sys.path[:0] = [str(Path(__file__).resolve().parent)]
import horizon as H
P = H.P
from scipy.interpolate import PchipInterpolator
from scipy.ndimage import gaussian_filter1d
from scipy.spatial import cKDTree

TAU = 2 * np.pi
INCL = np.radians(74)
S, AT, ROLL = 7.62, (162.7, 108.), np.radians(29.1)     # mm per M; the hole's centre on the page; the camera's roll
TALL, POWER = 16.5, .40                                 # mm: tremor, crest to trough, at F = Fmax; one law for both pens
WAVE, LEAST, SMOOTH = (1.0, 1.08), .92, 16.             # mm: wavelength, black and red; least one at the inner end of a fan; strands turn round the tips over this
CLEAR = 1.0                                             # mm between a black band and the ends of the red threads that come out from under it
STEP, PART = 1.85, .6                                   # mm between those threads; how far the black strands part for them (0: evenly spaced)
ALONG = .5                                              # the red strands next to a black band: 0 square to their own path, 1 along the band's edge
TIGHT, EASE, SOFT = .58, 5., .10                        # mm between turns at the rim of the hole; turns over which they open; M: rounding of the landing
PEAK = P.flux_peak(INCL)
FRAME = np.array([[15, 15], [282, 195.]])
DS, DPHI = .03, 4e-4                                    # mm along the threads

BLACK = dict(laps=4.00625, p0=1.9962, p1=19.7645, bow=.0749, ecc=.0132, apse=.5813, into=.1075, come=.05967)     # laps: arrival to landing
RED = dict(knots=((-8, 112.), (0, 93.), (20, 75.), (45, 68.), (100, 66.), (145, 64.), (165, 57.), (180, 45.), (200, 32.), (230, 20.), (262, 14.6), (300, 10.8), (360, 8.4)), six=1.048)    # sky angle in degrees, r
RIM = np.radians((482., 725.))                          # sky angle over which red goes from the far to the near image of the equator


def cum(y, x): return np.r_[0, np.cumsum((y[1:] + y[:-1]) / 2 * np.diff(x))]
def ramp(x): x = np.clip(x, 0, 1); return x ** 3 * (10 - 15 * x + 6 * x * x)
def arc(p): return np.r_[0, np.cumsum(np.hypot(*np.diff(p, axis=0).T))]

def page(b, a):                                         # y down; the roll lifts the right-hand side
    x, y, c, q = b * S * np.sin(a), b * S * np.cos(a), np.cos(ROLL), np.sin(ROLL)
    return np.column_stack([AT[0] + c * x + q * y, AT[1] - q * x + c * y])

def fall(v, depth):
    """r after falling freely from 6M for the azimuth `depth`; eased onto r = 2 over SOFT."""
    r = np.linspace(6, 2, 4001); f = P.plunge(r, v); end = (r[-1] - r[-40]) / (f[-1] - f[-40])
    q = np.where(depth < f[-1], np.interp(depth, f, r), 2 + (depth - f[-1]) * end)
    return 2 + SOFT * np.logaddexp(0, (q - 2) / SOFT)


def winding():
    """Turns on the hole, from the rim (the horizon's equator) to its pole. At the rim the turns are TIGHT mm apart all the way round and
    open over EASE turns; towards the pole they settle onto true parallels of latitude, one every 90/N degrees.
    Returns (number of turns N, function (turn, azimuth) -> page points)."""
    seen = lambda f, l: page(*H.seen(f, l, np.full(len(f), 2.), INCL)[::-1])
    ph = np.linspace(0, TAU, 2881); E = seen(ph, 0 * ph); O = seen(np.zeros(1), np.full(1, np.pi / 2))[0]; d = E - O; t = np.gradient(E, axis=0)
    th, R, h = np.unwrap(np.arctan2(d[:, 1], d[:, 0])), np.hypot(*d.T), np.abs(d[:, 0] * t[:, 1] - d[:, 1] * t[:, 0]) / np.hypot(*t.T)
    N = h.min() / TIGHT * .985; opened = lambda n: n - EASE * (1 - np.exp(-n / EASE))
    def at(n, phi):
        k = np.mod(phi, TAU); a = N * TIGHT / np.interp(k, ph, h); u = n / N; w = np.interp(k, ph, th)
        p = O + (np.interp(k, ph, R) * (1 - a * u - (1 - a) * opened(n) / opened(N)))[:, None] * np.column_stack([np.cos(w), np.sin(w)])
        return p + (seen(phi, np.pi / 2 * u) - p) * ramp(u)[:, None]
    return N, at


def black(dphi=DPHI):
    """Centre line: (page points, r, sky angle, flux), from the arrival to the pole of the horizon."""
    w = BLACK; start = np.pi + w["come"]; v = P.inflow(w["p0"]); land = start + TAU * w["laps"]; six = land - P.plunge(2., v)[0]
    def out(phi):                                       # r outside 6M: from infinity, ellipses shrinking and rounding to 6M
        x = np.clip((six - phi) / TAU, 0, None); turns = (six - start) / TAU; f = x / turns; q = w["p0"] * turns / (w["p1"] - 6)
        p = 6 + (w["p1"] - 6) * (q * f + (1 - q) * f ** (1 + w["bow"])); e = w["ecc"] * f * np.clip(x / .6, 0, 1) ** 2
        return 1 / np.maximum((1 + e * np.cos(phi - w["apse"])) / p * -np.expm1(-np.clip(phi - start, 0, None) / w["into"]), 1 / 399)
    N, lift = winding()
    phi = np.arange(start + 1e-4, land + TAU * (N - .12), dphi)
    r = np.where(phi < six, out(phi), fall(v, phi - six)); turn = (phi - land) / TAU
    a, b = H.seen(phi, 0 * phi, r, INCL); p = page(b, a); k = turn > .4
    p[k] = lift(turn[k] * ramp((phi[k] - land - 2.9) / 3.2), phi[k])                          # along the equator until red has joined it, then up
    F = np.where(r > 6, P.flux(0, a, np.maximum(r, 6.0001), INCL)[0], 0) / PEAK
    return p, r, a, F

def red():
    w = RED; six = TAU * w["six"]; mid = lambda a: (a + P.azimuth(a, INCL)) / 2              # a parameter that runs evenly at the sides and in front alike
    t, q = np.array(w["knots"]).T; t = np.radians(t); e = .06; p0 = H.FALL * 36 / P.L0; end = P.sky_angle(np.array([six, six + e]), INCL)
    u = PchipInterpolator(mid(np.r_[t, end]), np.r_[1 / q, 1 / 6, 1 / (6 - e * p0)])
    a = np.arange(t[0] + 1e-4, RIM[1], 2e-4); phi = P.azimuth(a, INCL)
    r = np.where(phi < six, 1 / u(mid(np.minimum(a, end[0]))), fall(H.FALL, phi - six))
    m, m0, m1 = mid(a), *mid(RIM); psi = P.sweep_angle(a, INCL) + np.pi * np.clip((m1 - m) / (m1 - m0), 0, 1) ** 2.4        # on the horizon: from its far image to its near one
    F = np.where(r > 6, P.flux(1, a, np.maximum(r, 6.0001), INCL)[0], 0) / PEAK
    return page(H.swept(a, psi, r), a), r, a, F


def resample(p, *more):
    """Even steps of DS along the line, from the last time it comes in over the frame."""
    s = arc(p); o = np.flatnonzero(((p < FRAME[0]) | (p > FRAME[1])).any(1)); i = o[-1] if len(o) else 0
    if len(o):
        with np.errstate(divide="ignore", invalid="ignore"): f = (FRAME - p[i]) / (p[i + 1] - p[i])
        s0 = s[i] + (s[i + 1] - s[i]) * np.nanmax(np.where((f >= 0) & (f <= 1), f, np.nan))
    else: s0 = 0
    t = np.r_[np.arange(s0, s[-1], DS), s[-1]]
    return [np.column_stack([np.interp(t, s, c) for c in p.T])] + [np.interp(t, s, m) for m in more]


def tangent(p):
    g = np.gradient(gaussian_filter1d(p, 8, axis=0, mode="nearest"), axis=0); return np.unwrap(np.arctan2(g[:, 1], g[:, 0]))

def meetings(p, q):
    """Index pairs where the centre lines p and q cross."""
    d, k = cKDTree(q).query(p, distance_upper_bound=.08); c = np.flatnonzero(np.isfinite(d))
    if not len(c): return []
    return [(g[np.argmin(d[g])], k[g[np.argmin(d[g])]]) for g in np.split(c, np.flatnonzero(np.diff(c) > 40) + 1)]


class Pass:
    """Another line Q (centre q, tremor B) passing between the strands of this one, near sample `at`: as `n` threads `step` apart, side by side along its
    own path, spread over its own width. want/bend: direction and curvature of those threads beside every sample; index: which thread, 0 to n - 1."""
    def __init__(self, p, at, q, B, m, n, fade=None, room=1.):
        k = slice(max(0, at - 1200), at + 1200); self.k = k; tree = cKDTree(q[max(0, m - 1500):m + 1500]); j = tree.query(p[k])[1] + max(0, m - 1500)
        g = tangent(q); kap = np.gradient(gaussian_filter1d(g, 60), DS); N = np.column_stack([np.sin(g), -np.cos(g)])[j]
        v = ((p[k] - q[j]) * N).sum(1); self.want, self.N, self.bend = g[j], N, -kap[j] / (1 + kap[j] * v)
        self.index = (v / np.maximum(B[j] / 2, 1e-6) + 1) / 2 * (n - 1) if n > 1 else v / STEP / room
        square = abs(np.sin(tangent(p[at - 50:at + 50])[50] - g[m])); self.n, self.fade = n, fade or 20 + 34 * np.sqrt(1 - square ** 2); on = (self.index > -.5) & (self.index < n - .5); c = at - k.start; a = b = c        # the run of samples around the crossing
        while a > 0 and on[a - 1]: a -= 1
        while b < len(on) - 1 and on[b + 1]: b += 1
        self.a, self.b = a + k.start, b + k.start

def threads(width): return 2 * int(round((width / STEP - .4) / 2)) + 1        # how many lines of a band are seen between the strands of the band in front


def strands(p, A, w, passes=(), edges=(), span=None, start=None, stop=None):
    """The tremor of one line, w its wavelength. passes: lines that go between its strands. edges (sample, angle, mm, mm): strands within the
    first distance lie along the angle, and turn back over the second. span: samples to draw. start, stop: phase of the wave at both ends."""
    L = len(p); ang = tangent(p); soft = gaussian_filter1d(ang, SMOOTH / DS, mode="nearest"); s = np.arange(L) * DS; curl = np.zeros((L, 2))
    aim = [(np.full(L, want), 1 - ramp((np.abs(s - s[i]) - hold) / fade)) for i, want, hold, fade in edges]
    for q in passes:
        want = np.interp(np.arange(L), np.arange(L)[q.k], np.unwrap(q.want)); away = np.maximum(s[q.a] - s, s - s[q.b]); g = 1 - ramp((away - .5) / q.fade)
        aim.append((want, g)); curl[q.k] += ((1 - ramp((away[q.k] - .5) / 8)) * q.bend / 2)[:, None] * q.N
    turn = 0 * s
    if aim:
        num, left, den = 0 * s, 1 + 0 * s, 1e-9
        for want, g in aim: num, den, left = num + ((want - soft) % np.pi - np.pi / 2) * g ** 2, den + g ** 2, left * (1 - g)
        turn = num / den * (1 - left); soft = soft + turn
        even = gaussian_filter1d(soft, 6 / DS, mode="nearest"); core = np.max([ramp((g - .55) / .4) for _, g in aim], 0)       # no sudden turns on the way
        turn += (even - soft) * (1 - core); soft = even + (soft - even) * core
    lean = np.clip(ang - soft, -1.1, 1.1); soft = ang - lean; A = A / np.cos(np.clip(np.abs(turn), 0, .95))       # height is measured across the line
    d = np.column_stack([np.sin(soft), -np.cos(soft)]); f = ramp((A - .1) / .4)          # thinner than the pen: drawn straight
    lam = w * (1 + 1.7 * np.exp(-A / .9))               # a little longer where the wave is hardly thicker than the pen
    squeeze = 1 - A / 2 * np.abs(np.gradient(gaussian_filter1d(soft, 20), DS))           # strands fan round the tips: keep them apart at the inner end
    lam = np.maximum(lam, gaussian_filter1d(LEAST / np.clip(squeeze, .4, 1), 1.5 / DS)); rate = TAU * np.cos(lean) / lam; pins = []
    for q in passes:                                    # one wave per thread that passes, its strands standing apart where the thread goes
        i = np.arange(q.a, q.b + 1); u = q.index[i - q.k.start]; u = u if u[-1] > u[0] else q.n - 1 - u
        rate[i] = np.maximum(np.gradient(TAU * u - PART * np.sin(TAU * u), DS), .05); rate[i] *= TAU * q.n / (rate[i].sum() * DS)
        pins += [(q.a, -np.pi / 2, TAU), (q.b + 1, -np.pi / 2, TAU)]
    lo, hi = span or (0, L - 1)
    if start is not None: pins.append((lo, start, TAU))
    if stop is not None: pins.append((hi, stop, TAU))
    x = cum(rate, s)
    if pins:                                            # phase: a crest or a centre crossing exactly where it is wanted
        i, want, mod = np.array(sorted(pins)).T; i = i.astype(int); off = (want - x[i] + mod / 2) % mod - mod / 2
        for m in range(1, len(off)):                    # the nearest such place that never makes the wave run backwards
            off[m] += mod[m] * np.round((off[m - 1] - off[m]) / mod[m]); off[m] += mod[m] * (off[m] - off[m - 1] < -.3 * (x[i[m]] - x[i[m - 1]]))
        x = x + np.interp(s, s[i], off)
    c = .42 * np.clip(A * np.abs(rate) / TAU - .9, 0, 1.6) / 1.6
    z = slice(lo, hi + 1); u = cum(np.hypot(1, 2.6 * (A * f * rate)[z] / TAU) / .05, s[z]); u = np.interp(np.arange(0, u[-1]), u, s[z])     # about 0.05 mm of ink per sample
    x, c = np.interp(u, s, x), np.interp(u, s, c); th = x.copy()        # tall waves: parallel strands, round crests
    for _ in range(40): th -= (th - c * np.sin(2 * th) - x) / (1 - 2 * c * np.cos(2 * th) + .15)
    h = np.interp(u, s, A * f / 2) * np.sin(th); at = lambda q: np.column_stack([np.interp(u, s, q[:, j]) for j in (0, 1)])
    return at(p) + at(d) * h[:, None] + at(curl) * (h ** 2)[:, None], A * f, d, curl


def envelope(p, B, d, curl, k):                         # points all over the band that samples k of a line cover
    return np.vstack([p[k] + d[k] * h + curl[k] * h ** 2 for h in (o * B[k, None] / 2 for o in np.linspace(-1, 1, 61))])


def round_off(xy, corners, reach=2.2, size=.55):
    """Turn the corner where a band becomes a bare thread into a bend."""
    if not len(corners): return xy
    s = arc(xy); e = np.linspace(0, s[-1], int(s[-1] / .05)); q = np.column_stack([np.interp(e, s, c) for c in xy.T]); w = np.zeros(len(e))
    for c in corners:
        i = np.argmin(np.hypot(*(q - c).T)); w = np.maximum(w, 1 - ramp((np.abs(e - e[i]) - .8) / (reach - .8)))
    g = gaussian_filter1d(q, size / .05, axis=0, mode="nearest"); return q + (g - q) * w[:, None]


def lines(report=False):
    (kp, kr, ka, kF), (rp, rr, ra, rF) = (resample(*g()) for g in (black, red))
    kA, rA = (gaussian_filter1d(TALL * F ** POWER, 1.5 / DS, mode="nearest") for F in (kF, rF)); kt, rt = tangent(kp), tangent(rp); x = [m for m in meetings(rp, kp) if rr[m[0]] > 2.2]
    over = [(i, j) for i, j in x if kA[j] > 1.6]; hair = [(i, j) for i, j in x if kA[j] <= .3 and rA[i] > 2.5]
    # which crossings follow each other so closely that red goes under all of them in one go
    half = lambda i, j: (kA[j] / 2 + CLEAR) / max(abs(np.sin(rt[i] - kt[j])), .5) / DS; groups = []
    for i, j in over:
        if groups and i - half(i, j) - groups[-1][-1][0] - half(*groups[-1][-1]) < 2 / DS: groups[-1].append((i, j))
        else: groups.append([(i, j)])
    # black lies in front: its bands run whole, and their strands stand apart where the threads of the red band pass under them
    N = [threads(max(rA[i] for i, _ in g)) for g in groups]
    kxy, kB, kd, kc = strands(kp, kA, WAVE[0], [Pass(kp, j, rp, rA, i, n) for g, n in zip(groups, N) for i, j in g], [(0, 0., 1., 12.)],
                              (int(.5 / abs(np.sin(kt[0])) / DS), len(kp) - 1), start=np.pi / 2)            # the edge of the picture is its first strand
    tree = cKDTree(envelope(kp, kB, kd, kc, np.flatnonzero(kB > 1.6)[::6]))
    # red: strands lie along the edge of the black band they reach; under it the band goes on as threads along its path, back and forth
    edges = []; n_ = np.column_stack([np.sin(rt), -np.cos(rt)]); under = tree.query(rp)[0] < CLEAR; ends = []
    for g in groups:
        a, b = g[0][0], g[-1][0]
        while under[a - 40:a].any(): a -= 1
        while under[b:b + 40].any(): b += 1
        for i, j in ((a, g[0][1]), (b, g[-1][1])): across = rt[i] + np.pi / 2; edges.append((i, across + ALONG * ((kt[j] - across + np.pi / 2) % np.pi - np.pi / 2), 1.5, 28.))
        ends.append([a, b])
    hairs = [Pass(rp, i, kp, kA, j, 1, 10., 1.5) for i, j in hair]; _, rB, rd, rc = strands(rp, rA, WAVE[1], hairs, edges)
    out, lo, first, corners = [], 0, 0., []
    for g, n, (a, b) in zip(groups, N, ends):
        near = lambda i: tree.query(envelope(rp, rB, rd, rc, np.array([i])))[0].min() < CLEAR + .55
        while near(a): a -= 2                           # the last strand that is clear of the black, and the first one beyond it
        while b < len(rp) - 1 and near(b): b += 2
        wide = n > 1; tail = rA[b] > .3
        out.append(strands(rp, rA, WAVE[1], hairs, edges, (lo, a), first, -np.pi / 2 if wide else 0.)[0]); corners.append(rp[a] - rd[a] * rB[a] / 2 * wide)
        for m in range(n):
            side = 2 * m / (n - 1) - 1 if wide else 0.; q = rp[a:b + 1] + n_[a:b + 1] * (side * rA[a:b + 1] / 2)[:, None]
            if wide:                                    # every thread runs from strand to strand
                fwd = [((q - rp[i]) * np.array([-rd[i][1], rd[i][0]])).sum(1) for i in (a, b)]; fwd = [f * np.sign(f[-1] - f[0]) for f in fwd]
                q = q[(fwd[0] > .62) & (fwd[1] < -.62)]
            out.append(q[::-1] if m % 2 else q); corners += [q[0], q[-1]]
        corners.append(rp[b] + rd[b] * rB[b] / 2 * wide); lo, first = b, np.pi / 2 if wide else 0.
    out.append(strands(rp, rA, WAVE[1], hairs, edges, (lo, len(rp) - 1), first)[0]); rxy = round_off(np.vstack(out), corners)
    if report:
        for name, xy, p, r, B, d in (("black", kxy, kp, kr, kB, kd), ("red", rxy, rp, rr, rB, rd)):
            e = np.vstack([p + d * B[:, None] / 2, p - d * B[:, None] / 2])[::4]; t = np.tile(np.arange(len(p)) * DS, 2)[::4]
            big = np.tile(B > .8, 2)[::4]; e, t = e[big], t[big]; pairs = cKDTree(e).query_pairs(3., output_type="ndarray")
            pairs = pairs[np.abs(t[pairs[:, 0]] - t[pairs[:, 1]]) > 60]; L = arc(xy)[-1] / 1000
            print(f"{name} {L:.1f} m, in at {p[0].round(1)} r {r[0]:.0f} tremor {B[0]:.2f}, tallest {B.max():.1f} at {p[B.argmax()].round()}, end {p[-1].round(1)}, "
                  f"x {xy[:,0].min():.1f}-{xy[:,0].max():.1f} y {xy[:,1].min():.1f}-{xy[:,1].max():.1f}")
            if len(pairs):
                g = np.hypot(*(e[pairs[:, 0]] - e[pairs[:, 1]]).T); j = g.argmin(); print("   least paper between trembling turns", g[j].round(2), "at", e[pairs[j, 0]].round())
        print("   red meets black at", [(*(float(v) for v in rp[i].round(1)), float(rA[i].round(1)), float(kA[j].round(1))) for i, j in x], "threads", N)
    return kxy, rxy


def vertices(q, tol=.008):
    """From r10/opus-b: points along a drawn curve, at most 0.47 mm apart and closer where it bends, so that every crest keeps its round cap."""
    s = arc(q); keep = np.r_[True, np.diff(s) > 1e-9]; q, s = q[keep], s[keep]
    e = np.linspace(0, s[-1], int(s[-1] / .04)); f = np.column_stack([np.interp(e, s, z) for z in q.T]); h = gaussian_filter1d(f, 1.5, axis=0)
    g = np.gradient(h, e, axis=0); k = np.abs(g[:, 0] * np.gradient(g[:, 1], e) - g[:, 1] * np.gradient(g[:, 0], e))
    n = cum(np.maximum(1 / .47, np.sqrt(k / (8 * tol))), e); at = np.interp(np.linspace(0, n[-1], int(np.ceil(n[-1])) + 1), n, e)
    return np.column_stack([np.interp(at, e, z) for z in f.T])

def padded(f):
    """From r10/opus-b: the exporter keeps one point per 0.5 mm of path, wherever that falls. Lengthen every step to exactly 0.5 mm with a
    small detour whose tip the exporter always drops: it then keeps exactly the chosen vertices, and the detours are never drawn."""
    j = np.diff(f, axis=0); c = np.hypot(*j.T); o = np.column_stack([-j[:, 1], j[:, 0]]) / c[:, None]; mid = (f[1:] + f[:-1]) / 2
    assert c.max() < .5; o *= np.where(((np.array([148.5, 105.]) - mid) * o).sum(1) < 0, -1, 1)[:, None]
    out = np.empty((2 * len(f) - 1, 2)); out[::2] = f; out[1::2] = mid + o * np.sqrt(.0625 - c ** 2 / 4)[:, None]
    return out


def drawn(report=True):
    """The black pen first draws the edge of the picture; the edge itself is the first strand of the band that leaves it. Red comes in over that edge."""
    k, r = (np.clip(q, FRAME[0] + .02, FRAME[1] - .02) for q in lines(report))
    (x0, y0), (x1, y1) = FRAME + [[.02], [-.02]]
    return vertices(np.vstack([[k[0, 0] + 1e-3, y0], [x1, y0], [x1, y1], [x0, y1], [x0, y0], [k[0, 0], y0], k])), vertices(r)

def piece():
    k, r = drawn()
    return {"layers": [("after crossing the plane once", "#c8102e", [padded(r) * [1, -1]]), ("before the plane", "#111111", [padded(k) * [1, -1]])], "bounds": P.BOUNDS}
