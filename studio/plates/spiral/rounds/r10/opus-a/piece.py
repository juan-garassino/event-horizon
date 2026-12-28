"""One-line spiral, round 10, line opus-a: TWO THREADS, ONE HOLE. Finishes r09/opus-a. Lengths in page mm, M = 1.

Black: a thread on the disk, by light that reaches us before it crosses the disk's plane. Red: a second thread on the same
disk, by light that crossed that plane once (it went round the hole). One pen stroke each. Tremor height is one scale for
both pens: TALL * (F / Fmax)^POWER, F the observed flux. No light below 6M: the threads go still and fall.
On the hole nothing is seen to cross. Black lands on the horizon's equator (the oval) and is wound on over the near half of
the horizon, one turn every STEP degrees of latitude, up to its pole. Red lands on the same equator as seen round the back,
runs over the dark underside and comes out on the oval, which is exactly where the light that crossed the plane once ends."""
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
S, AT, ROLL = 7.62, (162.7, 108.), np.radians(29.1)        # mm per M; the hole's centre on the page; the camera's roll
TALL, POWER = 16.5, .50                                 # mm: tremor, crest to trough, at F = Fmax. Power 1/2: the amplitude of light is the root of its flux
WAVE, LEAST, SMOOTH = (1.0, 1.08), .92, 16.             # mm: wavelength, black and red; least one at the inner end of a fan; strands turn round the tips over this
HALO = .95                                              # mm of paper the black leaves on each side of the red where they cross
STEP, SOFT = 4.5, .10                                   # degrees of latitude per turn on the hole; M: rounding of the landing
PEAK = P.flux_peak(INCL)
FRAME = np.array([[15, 15], [282, 195.]])
TOUCH = .15                                             # mm between the two centre lines where red ends
DS, DPHI = .03, 4e-4                                              # mm along the threads

BLACK = dict(laps=3.94, p0=2.68, p1=19.8, bow=.49, ecc=.013, apse=np.radians(-11), into=.10, come=np.radians(3.57))     # laps: arrival to landing
RED = dict(knots=((0, 150.), (.05, 100.), (.25, 64.), (.5, 42.), (.75, 16.5), (.90, 11.), (1.0, 8.2)), six=1.065, come=np.radians(-8.))
RIM = np.radians((490., 668.))                          # sky angle over which red goes from the far to the near image of the equator


def cum(y, x): return np.r_[0, np.cumsum((y[1:] + y[:-1]) / 2 * np.diff(x))]
def ramp(x): x = np.clip(x, 0, 1); return x ** 3 * (10 - 15 * x + 6 * x * x)

def page(b, a):                                         # y down; the roll lifts the right-hand side
    x, y, c, q = b * S * np.sin(a), b * S * np.cos(a), np.cos(ROLL), np.sin(ROLL)
    return np.column_stack([AT[0] + c * x + q * y, AT[1] - q * x + c * y])

def fall(v, depth):
    """r after falling freely from 6M for the azimuth `depth`; eased onto r = 2 over SOFT."""
    r = np.linspace(6, 2, 4001); f = P.plunge(r, v); end = (r[-1] - r[-40]) / (f[-1] - f[-40])
    q = np.where(depth < f[-1], np.interp(depth, f, r), 2 + (depth - f[-1]) * end)
    return 2 + SOFT * np.logaddexp(0, (q - 2) / SOFT)


def black():
    """Centre line: (page points, r, sky angle, flux), from the arrival to the pole of the horizon."""
    w = BLACK; start = np.pi + w["come"]; v = P.inflow(w["p0"]); land = start + TAU * w["laps"]; six = land - P.plunge(2., v)[0]
    def out(phi):                                       # r outside 6M: from infinity, ellipses shrinking and rounding to 6M
        x = np.clip((six - phi) / TAU, 0, None); turns = (six - start) / TAU; f = x / turns; q = w["p0"] * turns / (w["p1"] - 6)
        p = 6 + (w["p1"] - 6) * (q * f + (1 - q) * f ** (1 + w["bow"])); e = w["ecc"] * f * np.clip(x / .6, 0, 1) ** 2
        return 1 / np.maximum((1 + e * np.cos(phi - w["apse"])) / p * -np.expm1(-np.clip(phi - start, 0, None) / w["into"]), 1 / 399)
    phi = np.arange(start + 1e-4, land + TAU * 90 / STEP + 1.2, DPHI)
    r = np.where(phi < six, out(phi), fall(v, phi - six))
    lat = np.radians(STEP) / TAU * (phi - land) * ramp((phi - land - 2.6) / 3.2)    # it runs along the equator until red has joined it, then climbs
    k = lat < np.radians(89.2); phi, r, lat = phi[k], r[k], lat[k]
    a, b = H.seen(phi, lat, r, INCL)
    F = np.where(r > 6, P.flux(0, a, np.maximum(r, 6.0001), INCL)[0], 0) / PEAK
    return page(b, a), r, a, F

def red():
    w = RED; start = np.pi + w["come"]; six = np.pi + TAU * w["six"]
    t, q = np.array([*w["knots"], (w["six"], 6.)]).T; t[0] = w["come"] / TAU; e = .012; p0 = H.FALL * 36 / P.L0 * TAU
    u = PchipInterpolator(np.r_[t, w["six"] + e], np.r_[1 / q, 1 / (6 - e * p0)])
    a = np.arange(P.sky_angle(w["come"], INCL) + 1e-4, RIM[1], 2e-4); phi = P.azimuth(a, INCL) + np.pi
    r = np.where(phi < six, 1 / np.maximum(u(np.clip((phi - np.pi) / TAU, t[0], w["six"])), 1 / 399), fall(H.FALL, phi - six))
    psi = P.sweep_angle(a, INCL) + np.pi * np.clip((RIM[1] - a) / (RIM[1] - RIM[0]), 0, 1) ** 2      # on the horizon: from its far image to its near one
    F = np.where(r > 6, P.flux(1, a, np.maximum(r, 6.0001), INCL)[0], 0) / PEAK
    return page(H.swept(a, psi, r), a), r, a, F


def resample(p, *more):
    """Even steps of DS along the line, from the last time it comes in over the frame."""
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(p, axis=0).T))]
    o = np.flatnonzero(((p < FRAME[0]) | (p > FRAME[1])).any(1)); i = o[-1] if len(o) else 0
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


def strands(p, A, n, guides=(), slots=(), band=None):
    """The tremor. guides (index, angle, mm): strands beside that place turn to lie along the angle. slots (index): two strands
    stand apart there and the other line passes between them. band (points, width): the other line's band; strands stop HALO
    before it, and between its two edges the line runs bare along its true path."""
    ang = tangent(p); soft = gaussian_filter1d(ang, SMOOTH / DS, mode="nearest"); s = np.arange(len(p)) * DS; pins = []
    if len(guides):
        num, left = np.zeros(len(p)), np.ones(len(p)); den = 1e-9
        for i, want, width in guides:
            w = (want - soft[i]) % np.pi - np.pi / 2; g = np.exp(-((s - s[i]) / width) ** 2)
            num += w * g ** 2; den = den + g ** 2; left *= 1 - g
        soft = soft + num / den * (1 - left)
    lean = np.clip(ang - soft, -1.1, 1.1); soft = ang - lean
    d = np.column_stack([np.sin(soft), -np.cos(soft)]); up, dn, on = A / 2, A / 2, np.ones(len(p))
    if band is not None:
        q, B = band; tree = cKDTree(q[::4]); up, dn = up.copy(), dn.copy(); o = np.linspace(0, 1, 41); own = B[::4] / 2 + HALO
        k = np.flatnonzero((tree.query(p)[0] < 16) & (A > .2)); hit = np.zeros(len(p), bool)
        dist, m = tree.query(p[k]); hit[k] = dist < own[m]; on[hit] = 0
        for side, lim in ((1, up), (-1, dn)):
            x = p[k][:, None] + side * (o * A[k, None] / 2)[..., None] * d[k][:, None]
            dist, m = tree.query(x.reshape(-1, 2)); bad = (dist < own[m]).reshape(len(k), -1)
            lim[k] *= np.where(bad.any(1), o[np.maximum(bad.argmax(1) - 1, 0)], 1)
        for e in np.flatnonzero(np.diff(hit.astype(int))):                  # the half strand at the edge of the gap goes to the freer side
            out = hit[e]; near = slice(e + 1, e + 14) if out else slice(max(0, e - 13), e + 1)
            pins.append((e, 0. if (up[near].mean() > dn[near].mean()) == out else np.pi, TAU))
    w = up + dn; f = ramp((A - .1) / .4)                # thinner than the pen: drawn straight
    lam = WAVE[n] * (1 + 1.7 * np.exp(-A / .9))        # a little longer where the wave is hardly thicker than the pen
    squeeze = 1 - A / 2 * np.abs(np.gradient(soft, DS)) # strands fan round the tips: keep them apart at the inner end
    lam = np.maximum(lam, gaussian_filter1d(LEAST / np.clip(squeeze, .4, 1), 1.5 / DS))
    for i in slots: lam = lam * (1 + 1.15 * np.exp(-((s - s[i]) / .55) ** 4)); pins.append((i, np.pi / 2, np.pi))
    x = TAU * cum(np.cos(lean) / lam, s)
    if pins:                                            # phase: a crest or a centre crossing exactly where it is wanted
        i, want, mod = np.array(sorted(pins)).T; i = i.astype(int); off = (want - x[i] + mod / 2) % mod - mod / 2
        for m in range(1, len(off)): off[m] += mod[m] * np.round((off[m - 1] - off[m]) / mod[m])
        x = x + np.interp(s, s[i], off)
    c = .42 * np.clip(A / lam - .9, 0, 1.6) / 1.6; th = x.copy()        # tall waves: parallel strands, round crests
    for _ in range(40): th -= (th - c * np.sin(2 * th) - x) / (1 - 2 * c * np.cos(2 * th) + .15)
    v = np.sin(th) * f * on
    return p + d * np.where(v > 0, up * v, dn * v)[:, None], A * f, d


def lines(report=False):
    (kp, kr, ka, kF), (rp, rr, ra, rF) = (resample(*g()) for g in (black, red))
    d = cKDTree(kp).query(rp)[0]; k = len(rp) - np.argmax(d[::-1] > TOUCH); rp, rr, ra, rF = (q[:k] for q in (rp, rr, ra, rF))    # red ends where it touches the rim
    kA, rA = TALL * kF ** POWER, TALL * rF ** POWER; kt, rt = tangent(kp), tangent(rp); x = meetings(rp, kp)
    # red: strands lie along the black line that passes between two of them
    wide = [(i, j) for i, j in x if rA[i] > 2.5]
    rxy, rB, rd = strands(rp, rA, 1, [(i, kt[j], 11.) for i, j in wide], [i for i, _ in wide])
    # black: strands lie along the edge of the red band, and along the frame where the line comes in
    own = cKDTree(rp[::4]); dist, m = own.query(kp); hit = (dist < rB[::4][m] / 2 + HALO) & (kA > .2)
    edge = [(i, rt[m[i] * 4], 9.) for i in np.flatnonzero(np.diff(hit.astype(int)))]
    kxy, kB, kd = strands(kp, kA, 0, [(0, 0., 7.)] + edge, (), (rp, rB))
    if report:
        for name, xy, p, r, B, d in (("black", kxy, kp, kr, kB, kd), ("red", rxy, rp, rr, rB, rd)):
            e = np.vstack([p + d * B[:, None] / 2, p - d * B[:, None] / 2])[::4]; t = np.tile(np.arange(len(p)) * DS, 2)[::4]
            big = np.tile(B > .8, 2)[::4]; e, t = e[big], t[big]; pairs = cKDTree(e).query_pairs(3., output_type="ndarray")
            pairs = pairs[np.abs(t[pairs[:, 0]] - t[pairs[:, 1]]) > 60]; L = np.hypot(*np.diff(xy, axis=0).T).sum() / 1000
            print(f"{name} {L:.1f} m, in at {p[0].round(1)} r {r[0]:.0f} tremor {B[0]:.2f}, tallest {B.max():.1f} at {p[B.argmax()].round()}, end {p[-1].round(1)}, "
                  f"x {xy[:,0].min():.1f}-{xy[:,0].max():.1f} y {xy[:,1].min():.1f}-{xy[:,1].max():.1f}")
            if len(pairs):
                g = np.hypot(*(e[pairs[:, 0]] - e[pairs[:, 1]]).T); j = g.argmin(); print("   least paper between trembling turns", g[j].round(2), "at", e[pairs[j, 0]].round())
        print("   red meets black at", [(*rp[i].round().astype(int), rA[i].round(1), kA[j].round(1)) for i, j in x])
    return kxy, rxy


def piece(framed=True):
    """The black pen first draws the edge of the picture and, without lifting, leaves it as the thread; red comes in over that edge."""
    k, r = (np.clip(q, FRAME[0] + .005, FRAME[1] - .005) for q in lines(True))
    if framed:
        (x0, y0), (x1, y1) = FRAME + [[.005], [-.005]]
        k = np.vstack([k[0], [x1, y0], [x1, y1], [x0, y1], [x0, y0], k])
    return {"layers": [("before the plane", "#111111", [k * [1, -1]]), ("after crossing it once", "#c8102e", [r * [1, -1]])], "bounds": P.BOUNDS}
