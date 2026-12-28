"""ONE LINE, Direction B (the signal), round 5, line fable.

One thread wound over the disk, seen at 60 degrees, as a self-similar (logarithmic) spiral: every turn is
exp(G) times wider than the one inside it, so lanes are tight at the hole and open towards the frame.
Crest height is LINEAR in observed flux (AMP mm at F = Fmax). Wavelength is WAVE mm x (1+z), measured along
the thread itself. Crests are round: straight flanks closed by circular caps (radius CAP x wavelength).
The wave swings along a fixed family of curves, y = C |x|^LEAN about the hole, that never meet, so the line
cannot cross itself. Inside 6M the thread is still: free fall to the horizon curve, where it ends."""
import sys; from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if p.name == "spiral") / "data"))
import physics as P

INCL = np.radians(60)
S = 6.0                             # mm per M
G = 0.45                            # winding: dr/dturn = G r outside 6M (P.thread with pitch 6G, growth G)
PHI6 = 0.90                         # azimuth where the thread crosses 6M
AT = (196.0, 114.0)                 # hole in page mm from the top left
AMP, WAVE = 10.5, 6.4               # crest height in mm at F = Fmax (one linear scale); wavelength in mm at 1+z = 1
CAP = 0.23                          # cap radius / wavelength
LEAN, TIP = (2.0, 4.5), 0.25        # swing curves: dy/dx = p y/x, p = 1 (a ray) level with the hole, rising to LEAN above / below it
PHASE = 3.80                        # phase of the wave where the thread crosses 6M
CLEAR = 0.9                         # mm of paper kept between neighbouring turns
STEP = 0.02                         # mm between samples along the thread's mean line
FRAME = (15.0, 15.0, 282.0, 195.0)


def inside(p, pad=0.0):
    return (p[:, 0] > FRAME[0] - pad) & (p[:, 0] < FRAME[2] + pad) & (p[:, 1] > FRAME[1] - pad) & (p[:, 1] < FRAME[3] + pad)


def mean_line():
    """The thread's mean line, sampled every STEP mm, from beyond the page in to the horizon. Page mm about the hole, y down."""
    pitch = 6 * G; fall = P.plunge(2.0, P.inflow(pitch))[0]
    rad = lambda a: np.clip(np.nan_to_num(P.thread(P.azimuth(a, INCL), pitch, G, PHI6), nan=2.0), 2, 400)
    xy = lambda a: (P.b(0, a, rad(a), INCL) * S)[:, None] * np.column_stack([np.sin(a), np.cos(a)])
    lim = P.sky_angle(np.array([PHI6 - 2 * np.pi * np.log(390 / 6) / G, PHI6 + fall * (1 - 1e-6)]), INCL)
    a = np.linspace(*lim, int((lim[1] - lim[0]) / 1e-3)); m = xy(a); on = np.flatnonzero(inside(m + AT, 2 * AMP))
    first = on[0]; assert first > 0, "the thread must start outside the page"
    a, m = a[first - 1:], m[first - 1:]
    d = np.r_[0, np.cumsum(np.hypot(*np.diff(m, axis=0).T))]
    a = np.interp(np.arange(0, d[-1], STEP), d, a); a[-1] = lim[1]
    return a, rad(a), xy(a)


def wave(u, A, lam):
    """Unit-period wave of height A and wavelength lam (mm): straight flanks, circular caps of radius CAP x lam.
    Low waves (A below about one cap radius) are plain sines, which are already round."""
    x = np.abs(((u + .25) % 1.0) - .5) - .25                    # triangle fold: -1/4 .. 1/4, zero at the mean-line crossing, rising
    sign = np.where(((u % 1.0) < .5), 1.0, -1.0); x = np.abs(x)  # distance from the nearest crossing, in periods
    rho = CAP * lam; cx = lam / 4; cy = A - rho
    D = np.hypot(cx, cy); ang = np.arctan2(cy, cx) + np.arcsin(np.clip(rho / D, 0, 1))
    tx = np.sqrt(np.maximum(D ** 2 - rho ** 2, 0)) * np.cos(ang)  # where the flank meets the cap
    X = x * lam
    cap = cy + np.sqrt(np.maximum(rho ** 2 - (X - cx) ** 2, 0))
    capped = np.where(X < tx, X * np.tan(ang), cap)
    sine = A * np.sin(2 * np.pi * x)
    t = np.clip((A / np.maximum(rho, 1e-9) - .8) / 1.4, 0, 1); t = t * t * (3 - 2 * t)
    return sign * ((1 - t) * sine + t * capped)


def swing(m, h, steps=8):
    """Move each mean point m by the signed distance h (mm, + is outward) along its swing curve y = C |x|^LEAN."""
    p = m.copy(); k = h / steps
    def f(q):
        w = q[:, 1] ** 2 / np.maximum(q[:, 1] ** 2 + (TIP * q[:, 0]) ** 2, 1e-12)        # 0 on the horizontal through the hole, 1 above and below
        v = q * np.column_stack([np.ones(len(q)), 1 + (np.where(q[:, 1] < 0, LEAN[0], LEAN[1]) - 1) * w])
        return v / np.maximum(np.hypot(*v.T), 1e-9)[:, None]
    for _ in range(steps):
        p = p + k[:, None] * f(p + k[:, None] / 2 * f(p))
    return p


def build():
    a, r, m = mean_line(); F, z = P.flux(0, a, r, INCL); z = np.where(r > 6, z, 1.0)
    tone = F / P.flux_peak(INCL); A = AMP * tone
    fade = np.clip((2 * A - .15) / .25, 0, 1); A = A * fade ** 2 * (3 - 2 * fade)       # under half a pen width: drawn straight
    lam = WAVE * z; i6 = np.argmax(r <= 6.0)
    u = np.arange(len(a)) * STEP / 1.0; u = np.cumsum(STEP / lam); u = u - u[i6] + PHASE / (2 * np.pi)
    h = wave(u, A, lam); xy = swing(m, h)
    t = np.gradient(m, axis=0); t /= np.hypot(*t.T)[:, None]; e = swing(m, np.full(len(m), .01)) - m; e /= np.hypot(*e.T)[:, None]
    return dict(xy=xy, mean=m, alpha=a, r=r, z=z, tone=tone, h=h, A=A, lean=np.degrees(np.arcsin(np.clip(np.abs((t * e).sum(1)), 0, 1))))


def ghost(d, r=9.55):
    """The one ghost curve (order-1 image of the circle of peak emission), walked from the top of the arch down each
    side until it touches the DRAWN thread's innermost turn with r >= 6: hidden behind the disk from there on."""
    t = d["xy"][(d["r"] >= 6.0) & (d["r"] < 6.0 * np.exp(2.2 * G))]
    tree = cKDTree(t)
    a = np.linspace(0, 2 * np.pi, 40001); q = P.b(1, a, np.full_like(a, r), INCL) * S
    g = np.column_stack([q * np.sin(a), q * np.cos(a)])
    hit = tree.query(g)[0] < 0.03
    top = len(a) // 2                                         # alpha = pi, straight above the hole
    lo = top - np.argmax(hit[top::-1]); hi = top + np.argmax(hit[top:])
    assert hit[lo] and hit[hi]
    return g[lo:hi + 1]


def clearance(d):
    """Smallest distance (mm) between two different turns of the drawn thread, on the page."""
    p = d["xy"][::10]; s = np.arange(len(d["xy"]))[::10] * STEP; on = inside(p + AT); p, s = p[on], s[on]
    tree = cKDTree(p); best = np.inf
    for rad in (CLEAR, 2.0, 4.0, 8.0):
        pr = tree.query_pairs(rad, output_type="ndarray")
        if len(pr):
            far = np.abs(s[pr[:, 0]] - s[pr[:, 1]]) > 60.0     # more than 60 mm apart along the mean line: another turn
            if far.any(): best = np.hypot(*(p[pr[far, 0]] - p[pr[far, 1]]).T).min(); break
    return best


def piece():
    d = build(); g = ghost(d)
    gap = clearance(d)
    assert gap >= CLEAR, f"turns come within {gap:.2f} mm: AMP does not fit"
    return {"layers": [("thread", "#111111", P.to_page(d["xy"], *AT) + P.to_page(P.horizon_line(INCL, S), *AT)),
                       ("ghost", "#c8102e", P.to_page(g, *AT))], "bounds": P.BOUNDS}


def report():
    d = build(); g = ghost(d); p = d["xy"] + AT; ins = inside(p); on = d["r"] > 6
    print("smallest distance between drawn turns on the page: %.2f mm" % clearance(d))
    print("highest crest on the page: %.2f mm (tone %.3f)" % (np.abs(d["h"][ins]).max(), d["tone"][ins].max()))
    print("1+z on the page: %.2f to %.2f" % (d["z"][on & ins].min(), d["z"][on & ins].max()))
    w = d["A"] * ins; top = d["mean"][:, 1] < 0
    for name, k in (("above", top), ("below", ~top)): print("lean of the wave %s the hole: crest-weighted mean %.1f deg, worst %.1f deg where crests exceed 1 mm" % (name, (d["lean"] * w)[k].sum() / w[k].sum(), d["lean"][k & ins & (d["A"] > 1)].max()))
    print("largest r on the page: %.1f M" % d["r"][ins].max())
    print("ghost ends (page mm):", np.round(g[0] + AT, 1), np.round(g[-1] + AT, 1))
    e = np.flatnonzero(np.diff(ins.astype(int)))
    for i in e: print("frame crossing at (%.0f, %.0f): wave offset there %+.2f mm of crest %.2f mm, r %.1f M" % (*p[i], d["h"][i], d["A"][i], d["r"][i]))
    for q in P.to_page(d["xy"], *AT): print("stroke", np.round(q[0] * [1, -1]), "->", np.round(q[-1] * [1, -1]), "length %.0f mm" % np.hypot(*np.diff(q, axis=0).T).sum())
    hz = P.horizon_line(INCL, S); print("thread ends %.2f mm from the horizon curve, at" % np.hypot(*(hz - d["xy"][-1]).T).min(), np.round(p[-1], 1))


if __name__ == "__main__":
    report()
