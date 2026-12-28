"""ONE LINE, Direction B (the signal), round 6, line fable: "the winding makes room for the light".

One thread wound over the disk, seen at 60 degrees. New in this round:
 1. FLUX-FITTED WINDING. The lane between two turns is exactly the room their crests need on the bright axis plus
    a margin of paper: lane(r) = AMP (T(r) + T(r + lane)) / S + margin(r), T = F/Fmax on the approaching side.
    Turns therefore pack crest to crest on the left (a mass), and open on the right where the light is weak.
 2. MEANDER WAVE. Each crest is two straight flanks closed by a round (elliptical) cap, built as a true 2-D path,
    so tall crests are hatching strokes with round tips. Height is still exactly AMP x F/Fmax (one linear scale)
    and the wavelength is WAVE x (1+z) along the thread: blueshifted light is hatched denser.
 3. SWING ALONG THE NORMALS OF SIMILAR ELLIPSES. Crests swing along y = C |x|^p about the hole (p about 1/cos^2 of
    the tilt). The curves never meet, so the line cannot cross itself, and they stand upright on the turns.
 4. A WIDE STILL LANE AT 6M. The margin swells at the inner edge, so the thread leaves 6M steeply and reaches the
    horizon in about one turn: one still spiral arm, not nested ovals.
Inside 6M the thread is still: free fall to the horizon curve, where it ends."""
import sys; from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if p.name == "spiral") / "data"))
import physics as P

INCL = np.radians(60)
S = 7.5                              # mm per M
AT = (199.0, 96.5)                   # hole in page mm from the top left
AMP, WAVE = 8.0, 2.8                 # crest height in mm at F = Fmax (one linear scale); wavelength in mm at 1+z = 1
M0, MG, MK, MC, MW = 0.40, 0.19, 8.0, 2.4, 1.0  # margin(r), in M: M0 + MG (hypot(r - 6, MK) - MK) + MC exp(-(r - 6) / MW)
PHI6 = 2.15                          # azimuth where the thread crosses 6M
CAP = 0.23                           # cap half-width / wavelength
LEAN = (2.0, 3.2)                    # swing curves dy/dx = p y/x about the point CEN: p above / below it
CEN = 10.0                           # mm above the hole: the turns' images are centred there, lifted by the lensing
CLEAR = 0.9                          # mm of paper that must remain between neighbouring turns
LOCK = 50                            # periods: strokes longer than this have a crest top locked to the frame at both ends
STEP = 0.05                          # mm between samples of the mean line
RMAX = 60.0
FRAME = (15.0, 15.0, 282.0, 195.0)


def inside(p, pad=0.0):
    return (p[:, 0] > FRAME[0] - pad) & (p[:, 0] < FRAME[2] + pad) & (p[:, 1] > FRAME[1] - pad) & (p[:, 1] < FRAME[3] + pad)


# ---- the winding: r as a function of azimuth ----
def winding():
    r = np.r_[np.linspace(6, 20, 1401), np.geomspace(20, RMAX + 20, 600)[1:]]
    a = np.linspace(np.pi, 2 * np.pi, 181); fp = P.flux_peak(INCL)
    T = np.array([P.flux(0, a, np.full_like(a, q), INCL)[0].max() for q in np.maximum(r, 6.0001)]) / fp   # bright-axis tone
    T[0] = 0.0
    margin = M0 + MG * (np.hypot(r - 6, MK) - MK) + MC * np.exp(-(r - 6) / MW)   # tight in the flare, opening with distance, wide at 6M
    lane = margin + 1.0
    for _ in range(80): lane = AMP / S * (T + np.interp(r + lane, r, T)) + margin
    back = np.r_[0, np.cumsum((1 / lane[1:] + 1 / lane[:-1]) / 2 * np.diff(r))]         # turns from 6M out to r
    fr = np.linspace(6, 2, 4001); fall = P.plunge(fr, P.inflow(lane[0]))                # free fall, same slope at 6M
    return dict(r=r, T=T, lane=lane, back=back, fr=fr, fall=fall)


_W = None
def radius(phi):
    global _W
    if _W is None: _W = winding()
    back = (PHI6 - np.asarray(phi, float)) / (2 * np.pi)
    return np.where(back >= 0, np.interp(back, _W["back"], _W["r"]), np.interp(-2 * np.pi * back, _W["fall"], _W["fr"]))


def mean_xy(a):
    r = np.clip(radius(P.azimuth(a, INCL)), 2, 400)
    return (P.b(0, a, r, INCL) * S)[:, None] * np.column_stack([np.sin(a), np.cos(a)]), r


def mean_line():
    """Sky angle along the thread's mean line, every STEP mm, from beyond the page in to the horizon."""
    radius(0.0); w = _W
    turns = np.interp(RMAX, w["r"], w["back"])
    lim = P.sky_angle(np.array([PHI6 - 2 * np.pi * turns, PHI6 + w["fall"][-1] * (1 - 1e-6)]), INCL)
    a = np.linspace(*lim, int((lim[1] - lim[0]) / 1e-3)); m, _ = mean_xy(a)
    first = np.flatnonzero(inside(m + AT, 3 * AMP))[0]; assert first > 0, "the thread must start outside the page"
    a, m = a[first - 1:], m[first - 1:]
    d = np.r_[0, np.cumsum(np.hypot(*np.diff(m, axis=0).T))]
    out = np.interp(np.arange(0, d[-1], STEP), d, a); out[-1] = lim[1]
    return out


def swing(m, h, steps=8):
    """Move each mean point m by the signed distance h (mm, + outward) along its swing curve y = C |x|^p."""
    c = np.array([0.0, -CEN]); p = m - c; k = h / steps
    def f(q):
        v = q * np.column_stack([np.ones(len(q)), np.where(q[:, 1] < 0, LEAN[0], LEAN[1])])
        return v / np.maximum(np.hypot(*v.T), 1e-9)[:, None]
    for _ in range(steps):
        p = p + k[:, None] * f(p + k[:, None] / 2 * f(p))
    return p + c


def crest(A, half):
    """One half period as a path (X along the thread 0..half, Y >= 0 up to A): flank, elliptical cap, flank."""
    lam = 2 * half; cx = half / 2; ax = CAP * lam; ay = min(ax, 0.75 * A); k = ax / ay
    cy = (A - ay) * k                                             # in the stretched frame the cap is a circle of radius ax
    D = np.hypot(cx, cy); ang = np.arctan2(cy, cx) + np.arcsin(ax / D); L = np.sqrt(D * D - ax * ax)
    tx, ty = L * np.cos(ang), L * np.sin(ang); t1 = np.arctan2(ty - cy, tx - cx)
    nf = max(int(np.hypot(tx, ty / k) / 0.25), 1); na = max(int((2 * t1 - np.pi) * max(ax, ay) / 0.06), 6)
    f = np.linspace(0, 1, nf, endpoint=False); th = np.linspace(t1, np.pi - t1, na)
    X = np.r_[f * tx, cx + ax * np.cos(th), half - tx * f[::-1][:-1]] if nf > 1 else np.r_[0, cx + ax * np.cos(th)]
    Y = np.r_[f * ty, cy + ax * np.sin(th), ty * f[::-1][:-1]] if nf > 1 else np.r_[0, cy + ax * np.sin(th)]
    return X, Y / k


def build():
    a = mean_line(); m, r = mean_xy(a); s = np.arange(len(a)) * STEP
    F, z = P.flux(0, a, np.maximum(r, 6.0), INCL); F = np.where(r > 6, F, 0.0); z = np.where(r > 6, z, 1.0)
    tone = F / P.flux_peak(INCL); A = AMP * tone
    fade = np.clip((2 * A - .15) / .25, 0, 1); A = A * fade ** 2 * (3 - 2 * fade)       # under half a pen width: drawn straight
    lam = WAVE * z; u = np.cumsum(STEP / lam); i6 = int(np.argmax(r <= 6.0)); u -= u[i6]
    on = inside(m + AT); cut = np.flatnonzero(np.diff(on.astype(int)))                   # frame crossings: lock a crest top there
    shift = np.round(2 * u[cut] - .5) / 2 + .25 - u[cut]
    for j in range(len(cut) - 1):                                                        # a short stroke is locked at its entry only
        if on[cut[j] + 1] and u[cut[j + 1]] - u[cut[j]] < LOCK: shift[j + 1] = shift[j]
    warp = np.interp(u, u[cut], shift); warp[i6:] = 0; u = u + warp
    ks = np.arange(np.ceil(2 * u[0]), np.floor(2 * u[i6]) + 1); sk = np.interp(ks / 2, u, s)
    Ak = np.interp((sk[1:] + sk[:-1]) / 2, s, A)
    S_, H_ = [s[s < sk[0]]], [np.zeros((s < sk[0]).sum())]
    for k, s0, s1, Aq in zip(ks[:-1], sk[:-1], sk[1:], Ak):
        if Aq < 0.02: S_.append(np.array([s0])); H_.append(np.zeros(1)); continue
        X, Y = crest(Aq, s1 - s0); S_.append(s0 + X); H_.append(Y if k % 2 == 0 else -Y)
    tail = s[s >= sk[-1]]; S_.append(tail); H_.append(np.zeros(len(tail)))
    sj, h = np.concatenate(S_), np.concatenate(H_)
    aj = np.interp(sj, s, a); mj, rj = mean_xy(aj)
    return dict(xy=swing(mj, h), mean=mj, s=sj, h=h, alpha=aj, r=rj, tone=np.interp(sj, s, tone), z=np.interp(sj, s, z),
                A=np.interp(sj, s, A), warp=np.abs(np.gradient(warp[:i6], (u - warp)[:i6]))[on[:i6]].max())


def ghost(d, r=9.55):
    """The one ghost curve (order-1 image of the circle of peak emission), walked from the top of the arch down each
    side until it touches the DRAWN thread at r >= 6: from there on the disk hides it."""
    t = d["xy"][d["r"] >= 6.0]; q = np.linspace(0, 1, 6)[:-1, None, None]
    t = (t[None, :-1] * (1 - q) + t[None, 1:] * q).reshape(-1, 2)                       # fill the straight flanks
    tree = cKDTree(t)
    a = np.linspace(0, 2 * np.pi, 40001); q = P.b(1, a, np.full_like(a, r), INCL) * S
    g = np.column_stack([q * np.sin(a), q * np.cos(a)])
    hit = tree.query(g)[0] < 0.04
    top = len(a) // 2                                         # alpha = pi, straight above the hole
    lo = top - np.argmax(hit[top::-1]); hi = top + np.argmax(hit[top:])
    assert hit[lo] and hit[hi]
    return g[lo:hi + 1]


def clearance(d):
    """Smallest distance (mm) between two different turns of the drawn thread, on the page."""
    p, s = d["xy"], d["s"]; on = inside(p + AT); p, s = p[on], s[on]
    tree = cKDTree(p); best = np.inf
    for rad in (CLEAR, 2.0, 4.0, 8.0):
        pr = tree.query_pairs(rad, output_type="ndarray")
        if len(pr):
            far = np.abs(s[pr[:, 0]] - s[pr[:, 1]]) > 80.0     # more than 80 mm apart along the mean line: another turn
            if far.any(): best = np.hypot(*(p[pr[far, 0]] - p[pr[far, 1]]).T).min(); break
    return best


def layers(d):
    return [("thread", "#111111", P.to_page(d["xy"], *AT) + P.to_page(P.horizon_line(INCL, S), *AT)),
            ("ghost", "#c8102e", P.to_page(ghost(d), *AT))]


def piece():
    d = build(); gap = clearance(d)
    assert gap >= CLEAR, f"turns come within {gap:.2f} mm: AMP does not fit"
    return {"layers": layers(d), "bounds": P.BOUNDS}


def report(d=None):
    d = d or build(); g = ghost(d); p = d["xy"] + AT; ins = inside(p); on = d["r"] > 6; w = _W
    print("lane at 6M %.2f M; fall %.2f turns; turns cross the bright axis at r =" % (w["lane"][0], w["fall"][-1] / 2 / np.pi),
          np.round(np.interp(np.arange(0, 14), w["back"], w["r"]), 1), "(for a turn that is at 6M there)")
    print("smallest distance between drawn turns on the page: %.2f mm" % clearance(d))
    print("highest crest on the page: %.2f mm (tone %.3f)" % (np.abs(d["h"][ins]).max(), d["tone"][ins].max()))
    print("1+z on the page: %.2f to %.2f; largest r on the page %.1f M; frame lock changes the wavelength by at most %.1f%%" % (d["z"][on & ins].min(), d["z"][on & ins].max(), d["r"][ins].max(), 100 * abs(d["warp"])))
    t = np.gradient(d["mean"], axis=0); t /= np.maximum(np.hypot(*t.T), 1e-12)[:, None]; e = swing(d["mean"], np.full(len(p), .01)) - d["mean"]; e /= np.hypot(*e.T)[:, None]
    lean = np.degrees(np.arcsin(np.clip(np.abs((t * e).sum(1)), 0, 1))); wt = d["A"] * ins; top = d["mean"][:, 1] < 0
    for name, k in (("above", top), ("below", ~top)): print("lean of the wave %s the hole: crest-weighted mean %.1f deg, worst %.1f deg where crests exceed 2 mm" % (name, (lean * wt)[k].sum() / wt[k].sum(), lean[k & ins & (d["A"] > 2)].max()))
    print("ghost ends (page mm):", np.round(g[0] + AT, 1), np.round(g[-1] + AT, 1))
    st = P.to_page(d["xy"], *AT)
    for q in st: print("stroke (%.0f, %.0f) -> (%.0f, %.0f) length %.0f mm" % (q[0][0], -q[0][1], q[-1][0], -q[-1][1], np.hypot(*np.diff(q, axis=0).T).sum()))
    print("thread ink %.1f m in %d strokes" % (sum(np.hypot(*np.diff(q, axis=0).T).sum() for q in st) / 1000, len(st)))
    mp = d["mean"] + AT; mi = inside(mp); edge = np.minimum.reduce([mp[:, 0] - 15, 282 - mp[:, 0], mp[:, 1] - 15, 195 - mp[:, 1]])
    loc = np.flatnonzero(mi[1:-1] & (edge[1:-1] < edge[:-2]) & (edge[1:-1] <= edge[2:]) & (edge[1:-1] < 8)) + 1
    for i in loc: print("  mean line comes within %.1f mm of the frame at (%.0f, %.0f), crest %.2f mm" % (edge[i], *mp[i], d["A"][i]))
    hz = P.horizon_line(INCL, S); j = np.hypot(*(hz - d["xy"][-1]).T).argmin()
    tv = d["xy"][-1] - d["xy"][-40]; hv = hz[(j + 3) % len(hz)] - hz[j - 3]
    print("thread ends %.2f mm from the horizon curve at page (%.1f, %.1f), meeting it at %.0f degrees" % (np.hypot(*(hz[j] - d["xy"][-1])), *p[-1],
          np.degrees(np.arccos(abs(tv @ hv) / np.hypot(*tv) / np.hypot(*hv)))))
    return d


if __name__ == "__main__":
    d = report()
    if len(sys.argv) > 1:                                      # quick look: python piece.py preview.png
        import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(11.7, 8.27))
        for _, c, st in layers(d):
            for q in st: ax.plot(q[:, 0], -q[:, 1], color=c, lw=.5)
        ax.set_xlim(0, 297); ax.set_ylim(210, 0); ax.set_aspect("equal"); ax.axis("off"); fig.subplots_adjust(0, 0, 1, 1); fig.savefig(sys.argv[1], dpi=110)
