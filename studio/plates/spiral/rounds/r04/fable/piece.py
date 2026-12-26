"""ONE LINE, Direction B (the signal), round 4, line fable.
One thread wound over the disk, seen at 60 degrees. Crest height is LINEAR in observed flux (AMP mm at F = Fmax),
wavelength is WAVE mm x (1+z). Inside 6M the thread is still and falls to the horizon curve, where it ends."""
import sys; from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if p.name == "spiral") / "data"))
import physics as P

INCL = np.radians(60)
WIND = (7.7, 2.8, .2, .35)          # mm per M, pitch (M per turn at 6M), growth, phi6 (azimuth where the thread crosses 6M)
AT = (198, 120)                     # hole in page mm from the top left
AMP, WAVE = 11.0, 5.0               # crest height in mm at F = Fmax (one linear scale); wavelength in mm at 1+z = 1


def ghost(d, r=9.55):
    """The one ghost curve (order-1 image of the circle of peak emission), walked from the top of the arch down each
    side until it touches the DRAWN thread's innermost turn with r >= 6: hidden behind the disk from there on."""
    s = WIND[0]; on = (d["r"] >= 6.0) & (d["r"] < 40)
    t = d["xy"][on]; k = np.arange(0, len(t) - 1 + 1e-9, 0.05)       # thread densified to about 0.01 mm, so no crossing is missed
    tree = cKDTree(np.column_stack([np.interp(k, np.arange(len(t)), t[:, j]) for j in (0, 1)]))
    a = np.linspace(0, 2 * np.pi, 40001); q = P.b(1, a, np.full_like(a, r), INCL) * s
    g = np.column_stack([q * np.sin(a), q * np.cos(a)])
    hit = tree.query(g)[0] < 0.02
    top = len(a) // 2                                         # alpha = pi, straight above the hole
    lo = top - np.argmax(hit[top::-1]); hi = top + np.argmax(hit[top:])
    assert hit[lo] and hit[hi]
    return g[lo:hi + 1]


def build():
    d = P.line(INCL, *WIND, power=1.0, wavelength=WAVE, amp=AMP, doppler=True)
    return d, ghost(d)


def piece():
    d, g = build()
    return {"layers": [("thread", "#111111", P.to_page(d["xy"], *AT) + P.to_page(P.horizon_line(INCL, WIND[0]), *AT)),
                       ("ghost", "#c8102e", P.to_page(g, *AT))], "bounds": P.BOUNDS}


if __name__ == "__main__":
    d, g = build(); p = d["xy"] + AT
    ins = (p[:, 0] > 15) & (p[:, 0] < 282) & (p[:, 1] > 15) & (p[:, 1] < 195); on = d["r"] > 6
    h = np.hypot(*(d["xy"] - d["mean"]).T)
    print("smallest gap between turns on the page: %.1f mm" % d["gap"][on & ins].min())
    print("highest crest on the page: %.2f mm (tone %.3f)" % (h[ins].max(), d["tone"][ins].max()))
    print("1+z on the page: %.2f to %.2f" % (d["z"][on & ins].min(), d["z"][on & ins].max()))
    print("largest r on the page: %.1f M" % d["r"][ins].max())
    print("ghost ends (page mm):", np.round(g[0] + AT, 1), np.round(g[-1] + AT, 1))
    for q in P.to_page(d["xy"], *AT): print("stroke", np.round(q[0]), "->", np.round(q[-1]))
    print("top clearance of in-page ink: %.1f mm" % (p[ins][:, 1].min() - 15))
