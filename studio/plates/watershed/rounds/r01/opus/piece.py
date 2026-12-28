"""LIGHT STANDS STILL, direction A pushed into depth: the breaker.

One pair of outward-aimed rays, one inside r = 2 and one outside, is repeated flash after flash. In each flash the
page axes are linear: across = r, up = Painleve-Gullstrand time. Each later flash is the same pair moved by one constant step V
(deeper, up and to the right), so the two families become two solid surfaces. Occlusion is computed exactly."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
from physics import G_out
from lens import BLACK, RED

W, H = 267.0, 180.0
P = dict(kx=46.0, kT=18.0, x0=0.0, y0=82.0, ang=25.0, step=1.12, n=88, rtop=4.6, per=2)


def clip(q):
    """Clip a polyline to the frame with exact end points (finish() alone ends lines on its sampling grid)."""
    for ax, lim, sg in ((0, 0, 1), (0, W, -1), (1, 0, 1), (1, H, -1)):
        if len(q) < 2: return None
        s = sg * (q[:, ax] - lim); i = np.flatnonzero(s >= 0)          # every curve here is monotone in x and y
        if len(i) == 0: return None
        a, b = i[0], i[-1]; seg = [q[a:b + 1]]
        if a > 0: seg.insert(0, q[a] + s[a] / (s[a] - s[a - 1]) * (q[a - 1] - q[a])[None])
        if b < len(q) - 1: seg.append(q[b] + s[b] / (s[b] - s[b + 1]) * (q[b + 1] - q[b])[None])
        q = np.vstack(seg); q[:, ax] = np.clip(q[:, ax], min(lim, lim + sg * 1e9), max(lim, lim + sg * 1e9))
    return q


def piece(**kw):
    p = {**P, **kw}
    kx, kT, x0 = p["kx"], p["kT"], p["x0"]
    a = np.radians(p["ang"]); V = p["step"] * np.array([np.cos(a), np.sin(a)])
    # the one pair of rays (mm, first flash): inner ends on r = 0 at height y0; outer is the same flash's twin
    off = np.geomspace(2.0, 1e-7, 1400)
    rin = 2 - off; inner = np.column_stack([x0 + kx * rin, p["y0"] + kT * G_out(rin)])[::-1]
    off = np.geomspace(1e-7, 14.0, 1400)
    rout = 2 + off; outer = np.column_stack([x0 + kx * rout, H + kT * (G_out(rout) - G_out(p["rtop"]))])
    edge = lambda y: np.interp(y, outer[:, 1], outer[:, 0])          # front outer ray hides what is right of it

    def cut(q):
        """Keep the part of a deeper curve left of the front outer ray, ending exactly on it."""
        s = edge(q[:, 1]) - q[:, 0]; ok = s > 0
        out = []; idx = np.flatnonzero(np.diff(np.r_[0, ok.astype(int), 0]))
        for i, j in zip(idx[::2], idx[1::2]):
            seg = q[i:j]
            if i > 0:
                t = s[i] / (s[i] - s[i - 1]); seg = np.vstack([q[i] + t * (q[i - 1] - q[i]), seg])
            if j < len(q):
                t = s[j - 1] / (s[j - 1] - s[j]); seg = np.vstack([seg, q[j - 1] + t * (q[j] - q[j - 1])])
            out.append(seg)
        return out

    black = [outer + k * V for k in range(p["n"])]
    for k in range(p["n"]):
        black += cut(inner + k * V)
    # r = 0 from the moment the light arrives: vertical (time-like on the page), up to the frame
    red, x, xe = [], x0, x0 + (p["n"] - 1) * V[0]
    while x <= xe + 1e-6:
        yc = p["y0"] + (x - x0) * np.tan(a)
        y = np.linspace(yc, H + 5, 600)
        red += cut(np.column_stack([np.full_like(y, x), y]))
        x += V[0] / p["per"]                        # the plane r = 0, ruled twice per flash
    frame = lambda F: [c for c in map(clip, F) if c is not None and len(c) > 1]
    black, red = frame(black), frame(red)
    black = [q[::-1] if i % 2 else q for i, q in enumerate(black)]; red = [q[::-1] if i % 2 else q for i, q in enumerate(red)]
    return {"layers": [("light aimed outward", BLACK, black), ("r = 0", RED, red)], "bounds": (0, 0, W, H)}
