"""LATTICE, FALLING: two walls of a cubic lattice, let go around a Schwarzschild hole (M = 1), with every bar that falls in followed to
r = 0. Rain coordinates: space at one instant is flat through the horizon, so a plain perspective drawing is a true one. Behind the
lattice, in the plane through the centre, one ring for every 20% growth of the tide (1/r^3): the same law from the frame to the pen's
limit near the centre. Black: outside the horizon's circle. Red: inside it. Geometry in lattice.py, checks in check.py."""
import sys
from pathlib import Path
import numpy as np
from lens import BLACK, RED
sys.path.insert(0, str(Path(__file__).resolve().parent))
from lattice import Cfg, bars, visible, field, clip, cut, chain, tidy, tour, size

G = Cfg()
TIDE = 1.20                                     # from one ring to the next the tide (1/r^3) grows by this factor
CLOSE = 0.79                                    # mm; the closest the pen sets two rings


def ring_radii(g, tide=TIDE, close=CLOSE):
    """Page radii of the rings: outside the horizon (black), inside it (red, the first is the horizon itself)."""
    k = tide ** (-1 / 3); r = [g.RIM]
    while r[-1] * (1 - k) > close: r.append(r[-1] * k)
    n = int(round((r[-1] - g.CORE) / close)); r += list(np.linspace(r[-1], g.CORE, n + 1)[1:])
    out = [g.RIM / k]
    while out[-1] < 330: out.append(out[-1] / k)
    return out[::-1], r


def arcs(r, g, B, hug=.8):
    """The parts of the ring of page radius r that no bar covers. A part that never gets clear of the bars, or that would run beside one, is left out; so is a tick across a corner of the page."""
    n = max(int(2 * np.pi * r / .1), 120); t = np.linspace(0, 2 * np.pi, n, endpoint=False); q = g.H + r * np.column_stack([np.cos(t), np.sin(t)])
    x0, y0, x1, y1 = g.FRAME; f = np.minimum.reduce([q[:, 0] - x0, x1 - q[:, 0], q[:, 1] - 210 + y1, 210 - y0 - q[:, 1]]) - 1e-4; page = f.copy()
    if (f < 0).all(): return []
    lo, hi = q.min(0), q.max(0)
    for b in B:
        if b.box[0] > hi[0] or b.box[2] < lo[0] or b.box[1] > hi[1] or b.box[3] < lo[1]: continue
        near = (q[:, 0] > b.box[0] - 3) & (q[:, 0] < b.box[2] + 3) & (q[:, 1] > b.box[1] - 3) & (q[:, 1] < b.box[3] + 3) & (f > -1)
        if near.any(): f[near] = np.minimum(f[near], field(b, q[near])[0] + (1e-3 if r < 6 else 0))
    if (f > 0).all(): return [np.vstack([q, q[:1]])]
    k = int(np.argmin(f)); q = np.vstack([q[k:], q[:k + 1]]); f = np.r_[f[k:], f[:k + 1]]; page = np.r_[page[k:], page[:k + 1]]; out = []; ok = f > 0; e = np.flatnonzero(np.diff(np.r_[0, ok.astype(int), 0])); ds = 2 * np.pi * r / n
    for i, j in zip(e[::2], e[1::2]):
        z = cut(q[max(i - 1, 0):j + 1], f[max(i - 1, 0):j + 1])
        if not z: continue
        if r > g.RIM:
            w = f[i:j]; close = w < hug; a = np.argmin(close) if not close.all() else len(w); c = np.argmin(close[::-1]) if not close.all() else len(w)
            if w.max() < (1.8 if (j - i) * ds > 8 else 1.2) or (j - i) * ds < 2.5 or (j - i) * ds < 8 and page[i] < .2 and page[j - 1] < .2 or max(a, c) * ds > 5: arcs.dropped.append(z[0]); continue
        out.append(z[0])
    return out
arcs.dropped = []


def piece(g=G, tide=TIDE, say=True):
    B = bars(g); black, red = [], []
    for b, side, q in visible(g, B):
        d = np.hypot(*(q - g.H).T) - g.RIM
        for z in cut(q, d + 1e-6): black += clip(z, g.FRAME)
        red += [w for z in cut(q, -d) for w in clip(z, g.FRAME)]
    out, inn = ring_radii(g, tide); B2 = [b for b in B if b.w.max() > 0]
    tone = [z for r in out for z in arcs(r, g, B2)]; rings = [z for r in inn for z in arcs(r, g, B2) if size(z) > .5]
    return {"layers": [("inside the horizon", RED, tour(rings) + tour(chain(red))), ("lattice", BLACK, tour(tidy(chain(black), g, say=say))), ("tide", BLACK, tour(tone))], "bounds": g.FRAME}
