"""LATTICE, FALLING: a cubic lattice of space 3.9 M after it was let go around a Schwarzschild hole (M = 1). Rain coordinates, in which
space at one instant is flat right down to r = 0, so a plain perspective drawing is a true one. The lattice and the hole are
cut open by one plane through the centre. Black: the lattice outside. Red: everything inside the horizon. Geometry in lattice.py."""
import sys
from pathlib import Path
import numpy as np
from lens import BLACK, RED
sys.path.insert(0, str(Path(__file__).resolve().parent))
from lattice import Cfg, bars, visible, field, clip, cut, chain, tidy, tour

G = Cfg()
TIDE = 0.042                                    # each ring is this fraction further in: the tide 1/r^3 grows by the same factor (14%) at every ring
CLOSE = 0.65                                    # mm; the closest the pen sets two rings


def ring_radii(g):
    r = [g.RIM]
    while r[-1] - max(TIDE * r[-1], CLOSE) > g.CORE + .55 * CLOSE: r.append(r[-1] - max(TIDE * r[-1], CLOSE))
    return r + [g.CORE]


def piece(g=G):
    B = bars(g); black, red = [], []
    for b, side, q in visible(g, B):
        d = np.hypot(*(q - g.H).T) - g.RIM
        for z in cut(q, d + 1e-6): black += clip(z, g.FRAME)
        if b.wall == 0 and b.kind == "wall": red += cut(q, -d)
    front = [b for b in B if b.kind == "wall" and b.wall == 0 and np.hypot(*(b.s - g.H).T).min() < g.RIM + 8]; arcs = []
    for n, r in enumerate(ring_radii(g)):
        t = np.linspace(0, 2 * np.pi, max(int(2 * np.pi * r / .08), 90)); q = g.H + r * np.column_stack([np.cos(t), np.sin(t)])
        f = np.min([field(b, q)[0] for b in front], axis=0) + (1e-3 if r < 6 else 0); k = int(np.argmin(f))
        q, f = np.vstack([q[k:-1], q[:k + 1]]), np.r_[f[k:-1], f[:k + 1]]                  # rings begin and end under a bar
        arcs += [(np.arctan2(*(c[len(c) // 2] - g.H)[::-1]), r, c) for c in cut(q, f)]
    angle = lambda p: np.arctan2(*(p - g.H)[::-1]); half = lambda b: b.s[np.argmin(abs(np.hypot(*(b.s - g.H).T) - g.RIM / 2))]
    spokes = sorted(angle(half(b)) for b in front if any(b.ends)); sector = lambda a: int(np.searchsorted(spokes, a)) % len(spokes)
    arcs.sort(key=lambda c: (sector(c[0]), -c[1])); rings = [c if n % 2 else c[::-1] for n, (_, _, c) in enumerate(arcs)]    # there and back: short travel
    return {"layers": [("inside the horizon", RED, rings + tour(chain(red))), ("lattice", BLACK, tour(tidy(chain(black), g, say=True)))], "bounds": g.FRAME}
