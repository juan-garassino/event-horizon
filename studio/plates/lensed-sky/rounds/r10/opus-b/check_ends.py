"""Measured on render.svg: every stroke is a closed loop or has both ends on the page frame; smallest gaps between inks of different pens."""
import sys
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
D = Path(__file__).resolve().parent; sys.path.insert(0, str(D.parents[4] / "kit"))
import gate
L = gate.read(D / "render.svg"); worst = 0
for name, _, st in L:
    closed = [q for q in st if np.hypot(*(q[0] - q[-1])) < .05]; op = [q for q in st if np.hypot(*(q[0] - q[-1])) >= .05]
    e = [min(abs(p[0] - 15), abs(p[0] - 282), abs(p[1] - 15), abs(p[1] - 195)) for q in op for p in (q[0], q[-1])]
    n = [float(np.hypot(*np.diff(q, axis=0).T).sum()) for q in st]; worst = max([worst] + e)
    print(f"{name:34s} closed {len(closed):3d}  open {len(op):3d}  worst end-to-frame {max(e, default=0):.3f} mm  shortest {min(n):.1f} mm  ink {sum(n) / 1000:.1f} m")
print(f"worst open end: {worst:.3f} mm from the frame")
P = {n: np.vstack([gate.densify(q)[0] for q in st]) for n, _, st in L}; k = list(P)
for a, b in zip(k, k[1:]): print(f"nearest {a} / {b}: {cKDTree(P[a]).query(P[b])[0].min():.2f} mm")
