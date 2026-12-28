"""Expert's bare prototype for The Fray (NOT a candidate: it fails the gate, see the brief's build notes).
Shows the geometry only: strands with a release-time offset, far-half column, strips in the depth buffer.
    OMP_NUM_THREADS=1 uv run python studio/plates/the-fray/data/prototype.py A 120 OUTDIR
    OMP_NUM_THREADS=1 uv run python studio/plates/the-fray/data/prototype.py B 200 OUTDIR
"""
import sys, time
from pathlib import Path
_H = Path(__file__).resolve()
sys.path[:0] = [str(_H.parent), str(_H.parents[4] / "studio" / "kit"), str(_H.parents[4])]
import numpy as np
from physics import strand, ladder
from forms import Camera, HiddenLine
from lens import finish, BLACK, RED
import gate
OUT = sys.argv[3] if len(sys.argv) > 3 else '.'

def build(out, horizontal=False, S=7.0, elev=24.0, pm=0.72, NP=22, lo=1e-4, hi=1e-1, c=105.0, T_bot=30.0, gap=0.5, az=200.0, r0=60.0, ring=1.0, hw=0.3, eps=2.5):
    e = np.radians(elev); W, H = 267.0, 180.0
    d = ladder(NP, lo, hi); dLs = np.r_[d, -d[::-1]]
    st = [strand(x, r0=r0, r_out=60.0, step=0.05) for x in dLs]
    a0 = np.radians(az)
    if horizontal:
        cam = Camera(azim=-90.0, elev=elev); kz = pm
        put = lambda x, y, T: np.column_stack([kz * (T - T_bot), S * x, S * y])
        hl = HiddenLine(cam, (0, -c, W, H - c), res=1600); off = np.array([0.0, c])
        widen = np.array([hw, 0, 0])
    else:
        cam = Camera(azim=0.0, elev=elev); kz = pm / np.cos(e)
        put = lambda x, y, T: np.column_stack([S * x, S * y, kz * (T - T_bot)])
        hl = HiddenLine(cam, (-c, 0, W - c, H), res=1600); off = np.array([c, 0.0])
        widen = np.array([0, 0, hw])
    dT = gap / pm
    Ws = []
    for i, s in enumerate(st):
        a = s.phi + a0; Ws.append(put(s.r * np.cos(a), s.r * np.sin(a), s.T + i * dT))
    # column: far half
    th = np.linspace(0, 2 * np.pi, 721); Tz = np.linspace(-150, 600, 300)
    def ringpts(T):
        p = put(2 * np.cos(th), 2 * np.sin(th), np.full_like(th, T)); dep = p @ cam.fwd
        p0 = put(np.zeros(1), np.zeros(1), np.array([T]))[0] @ cam.fwd
        k = np.flatnonzero(dep >= p0 - 1e-9)
        j = np.flatnonzero(np.diff(k) > 1)
        if len(j): k = np.r_[k[j[0] + 1:], k[:j[0] + 1]]
        return p[k]
    P = np.stack([ringpts(T)[:360] for T in Tz], 0)
    hl.add_surface(P)
    rows = []
    for w in Ws:
        w = w[::2]; rows += [np.stack([w - widen, w + widen], 1), np.full((1, 2, 3), np.nan)]
    hl.add_surface(np.concatenate(rows, 0))
    blk, red = [], []
    for w, s in zip(Ws, st):
        (blk if s.fate == 'escape' else red).extend(q + off for q in hl.visible(w, eps=eps))
    col = []
    for T in np.arange(-100, 520, ring / pm):
        col.extend(q + off for q in hl.visible(ringpts(T), eps=1.0))
    finish(out, [('column', BLACK, col), ('escape', BLACK, blk), ('plunge', RED, red)], OUT, bounds=(0, 0, W, H), minlen=0.6)
    g = gate.gate(f'{OUT}/{out}.svg'); print({k: g[k] for k in ('strokes', 'ink_m', 'crowded_share', 'hotspot_mm', 'hotspot_at', 'verdict')})

if __name__ == '__main__':
    t = time.time()
    which = sys.argv[1]
    if which == 'A': build('protoA2', S=7.5, pm=0.78, NP=24, lo=1e-4, hi=1e-1, c=100.0, T_bot=175.0, gap=0.55, az=float(sys.argv[2]), r0=60.0)
    if which == 'B': build('protoB', horizontal=True, S=6.0, elev=28.0, pm=0.85, NP=30, lo=1e-5, hi=1e-1, c=62.0, T_bot=190.0, gap=0.55, az=float(sys.argv[2]), r0=60.0)
    print(time.time() - t)
