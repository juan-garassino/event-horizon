"""The Fall, round 3 (fable): "Swept". The faller's sky in true areas against log r, falling down the sheet.

Across: signed solid angle from the fall direction, x = AXIS + side * U * (1 - cos psi) mm. Equal widths are equal
    areas of the faller's sky. The right frame is the point straight behind the faller (psi = 180): the right of the
    axis is the WHOLE sky at every moment, so no line can enter or leave there. The left frame is the angle the lip has
    reached at the last radius, so the left lip runs into the bottom-left corner and the opening dark sweeps every
    line on that side off the sheet through the left frame.
Down: log r, top frame r = R0, bottom frame r = R_END, one uniform scale.
Black: first images of N equal-area rings of the true sky, cos sigma = 1 - 2k/N (k = N, the star straight behind, is
    the right frame itself and is not drawn). Red: second images under the same law with NR rings (k = NR is the lip).
Every line is computed beyond both radii and cut by the page frame only.
"""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
from lens import BLACK, RED, densify

HERE = Path(__file__).resolve().parent
PW, PH = 267.0, 180.0
R0, R_END, N, NR = 60.0, 1.1, 66, 1


def sky():
    """psi(Phi, r) of the rain observer, cached from physics.Fall (build_cache.py makes the same file)."""
    f = HERE / "sky.npz"
    if not f.exists():
        from physics import Fall
        r = np.geomspace(200, 0.2, 420); Phi = np.linspace(0, 2 * np.pi, 3601); F = Fall(r)
        np.savez_compressed(f, r=r, Phi=Phi, psi=F.view(Phi), shadow=F.shadow)
    d = np.load(f)
    return d["r"], d["Phi"], d["psi"], d["shadow"]


def layout():
    r, Phi, psi, sh = sky()
    keep = (r < R0 * 1.3) & (r > R_END / 1.3)
    r, psi, sh = r[keep], psi[keep], sh[keep]
    lip_end = 1 - np.cos(np.interp(np.log(R_END), np.log(r[::-1]), sh[::-1]))   # area coordinate of the lip at the bottom frame
    U = PW / (2 + lip_end); AXIS = U * lip_end
    y = PH * np.log(r / R_END) / np.log(R0 / R_END)

    def line(sigma, order, side):
        p = np.array([np.interp(np.pi + (sigma if order else -sigma), Phi, row) for row in psi])
        return np.column_stack([AXIS + side * (-1 if order else 1) * U * (1 - np.cos(p)), y])
    return line, U, AXIS, lip_end


def window(q):
    """The pieces of a line inside the frame."""
    q = densify(q, 0.1)
    ok = (q[:, 0] >= 0) & (q[:, 0] <= PW) & (q[:, 1] >= 0) & (q[:, 1] <= PH)
    e = np.flatnonzero(np.diff(np.r_[0, ok.astype(int), 0]))
    return [q[a:b] for a, b in zip(e[::2], e[1::2]) if b - a > 5]


def piece():
    line, U, AXIS, _ = layout()
    sig = np.arccos(1 - 2 * np.arange(N) / N)                     # k = 0 .. N-1
    sr = np.arccos(1 - 2 * np.arange(1, NR + 1) / NR)             # k = 1 .. NR (k = 0 is the black ring itself)
    black = [p for a in sig[::-1] for p in window(line(a, 0, -1))] + [p for a in sig for p in window(line(a, 0, 1))]
    # order 1 of a star on side s is seen on side -s: draw both sides
    red = [p for a in sr for p in window(line(a, 1, 1))] + [p for a in sr[::-1] for p in window(line(a, 1, -1))]
    weave = lambda qs: [q[::-1] if i % 2 else q for i, q in enumerate(qs)]
    return {"layers": [("first images", BLACK, weave(black)), ("second images", RED, weave(red))], "bounds": (0, 0, PW, PH)}


if __name__ == "__main__":
    line, U, AXIS, lip_end = layout()
    out = piece()
    print("U %.2f mm, axis x %.2f mm, lip area at end %.4f" % (U, AXIS, lip_end))
    for label, _, qs in out["layers"]:
        L = [np.hypot(*np.diff(q, axis=0).T).sum() for q in qs]
        print(label, len(qs), "strokes, shortest %.1f mm" % min(L), "total %.1f m" % (sum(L) / 1000))
        for yy in (179.5, 120, 60, 20, 0.5):
            xs = np.sort([np.interp(yy, q[::(1 if q[0, 1] < q[-1, 1] else -1), 1], q[::(1 if q[0, 1] < q[-1, 1] else -1), 0]) for q in qs if q[:, 1].min() <= yy <= q[:, 1].max()])
            g = np.diff(xs)
            print("   y %.1f: %d lines, min gap %.2f, gaps<0.7: %d, max gap %.1f" % (yy, len(xs), g.min(), (g < 0.7).sum(), g.max()))
