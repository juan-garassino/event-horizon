"""Wound Spokes, r05 opus-b: ZEBRA. Broad straight stripes are painted across the gas; the hole winds them into a storm.

Method: every point of the seen disk (r, phi) is run BACK by the brief's gas law to the place where its gas was painted.
c = that gas's painted distance from the straight line through the hole. All strokes are level lines of c, so each one was
painted straight and parallel to the others. Stripes all have the same painted width; bare paper is left between them.
A ruled line is BLUE if some of its paint has already reached the horizon, BLACK if all of it still orbits.
"""
import importlib.util
from pathlib import Path

import numpy as np
from contourpy import contour_generator
from lens import BLACK, BLUE

DATA = next(p for p in Path(__file__).resolve().parents if p.name == "wound-spokes") / "data" / "physics.py"
_s = importlib.util.spec_from_file_location("wound_physics", DATA)
ph = importlib.util.module_from_spec(_s); _s.loader.exec_module(ph)

# r03/opus's smooth join of drift and free fall at 6M (checked there against the equations of motion); law unchanged elsewhere.
WIDTH = 0.3


def drift(r):
    x = np.asarray(r, float) / 6 - 1
    return ph.DRIFT * (1 + x) ** -ph.POW * (1 + (ph.POW + 0.5) * x * np.exp(-x / WIDTH))


def _join():
    r = np.geomspace(6, 400, 60001); f = 1 / drift(r); g = r ** -1.5 * f
    c = lambda y: np.r_[0, np.cumsum((y[1:] + y[:-1]) / 2 * np.diff(r))]
    R = np.r_[2 + np.exp(ph._z), r[1:]]
    A, B = np.r_[ph._A, c(f)[1:]], np.r_[ph._B, c(g)[1:]]
    from scipy.interpolate import CubicSpline
    z = np.log(R - 2); a, b = CubicSpline(z, A), CubicSpline(z, B)
    clock = lambda q: (lambda t: (a(t), b(t)))(np.log(np.asarray(q, float) - 2))
    return clock, lambda q, t: 2 + np.exp(np.interp(clock(q)[0] + t, A, z))


ph._clock, ph.start_radius = _join()


def window(width, ex, ey):
    h = width * 180 / 267
    return (-ex * width, -ey * h, (1 - ex) * width, (1 - ey) * h)


def painted(T, incl, r_in, r_out, nr, nphi):
    """Grid (phi, r) of the seen disk, with the painted position (X right, Y away from the camera) of the gas there."""
    z = np.linspace(np.log(r_in - 2), np.log(r_out - 2), nr); r = 2 + np.exp(z)
    phi = np.linspace(-np.pi, np.pi, nphi)
    P, R = np.meshgrid(phi, r, indexing="ij"); p, q = P.ravel(), R.ravel()
    t = T - ph.delay(0, p, q, incl)
    r0 = ph.start_radius(q, t); f0 = p - (ph._clock(r0)[1] - ph._clock(q)[1])
    return phi, z, (r0 * np.sin(f0)).reshape(P.shape), (-r0 * np.cos(f0)).reshape(P.shape)


def level(gen, phi, c):
    """Level line c in (z, phi), rejoined across the seam phi = +-pi. Returns the whole lines."""
    segs = [s for s in gen.lines(c) if len(s) > 1]; out = []
    while segs:
        s = segs.pop()
        for _ in range(200):
            hit = False
            for end in (0, -1):
                e = s[end]
                if abs(abs(e[1] % (2 * np.pi)) - np.pi) > 1e-9: continue
                for k, q in enumerate(segs):
                    for qe in (0, -1):
                        d = q[qe] - e; turn = 2 * np.pi * np.round(d[1] / (2 * np.pi))
                        if abs(d[1] - turn) < 1e-9 and abs(d[0]) < 1e-9:
                            m = q - [0, turn]; m = m if qe == 0 else m[::-1]
                            s = np.vstack([s, m[1:]]) if end == -1 else np.vstack([m[::-1], s[1:]])
                            segs.pop(k); hit = True; break
                    if hit: break
                if hit: break
            if not hit: break
        out.append(s)
    return out


def ruling(Cabs, gap, area, c_max, tight, share):
    """Painted distance between neighbouring lines at painted offset c, chosen so that on the page they stay `tight` mm apart
    or more along all but `share` of their length. One rule for the whole sheet: a pure function of |c|."""
    edges = np.arange(0, c_max + 0.5, 0.5); mids = (edges[1:] + edges[:-1]) / 2; need = np.full(len(mids), np.nan)
    which = np.digitize(Cabs, edges) - 1
    for i in range(len(mids)):
        m = which == i
        if m.sum() < 20: continue
        o = np.argsort(gap[m]); w = np.cumsum(area[m][o] / gap[m][o])        # line length ~ area / gap
        need[i] = tight / gap[m][o][np.searchsorted(w, share * w[-1])]
    ok = np.isfinite(need); need = np.interp(mids, mids[ok], need[ok])
    k = np.exp(-0.5 * (np.arange(-6, 7) / 2.0) ** 2); k /= k.sum()
    return mids, np.convolve(np.pad(need, 6, mode="edge"), k, "valid")


def horizon(incl, r=2.012, n=1441):
    """Image of the horizon's edge as the disk plane shows it (r a hair outside 2M, inside every gas line's end)."""
    return ph.sky(0, np.linspace(-np.pi, np.pi, n), np.full(n, r), incl)


def dark_hole(incl, pitch, inset):
    """Level chords across the hole's image, equally spaced, all stopping the same small distance inside its edge."""
    h = horizon(incl); mid = (h.max(0) + h.min(0)) / 2; half = (h.max(0) - h.min(0)) / 2
    h = mid + (h - mid) * (1 - inset / half); out = []
    n = int((h[:, 1].max() - h[:, 1].min()) / pitch); y0 = mid[1] - (n - 1) * pitch / 2
    for j in range(n):
        y = y0 + j * pitch; i = np.flatnonzero((h[:-1, 1] - y) * (h[1:, 1] - y) < 0)
        x = np.sort(h[i, 0] + (y - h[i, 1]) / (h[i + 1, 1] - h[i, 1]) * (h[i + 1, 0] - h[i, 0]))
        if len(x) == 2: out.append(np.array([[x[j % 2], y], [x[1 - j % 2], y]]))
    return out


def piece(incl=71, T=88, theta=9.0, width=34, ex=0.62, ey=0.45, stripe=10.2, ink=0.56, shift=0.0, tight=0.52, share=0.05,
          reach=70, extra=1, r_in=2.05, dark=0.55, fine=1.0, eye=True):
    inc, th, mm = np.radians(incl), np.radians(theta), width / 267
    b = window(width, ex, ey)
    phi, z, X, Y = painted(T, inc, r_in, 300.0, int(2600 * fine), int(1800 * fine) * 2 + 1)
    C = -X * np.sin(th) + Y * np.cos(th)
    # page distance between level lines of c, measured on a thinned grid
    q = max(int(4 * fine), 1); Cs, zs, fs = C[::q, ::q], z[::q], phi[::q]
    F, Z = np.meshgrid(fs, zs, indexing="ij"); S = ph.sky(0, F.ravel(), 2 + np.exp(Z.ravel()), inc).reshape(F.shape + (2,)) / mm
    d = lambda a: (np.gradient(a, axis=0), np.gradient(a, axis=1))
    (xu, xv), (yu, yv), (cu, cv) = d(S[..., 0]), d(S[..., 1]), d(Cs)
    J = xu * yv - xv * yu; g = np.hypot((cu * yv - cv * yu) / J, (cv * xu - cu * xv) / J)
    on = (S[..., 0] * mm > b[0]) & (S[..., 0] * mm < b[2]) & (S[..., 1] * mm > b[1]) & (S[..., 1] * mm < b[3]) & (Z > np.log(0.4))
    mids, pitch = ruling(np.abs(Cs[on]), 1 / g[on], np.abs(J[on]), reach, tight, share)
    gen = contour_generator(z, phi, C, line_type="Separate")
    blue, black = [], []
    n = int(reach / stripe) + 1
    for s in range(-n, n + 1):
        lo, hi = (s + shift - ink / 2) * stripe, (s + shift + ink / 2) * stripe
        fc = np.linspace(lo, hi, 400); dens = 1 / np.interp(np.abs(fc), mids, pitch)
        N = np.r_[0, np.cumsum((dens[1:] + dens[:-1]) / 2 * np.diff(fc))]; m = max(int(round(N[-1])), 1)
        if s + shift == 0: m += int(extra)                            # the central stripe is ruled a little finer
        for c in np.interp(np.linspace(0, N[-1], m + 1), N, fc):          # both edges of a stripe are always ruled
            whole = level(gen, phi, c); fed = any(min(l[0, 0], l[-1, 0]) < z[0] + 1e-6 for l in whole)
            (blue if fed else black).extend(ph.sky(0, l[:, 1], 2 + np.exp(l[:, 0]), inc) for l in whole)
    layers = [("still in orbit", BLACK, black), ("falling in", BLUE, blue)]
    if eye: layers.append(("the hole", BLACK, dark_hole(inc, dark * mm, 0.45 * mm)))
    return {"layers": layers, "bounds": b}
