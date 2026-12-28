"""Plate physics for "Isoredshift in two pens". Geometric units, M = 1, Schwarzschild only.

Import from a piece.py (the kit folder is already on the path when scripts/studio_render.py runs it):

    import sys; from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))   # studio/plates/isoredshift/data
    from physics import ExactLens, iso_lines, log_levels, edge_range, min_gap, one_plus_z

What is here and why
- one_plus_z(r, x, incl): Luminet eq. 19 written with the image-plane coordinate x = b sin(alpha)
  (the kit's horizontal axis). Same numbers as fast_geodesics.redshift_vec; valid for every image order.
- x_of_level(Z, r, incl): its exact inverse, the horizontal position of level Z on the ring of radius r.
- ExactLens(incl, wide): the kit Lens with one repair. Where Luminet's eq. 13 has no periastron root
  (near side of the direct image at small r) the tables hold the Newtonian ellipse r sin(gamma). Those
  cells are replaced by the exact no-periastron solution of the photon orbit equation
  gamma = integral_0^{1/r} du / sqrt(1/b^2 - u^2 + 2u^3). Removes the kinks on the near side of the
  inner edge (up to 0.16 M at 60 degrees, 0.05 M at 80 degrees; nothing changes at 30 degrees).
- iso_lines(L, levels, n): exact contours of 1+z, traced on the lens table's own (alpha, r) grid and
  mapped through L.image. No image-space gridding, no smoothing, no mask: a line ends only on the
  inner edge r = 6 (rmin) or at r = rmax, which must be off the page.
- log_levels, edge_range, min_gap: the spacing law and the numbers needed to keep the paper alive.
- check(): asserts all of the above against independent calculations. Run: python physics.py
"""
from pathlib import Path
import sys
import numpy as np
from scipy.interpolate import RectBivariateSpline
from scipy.spatial import cKDTree
from matplotlib.path import Path as MPath

sys.path[:0] = [str(Path(__file__).resolve().parents[4]), str(Path(__file__).resolve().parents[3] / "kit")]
from lens import Lens, TABLES  # noqa: E402

R_ISCO, R_PHOTON, B_CRIT = 6.0, 3.0, 3.0 * np.sqrt(3.0)
_XG, _WG = np.polynomial.legendre.leggauss(240)


# ---------------------------------------------------------------- redshift (Luminet 1979, eq. 19)
def one_plus_z(r, x, incl):
    """1+z of gas on a circular orbit of radius r seen at image abscissa x = b sin(alpha). incl in radians,
    measured from the disk's rotation axis (0 = face-on). x > 0 is the receding side."""
    r = np.asarray(r, float)
    return (1.0 + x * np.sin(incl) / r ** 1.5) / np.sqrt(1.0 - 3.0 / r)


def x_of_level(Z, r, incl):
    """Image abscissa at which the ring of radius r shows 1+z = Z (exact inverse of one_plus_z).
    The level exists on that ring only where |x| <= max over alpha of b(alpha, r) |sin alpha|."""
    r = np.asarray(r, float)
    return (Z * np.sqrt(1.0 - 3.0 / r) - 1.0) * r ** 1.5 / np.sin(incl)


def gamma_of(alpha, incl):
    """Angle at the hole between the observer's direction and the disk point at image angle alpha (eq. 10)."""
    return np.arccos(np.cos(alpha) / np.sqrt(np.cos(alpha) ** 2 + 1.0 / np.tan(incl) ** 2))


# ---------------------------------------------------------------- exact near-side lens map
def gamma_no_periastron(b, r):
    """Angle swept by a photon that leaves radius r and reaches infinity without a turning point:
    gamma = integral_0^{1/r} du / sqrt(1/b^2 - u^2 (1 - 2u)). Valid for b < r / sqrt(1 - 2/r)."""
    b = np.atleast_1d(np.asarray(b, float))[:, None]
    u = (_XG + 1.0) / (2.0 * r); w = _WG / (2.0 * r)
    return np.sum(w / np.sqrt(1.0 / b ** 2 - u ** 2 + 2.0 * u ** 3), axis=1)


def b_no_periastron(r, gamma, nb=6000):
    """Impact parameter of the direct ray from radius r at angle gamma, no-periastron branch (NaN outside it)."""
    bmax = r / np.sqrt(1.0 - 2.0 / r)
    bb = bmax * (1.0 - np.geomspace(1.0, 1e-7, nb))[1:]          # dense toward the tangential limit
    gg = gamma_no_periastron(bb, r)                               # increasing in b
    return np.interp(gamma, np.r_[0.0, gg], np.r_[0.0, bb], right=np.nan)


class ExactLens(Lens):
    """The kit Lens with the Newtonian-ellipse cells of the direct table replaced by the exact value."""

    def __init__(self, incl=80, wide=False):
        super().__init__(incl, wide)
        t = np.load(TABLES / (f"wide{incl}_n0.npz" if wide else f"i{incl}.npz"))
        tab = np.array(t["b" if wide else "b0"], float); al, r = t["alpha"], t["r"]
        g = gamma_of(al, self.incl)
        fallback = np.abs(tab - r[None, :] * np.sin(g)[:, None]) < 1e-9
        self.patched = int(fallback.sum()); self.max_patch = 0.0
        for j in np.flatnonzero(fallback.any(0)):
            new = b_no_periastron(r[j], g[fallback[:, j]])
            assert np.isfinite(new).all()
            self.max_patch = max(self.max_patch, float(np.abs(new - tab[fallback[:, j], j]).max()))
            tab[fallback[:, j], j] = new
        # bicubic interpolating spline (s = 0: passes through every table value) on (alpha, log r), periodic
        # in alpha. The kit's bilinear lookup facets the loop tips on the node line, where one degree of
        # alpha is 1/cos(incl) degrees of disk azimuth.
        pad = 8; aa = np.r_[al[-pad:] - 2 * np.pi, al, al[:pad] + 2 * np.pi]
        self._spline = RectBivariateSpline(aa, np.log(r), np.vstack([tab[-pad:], tab, tab[:pad]]), kx=3, ky=3, s=0)
        self._rlo, self._rhi = float(r[0]), float(r[-1])
        ang = np.linspace(0, 2 * np.pi, 1441)
        self.inner = MPath(self.image(0, ang, np.full_like(ang, r[0] + 1e-6)))
        self.outer = MPath(self.image(0, ang, np.full_like(ang, r[-1] - 1e-6)))

    def b(self, n, alpha, r):
        if n != 0 or not hasattr(self, "_spline"): return super().b(n, alpha, r)
        alpha = np.asarray(alpha, float); r = np.asarray(r, float)
        out = self._spline.ev(np.mod(alpha, 2 * np.pi), np.log(np.clip(r, self._rlo, self._rhi)))
        return np.where((r >= self._rlo - 1e-9) & (r <= self._rhi + 1e-9), out, np.nan)


# ---------------------------------------------------------------- the shift field and its contours
def shift_field(L, n=0, na=1441, nr=480, rmin=None, rmax=None):
    """(alpha, r, Z) on a regular (alpha, log r) grid. Z = 1+z of image order n. alpha spans [0, 2 pi]."""
    rmin = L.r[0] if rmin is None else rmin; rmax = L.r[-1] if rmax is None else rmax
    a = np.linspace(0.0, 2.0 * np.pi, na); r = np.geomspace(rmin, rmax, nr)
    A, R = np.meshgrid(a, r, indexing="ij")
    b = L.b(n, A.ravel(), R.ravel()).reshape(A.shape)
    return a, r, one_plus_z(R, b * np.sin(A), L.incl)


def _stitch(lines, period, tol=1e-6):
    """Join contour pieces that were cut by the alpha = 0 / 2 pi seam. lines: list of (alpha, logr) arrays."""
    lines = [l for l in lines if len(l) > 1]
    changed = True
    while changed:
        changed = False
        for i, p in enumerate(lines):
            for end in (0, -1):
                a0, s0 = p[end]
                if min(abs(a0), abs(a0 - period)) > tol: continue
                other = period if abs(a0) < tol else 0.0
                for j, q in enumerate(lines):
                    for qe in (0, -1):
                        if (j == i and qe == end) or abs(q[qe][0] - other) > tol or abs(q[qe][1] - s0) > 1e-4: continue
                        if j == i:                                  # a loop that closes across the seam
                            continue
                        shift = np.array([a0 - q[qe][0], 0.0])
                        qq = (q if qe == 0 else q[::-1]) + shift    # starts where p ends
                        pp = p if end == -1 else p[::-1]
                        lines[i] = np.vstack([pp, qq[1:]]); del lines[j]; changed = True; break
                    if changed: break
                if changed: break
            if changed: break
    return lines


def iso_lines(L, levels, n=0, na=1441, nr=480, rmin=None, rmax=None, field=None):
    """Exact isoredshift lines. Returns {level: [world polylines (N x 2)]}; each polyline also has its
    (alpha, r) track in iso_lines.track[(level, k)]. Lines end only at r = rmin (inner edge) or r = rmax."""
    import contourpy
    a, r, Z = shift_field(L, n, na, nr, rmin, rmax) if field is None else field
    gen = contourpy.contour_generator(x=np.log(r), y=a, z=Z, name="serial")
    out, iso_lines.track = {}, {}
    for lev in levels:
        raw = [np.column_stack([q[:, 1], q[:, 0]]) for q in gen.lines(float(lev))]      # (alpha, log r)
        res = []
        for k, q in enumerate(_stitch(raw, 2.0 * np.pi)):
            rr = np.exp(q[:, 1]); xy = L.image(n, q[:, 0], np.clip(rr, L.r[0], L.r[-1]))
            if np.isfinite(xy).all() and len(xy) > 3:
                iso_lines.track[(float(lev), len(res))] = np.column_stack([np.mod(q[:, 0], 2 * np.pi), rr]); res.append(xy)
        out[float(lev)] = res
    return out


def edge_range(L, n=0):
    """(min, max) of 1+z along the inner edge r = 6: levels inside this range END on the inner edge,
    levels outside it never touch it (closed loops, or lines that leave the page)."""
    a = np.linspace(0, 2 * np.pi, 2881); r = np.full_like(a, L.r[0])
    Z = one_plus_z(r, L.b(n, a, r) * np.sin(a), L.incl)
    return float(Z.min()), float(Z.max())


def log_levels(s0, q, zmin, zmax):
    """The plate's level law: equal RATIOS of the log shift s = ln(1+z), mirrored in the two pens.
    s_k = +/- s0 q^k. Returns (blue levels of 1+z, red levels of 1+z), only those inside (zmin, zmax)."""
    k = np.arange(0, 400); s = s0 * q ** k
    red = np.exp(s[s < np.log(zmax)]); blue = np.exp(-s[s < -np.log(zmin)])
    return blue, red


def min_gap(p, q, skip=0.0):
    """Smallest distance (world units) between two polylines, ignoring points of p within `skip` of
    either of p's ends (lines that end on the same edge necessarily approach each other there)."""
    if skip > 0:
        keep = (np.hypot(*(p - p[0]).T) > skip) & (np.hypot(*(p - p[-1]).T) > skip); p = p[keep]
    if len(p) == 0: return np.inf
    return float(cKDTree(q).query(p)[0].min())


# ---------------------------------------------------------------- checks
def check(verbose=True):
    from eventHorizon.physics.fast_geodesics import redshift_vec
    from eventHorizon.physics.disk_physics import calc_impact_parameter_exact, redshift_factor
    say = print if verbose else (lambda *a, **k: None)
    rng = np.random.default_rng(7)

    # 1. the x form of eq. 19 is the package's redshift, and x_of_level inverts it
    r = rng.uniform(6, 160, 500); al = rng.uniform(0, 2 * np.pi, 500); b = rng.uniform(0.1, 1.0, 500) * r; i = np.radians(80)   # b <= r keeps 1+z > 0 (redshift_vec clamps otherwise)
    assert np.allclose(one_plus_z(r, b * np.sin(al), i), redshift_vec(r, al, i, 1.0, b), rtol=1e-12)
    assert np.isclose(one_plus_z(9.0, 7.0 * np.sin(2.0), i), redshift_factor(9.0, 2.0, i, 1.0, 7.0), rtol=1e-12)
    Zs = rng.uniform(0.7, 2.0, 500)
    assert np.allclose(one_plus_z(r, x_of_level(Zs, r, i), i), Zs, rtol=1e-12)

    # 2. known limits: no Doppler on the axis x = 0 (pure 1/sqrt(1-3/r), sqrt 2 at the ISCO), -> 1 far away
    assert np.isclose(one_plus_z(6.0, 0.0, i), np.sqrt(2.0)) and abs(one_plus_z(1e8, 0.0, i) - 1) < 1e-7
    assert np.isclose(x_of_level(1.0, 1e6, i), -1.5 * np.sqrt(1e6) / np.sin(i), rtol=1e-5)   # zero-shift line: x -> -1.5 sqrt(r)/sin i

    # 3. independent derivation of the Doppler term: photon angular momentum about the disk axis.
    #    Observer direction n = (0, sin i, cos i); image axes ex = (1,0,0), ey = n x ex. For a photon
    #    arriving at image point (x, y): L = (x ex + y ey) x (-n) E, so Lz/E = -x sin i for every y and
    #    every image order. 1+z = u^t (1 - Omega Lz/E), u^t = 1/sqrt(1-3/r), Omega = r^-1.5  => eq. 19.
    for inc in (0.3, 1.0, np.radians(80)):
        nvec = np.array([0.0, np.sin(inc), np.cos(inc)]); ex = np.array([1.0, 0, 0]); ey = np.cross(nvec, ex)
        for x, y in rng.uniform(-30, 30, (20, 2)):
            Lz = np.cross(x * ex + y * ey, -nvec)[2]
            rr = 11.0
            assert np.isclose((1.0 - Lz / rr ** 1.5) / np.sqrt(1 - 3 / rr), one_plus_z(rr, x, inc), rtol=1e-12)

    # 4. weak-field Doppler limit: far away, on the node line, 1+z - 1 -> v sin i with v = r^-1/2 (b -> r)
    assert abs((one_plus_z(1e6, 1e6, i) - 1.0) / (np.sin(i) * 1e-3) - 1.0) < 2e-3

    # 5. the quadrature lens map agrees with the tested eq. 13 solver wherever eq. 13 has its root
    #    on the no-periastron branch, and with the tables
    worst = 0.0
    for inc_deg, rr, a_deg in [(30, 6.0, 0), (30, 12.0, 45), (30, 60.0, 80), (60, 12.0, 30), (60, 40.0, 60), (80, 40.0, 20), (80, 120.0, 70)]:
        inc = np.radians(inc_deg); alpha = np.radians(a_deg)
        mine = float(b_no_periastron(rr, gamma_of(alpha, inc))); ref = calc_impact_parameter_exact(rr, alpha, inc, 0, 1.0)
        worst = max(worst, abs(mine - ref) / ref)
    assert worst < 2e-4, worst
    # flat-space limit of the quadrature: gamma -> arcsin(b/r) when the 2u^3 term is negligible
    assert abs(gamma_no_periastron(3.0, 1e4)[0] - np.arcsin(3.0 / 1e4)) < 1e-10
    say(f"quadrature vs eq.13 solver: worst relative difference {worst:.1e}")

    # 6. ExactLens: only fallback cells move, the patch is continuous with the eq. 13 cells, and the
    #    inner edge loses its kink
    for inc_deg in (30, 60, 80):
        L0, L1 = Lens(inc_deg, wide=True), ExactLens(inc_deg, wide=True)
        a = np.linspace(0, 2 * np.pi, 361)[:-1]; e0 = L0.b(0, a, np.full_like(a, 6.0)); e1 = L1.b(0, a, np.full_like(a, 6.0))
        jump = lambda e: float(np.abs(np.diff(e, 2, append=e[:2])).max())
        say(f"incl {inc_deg}: patched cells {L1.patched}, largest change {L1.max_patch:.3f} M, inner-edge kink (max 2nd difference of b) {jump(e0):.4f} -> {jump(e1):.4f}")
        assert jump(e1) <= jump(e0) + 1e-12 and L1.max_patch < 0.3
        if inc_deg == 30: assert L1.patched == 0
        else: assert jump(e1) < 0.25 * jump(e0)
        far = np.full_like(a, 150.0); assert np.allclose(L0.b(0, a, far), L1.b(0, a, far))

    # 6b. off the table grid (half-degree, mid-radius) the spline lens map matches the tested eq. 13 solver
    #     better than the kit's bilinear lookup, including at the node line where loop tips sit
    for inc_deg in (30, 80):
        L0, L1 = Lens(inc_deg, wide=True), ExactLens(inc_deg, wide=True); e0 = e1 = 0.0
        for a_deg in (60.5, 85.5, 89.5, 90.5, 94.5, 120.5, 179.5, 250.5, 269.5):
            for rr in (6.1, 9.7, 23.3, 71.0, 140.0):
                ref = calc_impact_parameter_exact(rr, np.radians(a_deg), np.radians(inc_deg), 0, 1.0)
                if ref is None or abs(ref - rr * np.sin(gamma_of(np.radians(a_deg), np.radians(inc_deg)))) < 1e-9: continue
                e0 = max(e0, abs(float(L0.b(0, np.radians([a_deg]), np.array([rr]))[0]) - ref))
                e1 = max(e1, abs(float(L1.b(0, np.radians([a_deg]), np.array([rr]))[0]) - ref))
        say(f"incl {inc_deg}: off-grid error of b against the eq. 13 solver: kit bilinear {e0:.4f} M, ExactLens spline {e1:.4f} M")
        assert e1 < 0.02 and e1 <= e0 + 1e-6

    # 7. contours: every point of every line carries its level (recomputed from the image point itself),
    #    and lines end only on r = 6 or r = 160
    for inc_deg, levels in [(80, [0.8, 0.95, 1.0, 1.2, 1.6]), (30, [0.96, 1.0, 1.05, 1.3])]:
        L = ExactLens(inc_deg, wide=True); lines = iso_lines(L, levels)
        for lev, polys in lines.items():
            assert polys, lev
            for k, xy in enumerate(polys):
                tr = iso_lines.track[(lev, k)]
                err = np.abs(one_plus_z(tr[:, 1], xy[:, 0], L.incl) - lev).max()
                assert err < 2e-3, (inc_deg, lev, err)
                closed = np.hypot(*(xy[0] - xy[-1])) < 1e-6
                for end in (0, -1):
                    assert closed or min(abs(tr[end, 1] - 6.0), abs(tr[end, 1] - 160.0)) < 1e-3, (inc_deg, lev, tr[end])
        lo, hi = edge_range(L); say(f"incl {inc_deg}: 1+z on the inner edge runs {lo:.4f} .. {hi:.4f}")
    # 8. topology facts the brief relies on
    lo80, hi80 = edge_range(ExactLens(80, wide=True)); lo30, hi30 = edge_range(ExactLens(30, wide=True))
    assert lo80 < 1 < hi80 and lo30 > 1                      # 80: blue reaches the edge; 30: the edge is all red
    a, r, Z = shift_field(ExactLens(30, wide=True)); k = np.unravel_index(Z.argmin(), Z.shape)
    assert 0.95 < Z[k] < 0.96 and 20 < r[k[1]] < 45 and abs(np.degrees(a[k[0]]) - 270) < 5   # the blue island's bottom
    a, r, Z = shift_field(ExactLens(80, wide=True)); k = np.unravel_index(Z.argmin(), Z.shape)
    assert r[k[1]] < 6.01                                    # at 80 the bluest point is ON the inner edge
    say("all checks passed"); return True


if __name__ == "__main__":
    check()
