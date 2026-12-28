"""Radial light and rain in Painleve-Gullstrand time T (the proper time of observers falling from rest at
infinity). Schwarzschild, G = c = M = 1. Slices T = const are flat, so r is a true ruler distance on them.

    outgoing light  dr/dT =  1 - sqrt(2/r)     T = G_out(r) + c
    ingoing light   dr/dT = -1 - sqrt(2/r)     T = G_in(r) + c
    rain            dr/dT =     - sqrt(2/r)     T = G_rain(r) + c

Every G vanishes at r = 0. Draw rays parametrically in r (no root finding); use r_out for wavefronts."""
import numpy as np


def G_out(r):
    r = np.asarray(r, float)
    u = np.sqrt(r / 2)
    # u - 1 written as (r - 2) / (2 (u + 1)): no cancellation next to the horizon
    return r + 4 * u + 4 * np.log(np.abs(r - 2) / (2 * (u + 1)))


def G_in(r):
    r = np.asarray(r, float)
    return -r + 4 * np.sqrt(r / 2) - 4 * np.log1p(np.sqrt(r / 2))


def G_rain(r):
    return -np.sqrt(2) / 3 * np.asarray(r, float) ** 1.5


def outgoing_ray(r0, r_max, n=500):
    """(n, 2) points (r, T) of the outward-aimed ray at r0 when T = 0, followed to r_max (r0 > 2) or to
    r = 0 (r0 < 2). Points are packed geometrically next to r = 2, where the ray lingers."""
    if r0 == 2:
        raise ValueError("the ray at r = 2 is the vertical line r = 2")
    end = r_max if r0 > 2 else 0.0
    r = 2 + np.sign(r0 - 2) * np.geomspace(abs(r0 - 2), abs(end - 2), n)
    r[0], r[-1] = r0, end
    return np.column_stack([r, G_out(r) - G_out(r0)])


def ingoing_ray(T_end, r_max, n=400):
    """(n, 2) points (r, T) of the ingoing ray that reaches r = 0 at T_end, starting at r_max."""
    r = r_max * np.linspace(1, 0, n) ** 2
    return np.column_stack([r, T_end + G_in(r)])


def rain_line(T_end, r_max, n=400):
    """(n, 2) points (r, T) of a rain faller that reaches r = 0 at T_end."""
    r = r_max * np.linspace(1, 0, n) ** 2
    return np.column_stack([r, T_end + G_rain(r)])


def r_out(T, eps, r_max=1e3, n=60000):
    """Radius at time T of the outgoing flash that was at r = 2 + eps when T = 0. After an inner flash
    (eps < 0) has reached r = 0 the result is nan."""
    if eps == 0:
        return np.full_like(np.asarray(T, float), 2.0)
    p = outgoing_ray(2 + eps, r_max, n)
    return np.interp(T, p[:, 1], p[:, 0], left=np.nan, right=np.nan)


def T_crash(r0):
    """Time an outward-aimed ray starting at r0 < 2 needs to reach r = 0."""
    return -G_out(r0)


def comb(x_h, kx, kT, width, d=0.62, gap=2.4, r_min=0.3):
    """Start radii of a comb of outgoing rays on T = 0, for a sheet with x = kx r, y = kT T (mm).
    The rays sit d mm apart measured across the lines, on both sides of an unlit gap centred on r = 2
    (x_h = 2 kx mm from the left frame). One law for the whole row."""
    out = []
    for sgn in (1, -1):
        x = x_h + sgn * gap / 2
        while r_min * kx < x < width:
            out.append(x / kx)
            x += sgn * d * np.sqrt(1 + ((1 - np.sqrt(2 * kx / x)) * kx / kT) ** 2)
    return np.array(out)


def bell(eps, kx, kT, elev, T_from, T_to, dT, every=2, cx=0.0, n=721):
    """Outgoing flash pair r = 2 -/+ eps at T = 0 as wavefront circles in (x, y, T), seen from elevation
    elev (degrees) in orthographic projection. kx = mm per M across, kT = mm of model height per M of time.
    Screen: X = cx + kx r sin(phi), Y = kT T cos(elev) - kx r cos(phi) sin(elev); phi = 0 faces the viewer.

    Returns dict of lists of screen polylines (mm): 'dome' (inner flash, whole, visible part only),
    'bowl' (outer flash, far half only, minus what the dome hides; every `every`-th tick),
    'cut' (the two rays bounding the far half), 'spike' (r = 0 after the dome has closed).
    Occlusion is exact: the dome is convex, so a point shows where its normal faces the viewer."""
    from matplotlib.path import Path
    e = np.radians(elev)
    ce, se = np.cos(e), np.sin(e)
    scr = lambda r, T, p: np.column_stack([cx + kx * r * np.sin(p), kT * T * ce - kx * r * np.cos(p) * se])
    back = np.exp(T_from / 4)                       # T_from < 0: trace the flash back towards r = 2
    rad = lambda T, s: r_out(np.asarray(T) - T_from, s * eps * back)
    Tc = T_from + T_crash(2 - eps * back)
    # half-angle of the visible arc on the dome: cos(phi) > (dR/dZ) tan(elev)
    def arc(T):
        r = np.maximum(rad(T, -1), 1e-9)
        c = (kx / kT) * (1 - np.sqrt(2 / r)) * se / ce
        return r, np.where(c <= -1, np.pi, np.arccos(np.clip(c, -1, 1)))
    Ts = Tc - (Tc - T_from) * np.linspace(1, 0, 1500) ** 2 - 1e-9
    r, a = arc(Ts)
    k = a < np.pi - 1e-9                            # silhouette: envelope of the arcs' end points
    R = np.column_stack([cx + kx * r[k] * np.sin(a[k]), kT * Ts[k] * ce - kx * r[k] * np.cos(a[k]) * se])
    L = np.column_stack([2 * cx - R[:, 0], R[:, 1]])
    low = R[0, 1] - 1e4
    sil = Path(np.vstack([[R[0, 0], low], R, L[::-1], [L[0, 0], low]]))
    ticks = np.arange(np.ceil(T_from / dT), np.floor(T_to / dT) + 1) * dT
    dome, bowl = [], []
    for i, T in enumerate(ticks):
        if T < Tc:
            r, a = arc(T)
            dome.append(scr(float(r), T, np.linspace(-a, a, n)))
        if i % every == 0:
            q = scr(float(rad(T, 1)), T, np.linspace(np.pi / 2, 3 * np.pi / 2, 4 * n))
            ok = ~sil.contains_points(q)
            f = np.flatnonzero(np.diff(np.r_[0, ok.astype(int), 0]))
            bowl += [q[i0:i1] for i0, i1 in zip(f[::2], f[1::2]) if i1 - i0 > 1]
    T = np.linspace(T_from, T_to, 800)
    cut = [scr(rad(T, 1), T, np.full_like(T, p)) for p in (np.pi / 2, -np.pi / 2)]
    spike = [np.array([[cx, kT * Tc * ce], [cx, kT * T_to * ce]])]
    return dict(dome=dome, bowl=bowl, cut=cut, spike=spike, T_close=Tc, silhouette=np.vstack([R, L[::-1]]))


def check():
    from scipy.integrate import solve_ivp
    r = np.r_[np.linspace(0.05, 1.95, 60), np.linspace(2.05, 30, 200)]
    h = 1e-5
    d = lambda G: (G(r + h) - G(r - h)) / (2 * h)
    # 1. closed forms against their slopes (finite differences)
    for G, v in ((G_out, 1 - np.sqrt(2 / r)), (G_in, -1 - np.sqrt(2 / r)), (G_rain, -np.sqrt(2 / r))):
        assert np.max(np.abs(d(G) * v - 1)) < 1e-6
        assert abs(G(0.0)) < 1e-15
    # 2. slopes are null / timelike in the metric ds2 = -(1-2/r)dT2 + 2 sqrt(2/r) dT dr + dr2
    ds2 = lambda v: -(1 - 2 / r) + 2 * np.sqrt(2 / r) * v + v ** 2
    assert np.max(np.abs(ds2(1 - np.sqrt(2 / r)))) < 1e-12
    assert np.max(np.abs(ds2(-1 - np.sqrt(2 / r)))) < 1e-12
    assert np.max(np.abs(ds2(-np.sqrt(2 / r)) + 1)) < 1e-12
    # 3. independent ODE integration on both sides, and r = 2 stays at 2
    for eps, T in ((0.01, 25.0), (-0.01, 15.0)):
        s = solve_ivp(lambda t, y: 1 - np.sqrt(2 / y), (0, T), [2 + eps], rtol=1e-11, atol=1e-13)
        assert abs(s.y[0, -1] - r_out(T, eps)) < 1e-5
    s = solve_ivp(lambda t, y: 1 - np.sqrt(2 / y), (0, 50), [2.0], rtol=1e-11, atol=1e-13)
    assert s.y[0, -1] == 2.0
    # 4. surface gravity 1/4: small offsets grow as exp(T/4)
    for e in (1e-9, -1e-9):
        assert abs((r_out(20.0, e) - 2) / (e * np.exp(5)) - 1) < 1e-4
    # 5. outside, G_out - G_in is twice the tortoise coordinate; far away light leaves at speed near 1
    q = r[r > 2]
    rs = q + 2 * np.log(q / 2 - 1)
    D = G_out(q) - G_in(q) - 2 * rs
    assert np.ptp(D) < 1e-10
    # 6. rain from the horizon lives 4/3
    assert abs(-G_rain(2.0) - 4 / 3) < 1e-12
    # 7. ray ends: inner rays end at r = 0 at T_crash
    p = outgoing_ray(1.99, 9)
    assert p[-1, 0] == 0 and abs(p[-1, 1] - T_crash(1.99)) < 1e-12 and np.all(np.diff(p[:, 1]) >= 0)
    # 8. drawn dome never leaves its own silhouette, and its top ring closes on r = 0
    b = bell(0.02, 26, 7.3, 18, -8, 20, 0.2)
    from matplotlib.path import Path
    P = Path(b["silhouette"])
    q = np.vstack([c for c in b["dome"][20:]])
    q = q[q[:, 1] > b["silhouette"][0, 1]]
    assert P.contains_points(q, radius=0.05).mean() > 0.999 or P.contains_points(q, radius=-0.05).mean() > 0.999
    assert abs(b["T_close"] - T_crash(1.98)) < 0.05
    print("watershed physics: all checks pass; T_crash(1.99) = %.3f, r_out(20, 0.01) = %.3f"
          % (T_crash(1.99), r_out(20.0, 0.01)))


if __name__ == "__main__":
    check()
