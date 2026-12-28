"""Whole light rays of single flashes near the horizon, on a common clock (Painleve-Gullstrand time T, M = 1).

Ray equations: ripples.rhs (checked in rounds 3 and 4). A flash goes off at (r0, 0), T = 0; `al` is the aim of a ray in the frame of
the falling observer who carries the lamp, measured from straight out. Slices T = const are flat, so x, y are true rulers."""
import numpy as np
from scipy.optimize import brentq
from ripples import rhs, RC

B_C = 27 ** 0.5                                   # impact parameter L/E of the last ray that gets away


def aim_to_b(r0, al):
    """L/E of a ray aimed at al from radius r0 (E = |p| - sqrt(2/r) p_r, L = r |p| sin al)."""
    return r0 * np.sin(al) / (1 - np.sqrt(2 / r0) * np.cos(al))


def escape_aim(r0):
    """Widest aim (from straight out) that still escapes from r0 just outside the horizon."""
    return brentq(lambda a: aim_to_b(r0, a) - B_C, 1e-9, np.arccos(np.sqrt(2 / r0)))


def shoot(r0, al, Ts, eta=0.05):
    """Positions (n, len(al), 2) of the rays at the times Ts, an (n,) or (n, len(al)) array rising from 0, nan once a ray has reached r = 0;
    and the time each reaches it (inf if not)."""
    al = np.asarray(al, float); m = len(al); X = np.array([np.full(m, r0), np.zeros(m), np.cos(al), np.sin(al)])
    Ts = np.asarray(Ts, float); Ts = np.repeat(Ts[:, None], m, 1) if Ts.ndim == 1 else Ts
    out = np.full((len(Ts), m, 2), np.nan); out[0] = X[:2].T; live = np.ones(m, bool); end = np.full(m, np.inf); t = np.zeros(m)
    for i in range(1, len(Ts)):
        while True:
            a = np.flatnonzero(live & (t < Ts[i] - 1e-12))
            if not len(a): break
            Y = X[:, a]; r = np.hypot(Y[0], Y[1]); h = np.minimum(2 * eta * r / (1 + np.sqrt(2 / r)), Ts[i][a] - t[a])
            k1 = np.array(rhs(*Y)); k2 = np.array(rhs(*(Y + h / 2 * k1))); k3 = np.array(rhs(*(Y + h / 2 * k2)))
            Y = Y + h / 6 * (k1 + 2 * k2 + 2 * k3 + np.array(rhs(*(Y + h * k3)))); Y[2:] /= np.hypot(Y[2], Y[3])
            X[:, a] = Y; t[a] += h; d = a[np.hypot(Y[0], Y[1]) < RC]; live[d] = False; end[d] = t[d]
        out[i, live] = X[:2, live].T
    return out, end


def check(rb=2.035, rr=1.975):
    """The numbers the plate rests on, each against something this integrator does not use."""
    from scipy.integrate import quad
    import ripples
    from physics import G_out
    out = {}; a = np.r_[np.linspace(-3.1, 3.1, 41)]; T = np.linspace(0, 12, 25)
    for r0 in (rb, rr):                                                       # 1 the fronts of rounds 3 and 4 (other step size, other code path)
        q, E = shoot(r0, a, T); x, y, d = ripples.shoot(r0, 0.0, 12.0, a, eta=0.03); k = np.isfinite(q[-1, :, 0]) & ~d
        out[f"front r0={r0} vs ripples.shoot, max |dx| (M)"] = float(np.abs(q[-1, k] - np.column_stack([x, y])[k]).max()) if k.any() else 0.0
    q, _ = shoot(rb, np.zeros(1), T); r = q[:, 0, 0]                           # 2 straight-out ray: closed form G_out(r) - G_out(r0) = T
    out["straight out, max |T - closed form|"] = float(np.abs(G_out(r) - G_out(rb) - T).max())
    _, E = shoot(rr, np.zeros(1), np.array([0, 60.0]))                          # 3 arrival at r = 0, by quadrature of dT = dr / (1 - sqrt(2/r))
    out["straight out inside, arrival T"] = (float(E[0]), float(quad(lambda r: 1 / (np.sqrt(2 / r) - 1), 0, rr, epsabs=1e-10, limit=400)[0]))
    U = np.array([[rb], [0.0], [np.cos(0.02)], [np.sin(0.02)]]); L = []           # 4 L/E stays what the aim says, all the way out
    for _ in range(4000):
        h = 0.01 * np.hypot(*U[:2, 0]); f = lambda Y: np.array(rhs(*Y)); k1 = f(U); k2 = f(U + h / 2 * k1); k3 = f(U + h / 2 * k2); U = U + h / 6 * (k1 + 2 * k2 + 2 * k3 + f(U + h * k3))
        x, y, p, s = U[:, 0]; r = np.hypot(x, y); L.append((x * s - y * p) / (np.hypot(p, s) - np.sqrt(2 / r) * (p * x + s * y) / r))
        if r > 60: break
    out["L/E along a ray, max drift"] = float(np.ptp(L)); out["L/E from the aim"] = (float(np.mean(L)), float(aim_to_b(rb, 0.02)))
    e = escape_aim(rb); q, E = shoot(rb, e * np.array([0.999, 1.001]), np.linspace(0, 90, 40))   # 5 the escape cone
    out["escape half-angle (deg)"] = float(np.degrees(e)); out["0.1% inside it: r at T=90, 0.1% outside: arrival at r=0"] = (float(np.hypot(*q[-1, 0])), float(E[1]))
    a = np.r_[-np.geomspace(np.pi, 1e-6, 300), 0, np.geomspace(1e-6, np.pi, 300)]; T = np.linspace(0, 45, 451)   # 6 the paper between the two families is r = 2, at every instant
    qr, E = shoot(rr, a, T); qb, _ = shoot(rb, e * np.linspace(-1, 1, 401) * (1 - 1e-9), T)
    out["red: largest r ever reached"] = float(np.nanmax(np.hypot(qr[..., 0], qr[..., 1]))); out["black: smallest r ever reached"] = float(np.nanmin(np.hypot(qb[..., 0], qb[..., 1])))
    out["red: every ray ends at r = 0 by T"] = float(E.max())
    q, _ = shoot(rb, np.zeros(1), np.array([0, 2.0])); out["gap growth over T = 2 near r = 2, e^(T/4)"] = (float((q[1, 0, 0] - 2) / (rb - 2)), float(np.exp(0.5)))
    return out


if __name__ == "__main__":
    for k, v in check().items(): print(f"{k:75s} {v}")
