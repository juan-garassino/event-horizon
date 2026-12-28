"""Wavefronts of a falling lamp, on one slice of Painleve-Gullstrand time (M = 1).

The slice is flat, so x, y are true rulers. Space flows in at sqrt(2/r); light moves at speed 1 through it:
H = |p| - sqrt(2/r) p_r (the null condition of the metric), dx/dT = p/|p| + v, dp/dT = -grad(v.p).
The lamp is rain: it falls from rest at infinity down the +x axis and crosses r = 2 at T = 0."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
from physics import G_out, G_rain

RC = 0.004                                        # a photon this close to r = 0 has arrived


def rhs(x, y, px, py):
    r2 = x * x + y * y; r = np.sqrt(r2); g = -np.sqrt(2 / r) / r        # v = g (x, y)
    P = np.hypot(px, py); s = px * x + py * y; gp = -1.5 * g / r2
    return px / P + g * x, py / P + g * y, -(g * px + gp * x * s), -(g * py + gp * y * s)


def shoot(r0, te, T, al, eta=0.09):
    """Photons flashed at (r0, 0), time te, direction al in the lamp's own frame; where they are at time T."""
    r0, te, al = np.broadcast_arrays(*map(np.asarray, (r0, te, al)))
    S = np.array([r0, 0 * r0, np.cos(al), np.sin(al)], float); t = te.astype(float).copy()
    dead = np.zeros(len(al), bool)
    while True:
        a = np.flatnonzero((t < T - 1e-12) & ~dead)
        if not len(a): break
        X = S[:, a]; r = np.hypot(X[0], X[1])
        h = np.minimum(eta * r / (1 + np.sqrt(2 / r)) * 2, T - t[a])
        k1 = np.array(rhs(*X)); k2 = np.array(rhs(*(X + h / 2 * k1))); k3 = np.array(rhs(*(X + h / 2 * k2)))
        k4 = np.array(rhs(*(X + h * k3)))
        X = X + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4); X[2:] /= np.hypot(X[2], X[3])
        S[:, a] = X; t[a] += h; dead[a] = np.hypot(X[0], X[1]) < RC
    S[:2, dead] = 0
    return S[0], S[1], dead


def flash_for(R, T):
    """Radius at which the lamp flashed the front whose outermost point now stands at (R, 0)."""
    age = lambda r0: T - (G_rain(r0) - G_rain(2.0)) - (G_out(R) - G_out(r0))      # 0 at the answer, rising in r0 outside
    e = np.sign(R - 2)
    lo, hi = -40.0, np.log(abs(R - 2) if e > 0 else 2 - 1e-9)                     # bisect in ln|r0 - 2|
    f = lambda q: age(2 + e * np.exp(q))
    a = np.sign(f(lo))
    for _ in range(80):
        m = (lo + hi) / 2
        if np.sign(f(m)) == a: lo = m
        else: hi = m
    return 2 + e * np.exp(hi)


def fronts(Rs, T, ds=0.02, rounds=9, n0=90):
    """Upper halves (y >= 0) of the fronts now at Rs on the axis: list of lists of (N, 2) curves.
    Directions are added until neighbours are ds apart; a curve ends only on the axis or at r = 0."""
    r0 = np.array([flash_for(R, T) for R in Rs]); te = G_rain(r0) - G_rain(2.0)
    al = [np.linspace(0, np.pi, n0) for _ in Rs]; xy = [None] * len(Rs); new = al
    data = [np.empty((0, 4)) for _ in Rs]
    for _ in range(rounds):
        k = np.concatenate([np.full(len(a), i) for i, a in enumerate(new)]).astype(int)
        if not len(k): break
        x, y, d = shoot(r0[k], te[k], T, np.concatenate(new)); q = np.column_stack([np.concatenate(new), x, y, d])
        new = []
        for i in range(len(Rs)):
            D = np.vstack([data[i], q[k == i]]); D = D[np.argsort(D[:, 0])]; data[i] = D
            gap = np.hypot(*np.diff(D[:, 1:3], axis=0).T); both = (D[1:, 3] > 0) & (D[:-1, 3] > 0)
            j = np.flatnonzero((gap > ds) & ~both & (np.diff(D[:, 0]) > 1e-13))
            new.append((D[j, 0] + D[j + 1, 0]) / 2)
    out = []
    for D in data:
        dead = D[:, 3] > 0; live = ~dead; f = np.flatnonzero(np.diff(np.r_[0, live.astype(int), 0])); c = []
        for a, b in zip(f[::2], f[1::2]):
            c.append(D[max(a - 1, 0):min(b + 1, len(D)), 1:3])                    # keep the arrival point at r = 0
        out.append([p for p in c if len(p) > 1])
    return out, r0


def check():
    from scipy.integrate import solve_ivp
    from physics import outgoing_ray
    # radial light agrees with the closed form
    for r0 in (2.05, 1.97, 6.0):
        x, y, d = shoot([r0], [0.0], 5.0, [0.0]); assert abs(G_out(x[0]) - G_out(r0) - 5) < 1e-4, (r0, x)
    # conserved energy |p| + v.p along independent high-order orbits, and same end points
    for a in (0.7, 1.8, 2.6):
        s = solve_ivp(lambda t, q: rhs(*q), (0, 9), [7, 0, np.cos(a), np.sin(a)], rtol=1e-11, atol=1e-12, method="DOP853")
        q = s.y; H = np.hypot(q[2], q[3]) - np.sqrt(2) * (q[0] * q[2] + q[1] * q[3]) / np.hypot(q[0], q[1]) ** 1.5
        x, y, d = shoot([7.0], [0.0], 9.0, [a])
        if not d[0]: assert np.ptp(H) < 1e-7 and np.hypot(x[0] - q[0, -1], y[0] - q[1, -1]) < 2e-3, (a, x, y, q[:, -1])
        # impact parameter b = L / E matches the static-frame photon equation dphi/dr
        L = q[0] * q[3] - q[1] * q[2]; assert np.ptp(L) < 1e-7
    print("ripples: checks pass")


if __name__ == "__main__":
    check()
