"""Light cones of single flashes, through all of time: the front of one flash, tick after tick, in (x, y, T).
Uses ripples.shoot (checked ray equations). The hole is static, so 'flash at 0 seen at T' = 'flash at -T seen at 0'."""
import numpy as np
from ripples import shoot, rhs, RC


def cone(r0, Ts, ds=0.03, rounds=14, n0=120, angles=False):
    """Upper half (y >= 0) of the FIRST-ARRIVAL front of a flash at (r0, 0), at each T: list of (N, 2).
    Each runs from the outward ray (y = 0) to r = 0, or to where it meets its mirror half behind the hole."""
    Ts = np.asarray(Ts, float); n = len(Ts); new = [np.linspace(0, np.pi, n0)] * n; data = [np.empty((0, 4))] * n
    for _ in range(rounds):
        k = np.concatenate([np.full(len(a), i) for i, a in enumerate(new)]).astype(int)
        if not len(k): break
        x, y, d = shoot(np.full(len(k), r0), -Ts[k], 0.0, np.concatenate(new))
        q = np.column_stack([np.concatenate(new), x, y, d]); new = []
        for i in range(n):
            D = np.vstack([data[i], q[k == i]]); D = D[np.argsort(D[:, 0])]
            bad = np.flatnonzero((D[:, 3] > 0) | (D[:, 2] < -1e-9)); D = D[:bad[0] + 1] if len(bad) else D
            data[i] = D; gap = np.hypot(*np.diff(D[:, 1:3], axis=0).T)
            j = np.flatnonzero((gap > ds) & (np.diff(D[:, 0]) > 1e-14)); new.append((D[j, 0] + D[j + 1, 0]) / 2)
    out = []
    for D in data:
        p = D[:, 1:3].copy()
        if len(p) > 1 and p[-1, 1] < 0:                               # crossed the axis: stop exactly on it
            a, b = p[-2], p[-1]; p[-1] = a + (b - a) * a[1] / (a[1] - b[1])
        out.append((p, D[:, 0]) if angles else p)
    return out


def rays(r0, al, T1, eta=0.09):
    """Whole light rays of the flash: list of (N, 3) arrays (x, y, T). A ray ends at r = 0, on the axis behind the hole where it
    meets its mirror ray (from there on it is inside the future, no longer on its edge), or at T1."""
    al = np.asarray(al, float); n = len(al); X = np.array([np.full(n, r0), np.zeros(n), np.cos(al), np.sin(al)]); t = np.zeros(n)
    hist = [[(r0, 0.0, 0.0)] for _ in range(n)]; live = np.ones(n, bool)
    while live.any():
        a = np.flatnonzero(live); Y = X[:, a]; r = np.hypot(Y[0], Y[1])
        h = np.minimum(eta * r / (1 + np.sqrt(2 / r)) * 2, T1 - t[a])
        k1 = np.array(rhs(*Y)); k2 = np.array(rhs(*(Y + h / 2 * k1))); k3 = np.array(rhs(*(Y + h / 2 * k2)))
        Z = Y + h / 6 * (k1 + 2 * k2 + 2 * k3 + np.array(rhs(*(Y + h * k3)))); Z[2:] /= np.hypot(Z[2], Z[3])
        for j, i in enumerate(a):
            x, y, tt = Z[0, j], Z[1, j], t[i] + h[j]
            if np.hypot(x, y) < RC: hist[i].append((0.0, 0.0, tt)); live[i] = False; continue
            if y < 0 and x < 0:                                       # meets the mirror ray
                f = Y[1, j] / (Y[1, j] - y); hist[i].append((Y[0, j] + f * (x - Y[0, j]), 0.0, t[i] + f * h[j])); live[i] = False; continue
            hist[i].append((x, y, tt)); live[i] = tt < T1 - 1e-9
        X[:, a] = Z; t[a] += h
    return [np.array(q) for q in hist]
