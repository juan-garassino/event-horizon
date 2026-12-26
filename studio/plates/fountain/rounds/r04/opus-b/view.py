"""The nest seen from outside: which shell of light each point of the page shows. Shared by the plate and the previews."""
import numpy as np
from through import First, trace, X0, escape_angle
from forms import Camera

HMIN = np.exp(-np.pi) / 2            # radius of r = 0 in the chart (x = -pi)


class Nest:
    """Shells psi = (k + 1/2) step swept round the lamp-hole axis (z), front half (y < 0) taken away. S mm per chart unit."""

    def __init__(self, S, CX, CY, elev, roll, M=6, first=None):
        self.S, self.CX, self.CY = S, CX, CY; self.cam = Camera(-90, elev); c, s = np.cos(np.radians(roll)), np.sin(np.radians(roll))
        self.R = np.array([[c, s], [-s, c]]); self.step = escape_angle() / M; self.F = first or First(); self.f = self.cam.fwd

    def page(self, X):
        q = self.cam.project(X)[0] @ self.R; return np.column_stack([self.CX + self.S * q[:, 0], self.CY - self.S * q[:, 1]])

    def cut(self, p):
        """Page point (mm) -> the point of the cut plane y = 0 that covers it."""
        q = np.column_stack([(p[:, 0] - self.CX) / self.S, (self.CY - p[:, 1]) / self.S]) @ self.R.T
        P = q[:, :1] * self.cam.right + q[:, 1:] * self.cam.up; return P - (P[:, 1] / self.f[1])[:, None] * self.f

    def level(self, X):
        r = np.linalg.norm(X, axis=1); th = np.arccos(np.clip(X[:, 2] / np.maximum(r, 1e-12), -1, 1)); x = np.log(np.maximum(2 * r, 1e-9))
        v = self.F(th, x) / self.step - 0.5; v[x < -np.pi] = -9.0; return v            # -9: r = 0 itself

    def look(self, p, n=260, far=9.0):
        """First shell met behind the cut plane. Returns cell at the cut, shell index (nan = none, -9 = r = 0), hit point (N, 3)."""
        P = self.cut(p); s0 = P @ self.f; d = np.sqrt(np.maximum((P ** 2).sum(1) - s0 ** 2, 1e-8)); w0 = np.arcsinh(s0 / d)
        w1 = np.arcsinh((np.maximum(s0, 0) + far) / d); at = lambda i, w: P[i] + (d[i] * np.sinh(w) - s0[i])[:, None] * self.f
        k0 = np.floor(self.level(P)); K = np.full(len(P), np.nan); W = np.zeros(len(P)); live = np.arange(len(P)); last = w0.copy()
        for t in np.linspace(0, 1, n)[1:]:
            if not len(live): break
            w = w0[live] + (w1 - w0)[live] * t; k = np.floor(self.level(at(live, w))); h = k != k0[live]; j = live[h]
            if len(j):
                a, b = last[j].copy(), w[h].copy()
                for _ in range(16):
                    m = (a + b) / 2; same = np.floor(self.level(at(j, m))) == k0[j]; a = np.where(same, m, a); b = np.where(same, b, m)
                kb = np.floor(self.level(at(j, b))); K[j] = np.where(kb < -5, -9, np.where(kb > k0[j], k0[j] + 1, k0[j])); W[j] = b
            last[live] = w; live = live[~h]
        return k0, K, at(np.arange(len(P)), W)
