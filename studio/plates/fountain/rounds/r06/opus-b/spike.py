"""The true shape of the equatorial slice, carried through the horizon: r = 2 + z|z|/8. Outside (z > 0) it is Flamm's surface,
inside (z < 0) its continuation (z is a time there); smooth and vertical at r = 2, closed in a point at z = -4, r = 0."""
import numpy as np

R = lambda z: 2 + z * np.abs(z) / 8
Z = lambda r: np.sign(r - 2) * np.sqrt(8 * np.abs(r - 2))


class Eye:
    """Perspective camera below the surface. Page mm, y down."""

    def __init__(self, elev, dist, S, CX, CY, roll=0.0, aim=(0, 0, -1.0)):
        e = np.radians(elev); self.at = np.array(aim, float); self.fwd = np.array([0, np.cos(e), np.sin(e)]); self.E = self.at - dist * self.fwd
        right = np.array([1.0, 0, 0]); up = np.cross(right, self.fwd); c, s = np.cos(np.radians(roll)), np.sin(np.radians(roll))
        self.right, self.up = c * right + s * up, -s * right + c * up; self.S, self.d, self.C = S, dist, np.array([CX, CY])

    def page(self, P):
        D = P - self.E; w = D @ self.fwd; k = self.S * self.d / np.where(w > 0.3, w, np.nan)
        return np.column_stack([self.C[0] + k * (D @ self.right), self.C[1] - k * (D @ self.up)])

    def visible(self, P, n=260):
        """Exact sight line test: does the segment from P to the eye cross the surface?"""
        ok = np.ones(len(P), bool)
        for part in np.array_split(np.arange(len(P)), max(1, len(P) // 20000)):
            t = np.linspace(0, 1, n) ** 1.7; t = np.r_[0.0015, t[t > 0.0015]][None]; p = P[part]
            x, y, z = (p[:, j:j + 1] + t * (self.E[j] - p[:, j:j + 1]) for j in range(3))
            f = np.hypot(x, y) - np.where(z > -4, R(z), 0.0)            # > 0 on the eye's side
            ok[part] = (f > -1e-9).all(1)
        return ok

    def rim(self, z):
        """Where the surface turns edge-on to the eye: closed form in z. Two branches, (len(z), 3) each, nan where there is none."""
        ex, ey, ez = self.E; c = (R(z) - np.abs(z) / 4 * (z - ez)) / np.hypot(ex, ey)
        d = np.arccos(np.where(np.abs(c) <= 1, c, np.nan)); a0 = np.arctan2(ey, ex)
        return [np.column_stack([R(z) * np.cos(a0 + s * d), R(z) * np.sin(a0 + s * d), z]) for s in (1, -1)]
