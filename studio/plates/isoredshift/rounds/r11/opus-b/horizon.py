"""Inside the rim (M = 1): where each swallowed sight line lands on the horizon.

A sight line inside the rim reaches r = 2 before it meets the disk, so whatever the gas does, no gas light can come from there: the thing
seen is the horizon itself. The sight line gets there after a turn phi_h(b) round the hole (du/dphi)^2 = 1/b^2 - u^2 + 2u^3, from
u = 1/r0 to 1/2. phi_h runs from 0 (straight at the hole) past 90 degrees: light bending shows the front AND the back of the hole at once.
chi = angle on the horizon between the landing point and the point nearest the eye on the rim: 0 at the front, 180 degrees at the back."""
import numpy as np
from scipy.interpolate import CubicSpline


class Landing:
    def __init__(self, eye):
        hit = eye.U.max(1) >= 0.5; self.psi = eye.psi[hit]; j = np.argmax(eye.U[hit] >= 0.5, axis=1); i = np.arange(hit.sum())
        u0, v0 = eye.U[hit][i, j - 1], eye.V[hit][i, j - 1]; d = (0.5 - u0) / v0; acc = -u0 + 3 * u0 ** 2; jerk = (6 * u0 - 1) * v0
        for _ in range(5): d = d - (u0 + v0 * d + acc * d ** 2 / 2 + jerk * d ** 3 / 6 - 0.5) / (v0 + acc * d + jerk * d ** 2 / 2)
        self.turn = eye.phi[j - 1] + d; self.f = CubicSpline(self.psi, self.turn); self.sini, self.cosi = np.sin(eye.i), np.cos(eye.i)

    def point(self, X, Y, focal):
        """Landing point as a unit vector (toward the eye along the disk plane, toward the receding side, along the disk axis)."""
        R = np.maximum(np.hypot(X, Y), 1e-9); psi = np.arctan(R / focal); f = np.where(psi < self.psi[-1], self.f(np.minimum(psi, self.psi[-1])), np.nan)
        c, s = np.cos(f), np.sin(f); sy = Y / R
        return np.stack([c * self.sini - s * self.cosi * sy, s * X / R, c * self.cosi + s * self.sini * sy], -1)

    def chi(self, X, Y, focal): return np.degrees(np.arccos(np.clip(self.point(X, Y, focal)[..., 0], -1, 1)))
