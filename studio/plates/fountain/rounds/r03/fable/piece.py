"""FOUNTAIN, round 3, line fable: "Cut open". The whole flash in three dimensions, not one plane of it.

Light leaves the lamp in cones (launch angle psi, equal steps). By symmetry each cone sweeps out one SHELL of revolution round the
axis hole-lamp. The front half of every shell is cut away by a plane through that axis, like half an onion, and the camera looks into
the nest. Every line is one whole light ray lying on its shell. Black shells close over the hole; red shells open and leave.

Map of space: isotropic radius rho = (r - 1 + sqrt(r^2 - 2r))/2, the one flat chart of Schwarzschild space that keeps EVERY angle true
(horizon rho = 0.5, light orbit r = 3 at 1.866, lamp r = 2.1 at 0.779).
"""
import os
import sys
from pathlib import Path

import numpy as np
from scipy.ndimage import map_coordinates

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
from lens import *          # noqa: F401,F403
from forms import Camera
from physics import R0, impact, escape_angle, dense_fan
from draw import frame, resample

E = lambda k, v: float(os.environ.get("FT_" + k, v))       # experiment overrides; the defaults are the plate
S, CX, CY = E("S", 117), E("CX", 118), E("CY", 176)         # mm per unit of rho; page position of the hole's centre
AZ, ELEV, ROLL = E("AZ", 0), E("ELEV", -28), np.radians(E("ROLL", -28))
M = int(E("M", 6))                                          # shells inside the escape cone, per side
RAYS, GAP = int(E("RAYS", 2400)), E("GAP", 0.56)              # rays round a full equator (psi = 90); pen gap in mm
TOUCH, MINLEN = E("TOUCH", 2.5), E("MINLEN", 5.0); MINRED = E("MINRED", 24.0)           # mm
TIP, GLARE = E("TIP", 6.0), E("GLARE", 200.0); FILL, SHARE = E("FILL", 18.0), E("SHARE", 0.42)
RHO_H, NT = 0.5, 1441


def rho(u):
    r = 1 / np.maximum(u, 1e-9); return (r - 1 + np.sqrt(np.maximum(r * r - 2 * r, 0))) / 2


def shells(psi):
    """u(phi) on phi = 0..pi for each launch angle, from u'' + u = 3u^2. Clipped at the horizon (0.5) and at infinity (0)."""
    psi = np.asarray(psi, float); h = np.pi / (NT - 1) / 2; b = impact(psi)
    u = np.full(len(psi), 1 / R0); w = -np.cos(psi) / b; out = [u]          # du/dphi = -(dr/dlambda)/b, dr/dlambda = cos(psi)
    dead = np.zeros(len(psi), bool); f = lambda u: 3 * u * u - u
    for k in range(2 * (NT - 1)):
        a1, b1 = w, f(u); a2, b2 = w + h / 2 * b1, f(u + h / 2 * a1); a3, b3 = w + h / 2 * b2, f(u + h / 2 * a2); a4, b4 = w + h * b3, f(u + h * a3)
        un = u + h / 6 * (a1 + 2 * a2 + 2 * a3 + a4); w = np.where(dead, 0, w + h / 6 * (b1 + 2 * b2 + 2 * b3 + b4))
        u = np.where(dead, u, np.clip(un, 0, 0.5)); dead |= (un <= 0) | (un >= 0.5)
        if k % 2: out.append(u)
    return np.array(out).T


class Nest:
    """Which launch angle reached each place first: psi(phi, 1/rho). Shells are its level sets, so hiding is a level test."""

    def __init__(self, step):
        self.step = step; p = dense_fan(2400); p = p[p > 0]; p = p[(p > 1e-4) & (p < np.pi - 1e-4)]
        U = shells(p); Q = 1 / rho(U); self.q = np.linspace(0, 2, 1601); self.T = np.empty((NT, 1601))
        for j in range(NT):
            y = Q[:, j]; ok = np.r_[True, np.diff(np.maximum.accumulate(y)) > 1e-12]
            self.T[j] = np.interp(self.q, y[ok], p[ok])

    def cell(self, X):
        R = np.linalg.norm(X, axis=-1); th = np.arccos(np.clip(X[..., 2] / R, -1, 1))
        v = map_coordinates(self.T, [(th / np.pi * (NT - 1)).ravel(), (np.clip(1 / R, 0, 2) / 2 * 1600).ravel()], order=1)
        return np.floor(v / self.step - 0.5).reshape(R.shape)            # shells at (k + 1/2) step

    def visible(self, P, cam):
        """P on a shell, behind the cut plane (y >= 0). Clear if nothing but one space between two shells lies on the way out."""
        v = -cam.fwd; b = P @ v; c = (P ** 2).sum(1) - RHO_H ** 2; disc = b * b - c
        ok = disc <= 0                            # the ball r = 2 is blank paper; its landing strip in front (under 2 mm) is left out too
        i = np.flatnonzero(ok & (P[:, 1] > 1e-6))
        for part in np.array_split(i, max(1, len(i) // 20000)):
            out = np.maximum(P[part, 1] / -v[1], 1e-4)[:, None]       # length of the sight line up to the cut plane
            near = 0.006 + (np.minimum(out, 4) - 0.006) * np.linspace(0, 1, 56) ** 1.5
            mid = -(P[part] @ v)[:, None] + np.linspace(-3, 3, 48)     # and, for far rays, the stretch that passes the hole
            s = np.clip(np.hstack([near, mid]), np.minimum(0.006, out), out)
            c = self.cell(P[part][:, None] + s[..., None] * v); ok[part] = (c == c[:, :1]).all(1)
        return ok


def page_len(q):
    return np.hypot(*np.diff(q, axis=0).T).sum() if len(q) > 1 else 0.0


class Ink:
    """Raster of what is already drawn, grown by the pen gap."""

    def __init__(self, gap, px=0.08):
        self.px = px; self.a = np.zeros((int(210 / px), int(297 / px)), bool); n = int(np.ceil(gap / px)); g = np.arange(-n, n + 1)
        x, y = np.meshgrid(g, g); k = np.hypot(x, y) * px < gap; self.d = np.column_stack([y[k], x[k]])

    def _ij(self, q): return np.clip((q[:, ::-1] / self.px).astype(int), 8, np.array(self.a.shape) - 9)
    def near(self, q): return self.a[tuple(self._ij(q).T)]
    def add(self, q):
        ij = self._ij(q); ij = (ij[:, None] + self.d[None]).reshape(-1, 2); self.a[tuple(ij.T)] = True


def bridge(ok, short):
    """Let pass interruptions of at most `short` samples."""
    for a, b in runs(~ok):
        if b - a <= short: ok[a:b] = True
    return ok


def piece():
    cam = Camera(-90 + AZ, ELEV); B = frame(CX, CY, S); c, s = np.cos(ROLL), np.sin(ROLL); R = np.array([[c, s], [-s, c]])
    step = escape_angle() / M; psi = (np.arange(int(np.pi / step)) + 0.5) * step; U = shells(psi); nest = Nest(step)
    th = np.linspace(0, np.pi, NT); mm = 0.25
    page = lambda X: cam.project(X)[0] @ R
    topage = lambda q: np.column_stack([CX + S * q[:, 0], CY - S * q[:, 1]])

    def pieces(k, chi, skip=False):
        u = U[k]; land, gone = np.flatnonzero(u >= 0.5), np.flatnonzero(u <= 0.02)
        n = land[0] + 1 if len(land) else gone[0] if len(gone) else NT
        d = rho(u[:n]); t = th[:n]
        P = np.column_stack([d * np.sin(t) * np.cos(chi), d * np.sin(t) * np.sin(chi), d * np.cos(t)])
        P = resample(P, mm / S); q = topage(page(P))
        on = (q[:, 0] > 14.8) & (q[:, 0] < 282.2) & (q[:, 1] > 14.8) & (q[:, 1] < 195.2)
        if skip and not (on & ~ink.near(np.clip(q, 0, 400))).sum() * mm > MINLEN: return []      # no room left for the pen: save the work
        if on.any(): on[on] = nest.visible(P[on], cam)
        on = bridge(on, 3)
        return [q[a:b] for a, b in runs(on) if b - a > 4]

    lamp = topage(page(np.array([[0, 0, rho(1 / R0)]])))[0]
    ink = Ink(GAP); lay = {BLACK: [], RED: []}
    th0 = np.linspace(0, 2 * np.pi, 1500); lay[BLACK].append(np.column_stack([CX + S * RHO_H * np.cos(th0), CY + S * RHO_H * np.sin(th0)])); ink.add(lay[BLACK][0])

    def put(q, colour, whole=False, long=0):
        d = np.hypot(*(q - lamp).T); raw = ~ink.near(q); free = bridge(raw.copy(), int(TOUCH / mm)); free[d < 14] &= raw[d < 14]
        r = np.flatnonzero(free)
        if not len(r): return
        # Near the lamp every ray is closer to its neighbours than a pen: it starts where the pen can tell it apart. Elsewhere a ray is
        # drawn whole; only its last few mm may merge into the edge it is about to pass behind. In the filling pass (long > 0) a ray may
        # also end where it is squeezed into its neighbours, if what is left is a long clean line.
        if long:
            a, z = max(runs(free), key=lambda ab: ab[1] - ab[0])
            if page_len(q[a:z]) < max(long, SHARE * page_len(q)): return
        else:
            a, z = r[0], r[-1] + 1
            if not whole and ((a * mm > TIP and d[a] > GLARE) or (len(q) - z) * mm > TIP or (~free[a:z]).any()): return
        q = q[a:z]
        if page_len(q) < (3 if whole else MINRED if colour == RED else MINLEN): return
        lay[colour].append(q); ink.add(q); return True

    pen = lambda k: RED if psi[k] < escape_angle() else BLACK
    for k in range(len(psi)):                                    # the cut edges: the fan in the plane of the cut
        for chi in (0.0, np.pi):
            for q in pieces(k, chi): put(q, pen(k), True)
    for k in range(len(psi)):                                    # the shells: equal light per line, so rays ~ sin(psi)
        n = 2 * int(round(RAYS * np.sin(psi[k]) / 4)); i = np.arange(1, n)
        order = np.where(i % 2, (i + 1) // 2, n - i // 2)        # from both cut edges towards the back
        rest = [q for j in order for q in pieces(k, np.pi * j / n, True) if not put(q, pen(k))]
        for q in rest if FILL else []: put(q, pen(k), long=FILL)
    w = lambda qs: [np.column_stack([(q[:, 0] - CX) / S, (CY - q[:, 1]) / S]) for q in qs]
    return {"layers": [("light that falls back", BLACK, w(lay[BLACK])), ("light that escapes", RED, w(lay[RED]))], "bounds": B}
