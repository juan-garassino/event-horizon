"""Wound Spokes, r09 opus-b: OVER THE EDGE. The same painted fans of gas, but drawn as a map of space instead of a photograph,
so the lines do not freeze at the horizon: they cross it, change to red, and fall on toward r = 0 until the lip of the throat
hides them.

Clock: free-fall (Painleve-Gullstrand) time, dT = dt + sqrt(2/r)/(1-2/r) dr. It is regular at r = 2, and at one instant of it
the plane of the disk is exactly flat, so radii and angles on the sheet are true to scale before the tilt.
Relief: the plane is drawn sunk by K v, v = sqrt(2/r) = the speed at which space falls inward there; v = 1 (light) is the horizon.
Gas: orbit plus slow drift outside 6M (smooth join of r03/opus), free fall with the momentum of the 6M orbit inside.
"""
import numpy as np
from lens import BLACK, BLUE, RED, densify
from scipy.spatial import cKDTree

DRIFT, L = 0.02, np.sqrt(12)
W0 = np.sqrt(2) * DRIFT
E = np.sqrt(8 / 9 + W0 ** 2)


def drift(r):
    x = r / 6 - 1
    return DRIFT * (1 + x) ** -4 * (1 + 4.5 * x * np.exp(-x / 0.3))


def _clock():
    """Free-fall time and azimuth the gas spends between r and 6M (negative inside)."""
    cum = lambda f, x: np.r_[0, np.cumsum((f[1:] + f[:-1]) / 2 * np.diff(x))]
    a = 6 * np.linspace(1e-3, 1, 60001) ** 2
    v, s = np.sqrt(W0 ** 2 + (6 / a - 1) ** 3 / 9), np.sqrt(2 / a)          # v = -dr/dtau
    A = cum((1 + L * L / a ** 2 + v * v) / (E + s * v) / v, a)               # dT/dtau, in the form that is regular at r = 2
    B = cum(L / a ** 2 / v, a)
    o = np.geomspace(6, 300, 60001)
    C = cum(1 / drift(o) - np.sqrt(2 / o) / (1 - 2 / o), o)
    D = cum(o ** -1.5 / drift(o), o)
    return np.r_[a, o[1:]], np.r_[A - A[-1], C[1:]], np.r_[B - B[-1], D[1:]]


_r, _A, _B = _clock()


def wound(r, T):
    """Azimuth gained since painting by the gas that is now at r."""
    r0 = np.interp(np.interp(r, _r, _A) + T, _A, _r)
    return np.interp(r0, _r, _B) - np.interp(r, _r, _B)


class View:
    """Orthographic, tilted by `elev` above the plane. hidden() is exact for this relief: along one screen
    column a point is hidden when a nearer part of the surface already stands higher on the page."""

    def __init__(self, K, elev, reach=26.0):
        self.K, self.s, self.c = K, np.sin(np.radians(elev)), np.cos(np.radians(elev))
        self.x = np.r_[-np.geomspace(reach, 1e-3, 1500), np.geomspace(1e-3, reach, 1500)]
        self.y = np.r_[-np.geomspace(reach, 1e-3, 3000), np.geomspace(1e-3, reach, 3000)]
        X, Y = np.meshgrid(self.x, self.y, indexing="ij")
        self.top = np.maximum.accumulate(self._up(np.hypot(X, Y), Y), axis=1)
        from scipy.interpolate import RegularGridInterpolator as RGI
        self._top = RGI((self.x, self.y), self.top, bounds_error=False, fill_value=-1e9)

    def _up(self, r, y):
        return y * self.s - self.K * np.sqrt(2 / r) * self.c

    def lip(self):
        """The near edge of the throat: where the surface, followed away from the viewer, turns down out of sight."""
        a = np.linspace(np.pi, 2 * np.pi, 4001)[1:-1]            # on the edge d(up)/dy = 0, so r^2.5 = -(K c / sqrt 2 s) y
        r = (self.K * self.c / np.sqrt(2) / self.s * -np.sin(a)) ** (2 / 3)
        q, seen = self.draw(r, a)
        x = q[:, 0]; mid = len(x) // 2                           # the visible stretch lies between its two cusps
        return q[int(np.argmin(x[:mid])):mid + int(np.argmax(x[mid:])) + 1]

    def draw(self, r, phi):
        x, y = r * np.cos(phi), r * np.sin(phi); up = self._up(r, y)
        return np.column_stack([x, up]), up >= self._top(np.column_stack([x, y])) - 1e-2


NEAR, LEAD = 0.50, 3.0                       # mm: closest approach of two lines, and the length over which one is led onto the other
TOUCH = 0.10                                 # mm: a line that reaches the ink of the lip in front of it stops on it


def runs(keep):
    i = np.flatnonzero(np.diff(np.r_[0, keep.astype(int), 0]))
    return [(a, b) for a, b in zip(i[::2], i[1::2]) if b - a > 2]


def side(y):
    """Near wall / far wall flag, as a distance."""
    return 0.1 * np.tanh((y + 0.5) / 0.2)


def lay(lines, lip, near, lead, touch):
    """Inside the horizon neighbours are squeezed together without limit. When a line comes within a pen's reach of one already
    laid (same fan, same wall of the throat) it is led onto it and the two go on as one thread; every line that is still open
    runs to the lip and stops on its ink. `lines` come in order of rank, so what stays open is evenly spaced."""
    out, kept, edge = [], {}, cKDTree(lip)
    for pen, q, seen, r, y in lines:
        seen = seen.copy(); mine = kept.setdefault(pen, [])
        k = np.flatnonzero(seen & (r < 2)); hit = np.flatnonzero(edge.query(q[k])[0] < touch)
        if len(hit): seen[k[hit[0]] + 1:] = False
        p = np.column_stack([q, side(y)])                        # the third column keeps the near and the far wall apart
        k = np.flatnonzero(seen & (r < 2.6))
        if mine and len(k):
            d, j = cKDTree(np.vstack(mine)).query(p[k]); hit = np.flatnonzero(d < near)
            if len(hit):
                s = k[hit[0]]; stop = s + int(np.argmin(np.r_[seen[s:], False]))        # first hidden sample
                target = cKDTree(mine[int(np.searchsorted(np.cumsum([len(m) for m in mine]), j[hit[0]], side="right"))])
                arc = np.r_[0, np.cumsum(np.hypot(*np.diff(q[s:stop], axis=0).T))]
                e = min(s + int(np.searchsorted(arc, lead)) + 1, stop)
                if arc[e - s - 1] > lead / 2:
                    u = (arc[: e - s] / arc[e - s - 1])[:, None]; u = u * u * (3 - 2 * u)
                    on = target.data[target.query(p[s:e])[1]][:, :2]
                    q = q.copy(); q[s:e] = q[s:e] * (1 - u) + on * u; seen[e:] = False
        out.append((q, seen)); mine.append(np.column_stack([q, side(y)])[seen & (r < 2.8)])
    return out


def rank(n):
    """Order in which a fan's lines are laid: both edges, then ever finer halvings."""
    z = lambda i: 99 if i in (0, n - 1) else (i & -i)
    return sorted(range(n), key=lambda i: (-z(i), i))


def on_page(q, b, shortest):
    """Pieces of q that show on the page, each kept one sample past the frame so the frame does the cutting. A corner scrap
    shorter than `shortest` is left out whole."""
    ok = (q[:, 0] > b[0]) & (q[:, 0] < b[2]) & (q[:, 1] > b[1]) & (q[:, 1] < b[3])
    return [q[max(i - 1, 0):j + 1] for i, j in runs(ok) if np.hypot(*np.diff(q[i:j], axis=0).T).sum() > shortest]


def piece(T=74.0, width=14.8, ex=0.59, ey=0.64, K=3.0, elev=55.0, turn=12.0, black=(0, 68, 49), blue=(180, 62, 33), r_end=0.05, near=NEAR, lead=LEAD):
    h = width * 180 / 267
    bounds = (-ex * width, -ey * h, (1 - ex) * width, (1 - ey) * h)
    mm = width / 267                          # one millimetre in units of M
    view = View(K, elev)
    r = np.unique(np.r_[np.geomspace(60, 2, 3000), 2 * np.linspace(1, np.sqrt(r_end / 2), 1800) ** 2])[::-1]
    w, pens, lines = wound(r, T), [], []
    for (mid, half, n), pen in ((blue, BLUE), (black, BLACK)):
        p0 = np.radians(turn + mid + np.linspace(-half, half, n))
        for i in rank(n):
            lines.append((pen, *view.draw(r, p0[i] + w), r, r * np.sin(p0[i] + w))); pens.append(pen)
    lip = densify(view.lip(), 0.1 * mm)
    out, i2 = {BLACK: [], BLUE: [], RED: [lip]}, int(np.argmin(np.abs(r - 2)))
    for pen, (q, seen) in zip(pens, lay(lines, lip, near * mm, lead * mm, TOUCH * mm)):
        for a, b in runs(seen):
            if a < i2: out[pen] += on_page(q[a:min(b, i2 + 1)], bounds, 4 * mm)
            if b > i2 + 1: out[RED].append(q[max(a, i2):b])
    return {"layers": [("free gas, first fan", BLACK, out[BLACK]), ("free gas, second fan", BLUE, out[BLUE]),
                       ("inside the horizon", RED, out[RED])], "bounds": bounds}
