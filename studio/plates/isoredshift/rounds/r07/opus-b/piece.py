"""ISOREDSHIFT r07 / opus-b: "Both faces". The disk is seen almost exactly edge-on, so the hole shows its two
faces at once: the far half's top bent up over the shadow (direct image) and its underside bent down below it (the
ghost), with the near half as a thin blade across the page. The gas is followed past r = 6 down to the
horizon, where 1+z is infinite, so no contour stops at an inner edge: it closes round the hole, leaves by the
frame, or passes behind the blade."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from lens import *
from forms import *
from contourpy import contour_generator
from field import Disk

INCL, RDISK = 88.8, 150.0
WIDE = 32.0; X0, Y0 = -14.5, -10.1
WIN = (X0, Y0, X0 + WIDE, Y0 + WIDE * 180 / 267)
D_STEP, H_STEP, S_MAX = 0.005, 0.05, 3.0     # ladder s_k = d sinh(k h) / h in s = ln(1+z), the same for both pens
LAT = np.arange(5, 90, 5.0)                     # horizon latitudes


def clip(lines, inside):
    out = []
    for q in lines:
        ok = inside(q)
        if len(q) > 3 and ok.any(): 
            if ok[0] and ok[-1] and not ok.all() and np.allclose(q[0], q[-1]):     # closed: start at a cut
                j = int(np.flatnonzero(~ok)[0]); q = np.vstack([q[j:-1], q[:j + 1]]); ok = inside(q)
            out += split(q, ok)
    return out


class Sheet:
    """Lines between the lines, without saturation (the mapmaker's cliff rule). Lines are laid coarse levels first;
    a finer one is drawn only while it has CLEAR mm of paper, and where the slope squeezes it out it FUSES into
    the neighbouring line (a drawn Y-junction over JOIN mm), so it never stops in mid-air."""
    CLEAR, OPEN, JOIN, SHORT = 0.61, 0.95, 3.4, 9.0
    def __init__(self, front): self.front = front; self.lines, self.out = [], {}                 # lines: (pen, points mm, tree, image)

    def fuse(self, key, ext, img):
        """Bend the line's own continuation onto the neighbour that runs along with it."""
        best = None; d = np.diff(ext, axis=0, append=ext[-1:]); turn = np.flatnonzero((d[:-1] @ d[0]) < 0.4 * (d[0] @ d[0]))
        if len(turn) and turn[0] > 5: ext = ext[:turn[0]]                # do not follow the line round its own bend
        for c, pts, t, im in self.lines:
            if im != img: continue
            d0 = t.query(ext[0])[0]
            if d0 > 1.3: continue
            d, j = t.query(ext); tgt = pts[j]; run = np.hypot(*(tgt[-1] - tgt[0])) / np.hypot(*(ext[-1] - ext[0]))
            cost = d.mean() + 3 * abs(1 - run) + (0 if c == key else 0.6)
            if best is None or cost < best[0]: best = cost, tgt
        if best is None: return ext[:0]
        w = np.linspace(0, 1, len(ext))[:, None]; w = w * w * (3 - 2 * w)
        return ext * (1 - w) + best[1] * w

    def add(self, key, q, avoid=True):
        img = int(q[len(q) // 2, 1] < self.front(q[len(q) // 2, 0]))      # 0: near blade and direct image, 1: ghost
        k = 267 / WIDE; p = densify(q * k, 0.1); pieces = [p]
        if avoid:
            tree = cKDTree(np.vstack([l[1] for l in self.lines if l[3] == img])); free = tree.query(p)[0] > self.CLEAR
            if np.allclose(p[0], p[-1]) and not free.all():             # closed: start where it is squeezed out
                j = sum(max(runs(~free), key=lambda ab: ab[1] - ab[0])) // 2; p = np.vstack([p[j:-1], p[:j + 1]])
            dist = tree.query(p)[0]; core = dist > self.OPEN; pieces = []; n = int(self.JOIN / 0.1)
            for a, b in runs(dist > self.CLEAR):
                if not core[a:b].any() or (b - a) * 0.1 < self.SHORT: continue
                head, tail = p[max(a - n, 0):a][::-1], p[b:b + n]
                seg = [p[a:b]]
                if len(head) > 1: seg = [self.fuse(key, head, img)[::-1]] + seg
                if len(tail) > 1: seg = seg + [self.fuse(key, tail, img)]
                pieces.append(np.vstack(seg))
        lo, hi = np.array(WIN[:2]) * k, np.array(WIN[2:]) * k
        for s in pieces:
            if ((s > lo) & (s < hi)).all(1).sum() * 0.1 < 6: continue   # a corner nick, not a line
            self.lines.append((key, s, cKDTree(s), img)); self.out.setdefault(key, []).append(s / k)


def rank(k):
    """2-adic order: every 16th level first, then the 8ths between them, then 4ths, halves, singles."""
    return -min(int(k & -k), 16)


def scene():
    pad = 0.3
    x = np.arange(WIN[0] - pad, WIN[2] + pad, 0.0125)
    fine = np.arange(-0.6, 0.6, 0.004)
    y = np.r_[np.arange(WIN[1] - pad, -0.6, 0.0125), fine, np.arange(0.6, WIN[3] + pad, 0.0125)]
    X, Y = np.meshgrid(x, y); ba = lambda X, Y: (np.maximum(np.hypot(X, Y), 0.006), np.arctan2(X, -Y))
    disk = Disk(INCL, RDISK); b, a = ba(X, Y)
    u0, z0 = disk.field(0, b, a); u1, z1 = disk.field(1, b, a)
    assert (u0[Y > 0] >= 1 / RDISK).all(), "far rim on the page"
    below = u0 < 1 / RDISK
    assert (u1[below] >= 1 / RDISK).all(), "ghost rim on the page"
    front = lambda q: disk.field(0, *ba(q[:, 0], q[:, 1]))[0] >= 1 / RDISK          # on the near blade or above it
    c0, c1 = (contour_generator(x, y, np.log(np.maximum(z, 1e-3))) for z in (z0, z1))
    k = np.arange(1, 200); s = D_STEP * np.sinh(k * H_STEP) / H_STEP
    both = lambda v: clip(c0.lines(v), front) + clip(c1.lines(v), lambda q: ~front(q))
    e0, e1 = (contour_generator(x, y, u) for u in (u0, u1))
    rim = [q for q in e0.lines(1 / RDISK) if q[:, 1].mean() < 0]
    edge = clip(e0.lines(0.4999), front) + clip(e1.lines(0.4999), lambda q: ~front(q))
    # the horizon itself: where each swallowed ray lands, as latitude above the disk plane
    ray = disk.rays; ph = np.argmax(ray.U >= 0.5, axis=1) * ray.h; cap = ray.U.max(1) >= 0.5
    phx = np.interp(b, ray.b[cap], ph[cap], right=np.nan)
    ci, si = np.cos(disk.i), np.sin(disk.i)
    lat = np.degrees(np.arcsin(np.clip(np.cos(phx) * ci + np.sin(phx) * (Y / b) * si, -1, 1)))
    dark0, dark1 = (np.where(u >= 0.5, 1, 0) for u in (u0, u1))
    up = np.where((dark0 == 1) & (lat > 0), lat, np.nan)
    cu = contour_generator(x, y, up); cd = contour_generator(x, y, np.where((dark1 == 1) & (Y < 0), -lat, np.nan))
    r = max(rim, key=len); r = r[np.argsort(r[:, 0])]; sh = Sheet(lambda x: np.interp(x, r[:, 0], r[:, 1]))
    for q in both(0.0) + edge: sh.add("black", q, avoid=False)
    for n in sorted(k[s < S_MAX], key=lambda n: (rank(n), n)):
        for q in both(s[n - 1]): sh.add("red", q)
        if s[n - 1] < 0.6:
            for q in both(-s[n - 1]): sh.add("blue", q)
    for v in LAT:
        for q in clip(cu.lines(v), front) + clip(cd.lines(v), lambda q: ~front(q)): sh.add("black", q, avoid=False)
    return sh.out, rim


def piece():
    g, rim = scene()
    return {"layers": [("blueshift", BLUE, g["blue"]), ("redshift", RED, g["red"]),
                       ("no shift, front edge, horizon", BLACK, g["black"] + rim)], "bounds": WIN}
