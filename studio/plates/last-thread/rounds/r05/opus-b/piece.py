"""THREAD r05 opus-b, "Spun": space inside the hole, gathered in pleats and spun into its last line.

Space at one moment r inside the horizon is a tube that is flat in itself: only its girth 2 pi r and its length are
physical, so its outline may be drawn as ANY closed curve of that girth. Here the outline is a pleated star, never a
circle. Every moment is that same outline, with its true girth 2 pi r, turned by the angle light has gone round
since the horizon (phi = eta, r = 1 + cos eta), at the true distance x = T sqrt(2/r - 1) = T tan(eta/2) of one hoop
from the middle one. One scale for all three. So every crease is a light ray round the tube, every line across a
pleat is a moment, and the pleats shut on one line, r = 0. Tiles: equal steps of light time, black and pale in turn.
Red: the light that left between two neighbouring creases.
"""
import sys
from pathlib import Path
import numpy as np
from PIL import Image, ImageDraw
from scipy.ndimage import minimum_filter
from lens import *

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
import physics as ph

N, VAL, SKEW = 6, .62, .5              # pleats; depth of the valley; where the valley sits between two crests
T, SC = .22, 172.0                     # comoving distance of the hoop (M); mm per M
TILT, HEAD, ROOT, PH0 = 43.0, 197.0, (52.0, 14.0), -.35   # view off the axis; where the thread points; foot of the axis
STEPS = 14                             # tiles from horizon to last line: equal steps of light time
DARK, PALE = .62, 1.4  # mm between moments
RSTART, REND = .95, .62  # the same on the red pleat, from the frame to the thread
HAIR = .47                              # mm of bare paper between red and black
LIFT = .34                             # mm: closing on its neighbour, a line ends here, ink on ink
FAN = .2                              # share of a line that may run closer than the pen allows (there it ends on its neighbour)
LAST = 12                              # from this step on every pleat is dark: the thread
REDF = 3
W2, H2, Q = 133.5, 90.0, 8

_th, _d = np.radians(TILT), np.radians(HEAD)
U = np.array([np.cos(_d), np.sin(_d)]); V = np.array([-U[1], U[0]])


def outline():
    k = np.arange(N); a = np.c_[k, k + SKEW].ravel() * 2 * np.pi / N; r = np.tile([1, VAL], N)
    p = np.c_[r * np.cos(a), r * np.sin(a)]; p = np.vstack([p, p[:1]])
    return p * 2 * np.pi / np.hypot(*np.diff(p, axis=0).T).sum()          # girth 2 pi at r = 1


SEC = outline()


def place(e, p):
    """Screen point (mm) of section point p (girth 2 pi) at the moment e."""
    e = np.asarray(e, float); r = ph.r_of_eta(e); x = T * np.tan(e / 2); c, s = np.cos(e + PH0), np.sin(e + PH0)
    a = r * (p[..., 0] * c - p[..., 1] * s); b = r * (p[..., 0] * s + p[..., 1] * c)
    return SC * ((a * np.cos(_th) + x * np.sin(_th))[..., None] * U + b[..., None] * V) + ROOT


# fine clock: steps of about 0.05 mm on paper
_g = np.linspace(.004, np.pi - .01, 60000)
_s = np.cumsum(np.hypot(*np.gradient(place(_g, SEC[0] * np.ones((len(_g), 1))), axis=0).T))
E = np.interp(np.arange(0, _s[-1], .12), _s, _g)
E = E[T * np.tan(E / 2) * SC * np.sin(_th) < 330]


def buffer():
    """For each spot of paper, the last (nearest) moment that covers it."""
    im = Image.new("I", (int(2 * W2 * Q), int(2 * H2 * Q)), -1); d = ImageDraw.Draw(im)
    for j, e in enumerate(E):
        d.polygon([tuple(p) for p in (place(np.full(2 * N, e), SEC[:-1]) + [W2, H2]) * Q], fill=j)
    return np.asarray(im)


def join(strokes, reach=.40):
    """Keep the pen down where a moment passes from one pleat to the next: ends that meet on a crease become one stroke.
    The step along the crease (at most reach mm) lies on the crease's own ink."""
    n = len(strokes); P = np.array([p for q in strokes for p in (q[0], q[-1])])
    pairs = cKDTree(P).query_pairs(reach, output_type="ndarray"); d = np.hypot(*(P[pairs[:, 0]] - P[pairs[:, 1]]).T)
    mate = {}; root = list(range(n))
    def find(i):
        while root[i] != i: i = root[i]
        return i
    for a, b in pairs[np.argsort(d)]:
        a, b = int(a), int(b); ra, rb = find(a // 2), find(b // 2)
        if a in mate or b in mate or ra == rb: continue
        mate[a], mate[b] = b, a; root[ra] = rb
    out, done = [], set()
    for e in range(2 * n):
        if e in mate or e // 2 in done: continue                 # start only at free ends
        q = []
        while True:
            i = e // 2; done.add(i); q.append(strokes[i] if e % 2 == 0 else strokes[i][::-1])
            e = mate.get(e ^ 1)
            if e is None: break
        out.append(np.vstack(q))
    return out


def tour(strokes):
    """Nearest next end first, to shorten pen-up travel."""
    A = np.array([q[0] for q in strokes]); Z = np.array([q[-1] for q in strokes]); left = np.ones(len(A), bool); pos = np.array([-W2, H2]); out = []
    for _ in range(len(A)):
        a = np.where(left, np.hypot(*(A - pos).T), 1e9); z = np.where(left, np.hypot(*(Z - pos).T), 1e9)
        i = int(np.argmin(np.minimum(a, z))); left[i] = False
        out.append(strokes[i] if a[i] <= z[i] else strokes[i][::-1]); pos = out[-1][-1]
    return out


def piece():
    B = buffer(); hh, ww = B.shape
    B = minimum_filter(B, 3)                                     # forgive one pixel (0.12 mm)
    def seen(q, j, tol=6):
        ix = np.floor((q + [W2, H2]) * Q).astype(int); ok = (ix >= 0).all(1) & (ix[:, 0] < ww) & (ix[:, 1] < hh)
        out = np.zeros(len(q), bool); out[ok] = B[ix[ok, 1], ix[ok, 0]] <= (np.broadcast_to(j, len(q))[ok] + tol)
        return out
    J = np.arange(len(E)); edges, folds, black, red = [], [], [], []
    cr = lambda a, b: a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0]
    one = np.ones((len(E), 1)); h = 1e-5; front = {}
    for i in range(2 * N):                                       # creases: light rays
        q = place(E, np.broadcast_to(SEC[i], (len(E), 2)))
        for a, b in runs(seen(q, J, 8)):
            if b - a > 12: edges.append(q[a:b])
    for i in range(2 * N):                                       # where a pleat turns away from the eye: its own limb
        p0, p1 = SEC[i], SEC[i + 1]; C = place(E, p1 * np.ones((len(E), 1))) - place(E, p0 * np.ones((len(E), 1)))
        dv = lambda p: (place(E + h, p * np.ones((len(E), 1))) - place(E - h, p * np.ones((len(E), 1)))) / (2 * h)
        A0, A1 = dv(p0), dv(p1)
        c0, c1 = cr(A0, C), cr(A1, C); front[i] = (c0, c1); s = c0 / (c0 - c1); ok = (s > 0) & (s < 1)
        q = place(E, p0 + (p1 - p0) * np.where(ok, s, 0)[:, None])
        for a, b in runs(ok & seen(q, J, 8)):
            if b - a > 12: folds.append(q[a:b])
    sg = np.linspace(0, 1, 260)
    mid = len(E) // 2; SIGN = np.sign(sum(a[mid] + b[mid] for a, b in front.values()))
    for i in range(2 * N):
        c0, c1 = front[i]
        P = SEC[i] + (SEC[i + 1] - SEC[i]) * sg[:, None]; last = None; tile = -1; flip = False
        for j, e in enumerate(E):
            q = place(np.full(len(sg), e), P); v = seen(q, j) & (SIGN * (c0[j] + (c1[j] - c0[j]) * sg) > 0)
            if v.sum() < 4: continue
            w = q[v]; w = w[(np.abs(w) <= [W2, H2]).all(1)]             # no scrap that only skims the frame
            if len(w) < 2 or (H2 - np.abs(w[:, 1])).max() < 1 or (W2 - np.abs(w[:, 0])).max() < 1: continue
            k = int(e / np.pi * STEPS)
            pitch = np.interp(e, [.5, 2.2], [RSTART, REND]) if i == REDF else (DARK if (k + i) % 2 or k >= LAST else PALE)
            tone = np.max if pitch == PALE else np.mean      # a pale fan is judged at its wide end
            if k != tile and i != REDF: pitch, tone = .56, np.mean
            if last is not None:
                t = q[-1] - q[0]; n = np.array([-t[1], t[0]]) / np.hypot(*t); g = np.abs((q - last) @ n)[v]
                if tone(g) < pitch or np.quantile(g, FAN) < .47: continue
            tile = k; last = q
            for a, b in runs(v):
                L = np.hypot(*(q[b - 1] - q[a]))
                if L > 1.5: (red if i == REDF else black).append(q[a:b][::-1] if flip else q[a:b])
            flip = not flip
    rim = cKDTree(np.vstack([densify(q, .1) for q in edges + folds]))      # red never touches black: a bare hairline between them
    red = [q[a:b] for q in (densify(q, .1) for q in red) for a, b in runs(rim.query(q, distance_upper_bound=HAIR)[0] > HAIR) if b - a > 9]
    black = [q for q in black if rim.query(q)[0].max() > .6]                # a pleat seen edge-on, too thin for the pen, stays bare
    black, red = tour(join(black)), tour(red)
    return {"layers": [("light rays", BLACK, edges + folds, .9), ("moments", BLACK, black, LIFT), ("one light", RED, red, LIFT)],
            "bounds": (-W2, -H2, W2, H2)}
