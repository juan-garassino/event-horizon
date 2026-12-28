"""End to end check of the finished plate: read render.svg, turn drawn points back into viewing angles, integrate each light ray
(u'' = -u + 3u^2) from the observer to the horizon or to infinity, and measure how far the point it ends at is from the circle
that was meant. Also: where strokes end. Run: OMP_NUM_THREADS=1 uv run python .../r10/opus-a/check_plate.py"""
import sys
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
ROOT = Path(__file__).resolve().parents[6]; sys.path[:0] = [str(ROOT), str(ROOT / "studio" / "kit")]
import gate
from piece import P, Sky, axis

ro = P["ro"]; S = Sky(ro); k = P["ring"] / (2 * np.tan(S.ring / 2)); ax = axis(P["tilt"], P["page"]); Rs = 2 * np.tan(S.shadow / 2) * k


def end_of_ray(xy):
    """Page point (mm) -> (angle from the axis of the ruling, half turns, 'sky' or 'horizon')."""
    x, y = xy[0] - P["cx"], P["cy"] - xy[1]; th = 2 * np.arctan(np.hypot(x, y) / k / 2); psi = np.arctan2(y, x)
    out = lambda p, u: u[0]; fall = lambda p, u: u[0] - .5
    out.terminal = fall.terminal = True; out.direction = -1
    s = solve_ivp(lambda p, u: [u[1], -u[0] + 3 * u[0] ** 2], (0, 40), [1 / ro, np.sqrt(1 - 2 / ro) / (ro * np.tan(th))], events=(out, fall), rtol=1e-10, atol=1e-12)
    sky = len(s.t_events[0]) > 0; Phi = s.t_events[0 if sky else 1][0]
    v = [np.sin(Phi) * np.cos(psi), np.sin(Phi) * np.sin(psi), -np.cos(Phi)]      # the observer sits at -z from the hole
    return np.degrees(np.arccos(np.dot(v, ax))), Phi / np.pi, "sky" if sky else "horizon"


if __name__ == "__main__":
    rng = np.random.default_rng(0)
    print(f"shadow radius {Rs:.2f} mm, Einstein ring {P['ring']} mm")
    rows = {}
    for name, colour, strokes in gate.read(Path(__file__).with_name("render.svg")):
        ends = [min(abs(e[0] - 15), abs(e[0] - 282), abs(e[1] - 15), abs(e[1] - 195)) for q in strokes if np.hypot(*(q[0] - q[-1])) > .02 for e in (q[0], q[-1])]
        print(f"{name}: {len(strokes)} strokes, {len(ends) // 2} open, furthest open end from the frame {max(ends, default=0):.2f} mm")
        for q in strokes:
            R = np.hypot(q[:, 0] - P["cx"], q[:, 1] - P["cy"])
            pts = q[rng.integers(0, len(q), 4)]; e = [end_of_ray(p) for p in pts]; kind = e[0][2]; h = int(np.median([x[1] for x in e]))
            step, first = {("sky", 0): (P["sky"], P["sky"]), ("horizon", 0): (P["ball"], P["ball0"]), ("sky", 1): (P["turn"], P["toff"] * P["turn"]),
                           ("horizon", 1): (P["hturn"], P["hoff"] * P["hturn"]), ("sky", 2): (90, 45)}[kind, h]
            d = np.array([x[0] for x in e if int(x[1]) == h and x[2] == kind]); near = first + step * round((np.median(d) - first) / step)
            r = rows.setdefault((kind, h, colour), dict(n=0, deg=0, mm=[], lo=1e9, hi=-1e9, L=0)); r["n"] += 1; r["deg"] = max(r["deg"], abs(d - near).max())
            r["lo"], r["hi"] = min(r["lo"], (R - Rs).min()), max(r["hi"], (R - Rs).max()); r["L"] += np.hypot(*np.diff(q, axis=0).T).sum() / 1000
    for (kind, h, colour), r in sorted(rows.items(), key=str):
        print(f"{kind:8s} {h} half turns {colour}: {r['n']:3d} strokes, {r['L']:5.1f} m, {r['lo']:7.2f} to {r['hi']:6.2f} mm from the shadow edge, worst drawn point {r['deg']:.3f} deg off its circle")
