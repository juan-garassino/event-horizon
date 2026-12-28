"""End to end check of the finished plate: read render.svg, turn drawn points back into viewing angles, integrate each light ray
(u'' = -u + 3u^2) to the horizon or to infinity, and compare the angle it ends at with the ruling. Also: where strokes end."""
import sys
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
ROOT = Path(__file__).resolve().parents[6]; sys.path[:0] = [str(ROOT), str(ROOT / "studio" / "kit")]
import gate
from piece import P, Sky, axis, circles

ro = P["ro"]; S = Sky(ro); k = P["ring"] / (2 * np.tan(S.ring / 2)); ax = axis(P["tilt"], P["page"]); Rs = 2 * np.tan(S.shadow / 2) * k


def end_of_ray(xy):
    x, y = xy[0] - P["cx"], P["cy"] - xy[1]; th = 2 * np.arctan(np.hypot(x, y) / k / 2); psi = np.arctan2(y, x)
    out = lambda p, u: u[0]; fall = lambda p, u: u[0] - .5
    out.terminal = fall.terminal = True; out.direction = -1
    s = solve_ivp(lambda p, u: [u[1], -u[0] + 3 * u[0] ** 2], (0, 40), [1 / ro, np.sqrt(1 - 2 / ro) / (ro * np.tan(th))], events=(out, fall), rtol=1e-9, atol=1e-11)
    sky = len(s.t_events[0]) > 0; Phi = s.t_events[0 if sky else 1][0]
    v = [np.sin(Phi) * np.cos(psi), np.sin(Phi) * np.sin(psi), -np.cos(Phi)]
    return np.degrees(np.arccos(np.dot(v, ax))), int(Phi // np.pi), "sky" if sky else "horizon"


if __name__ == "__main__":
    rng = np.random.default_rng(0); rows = {}
    want = {("sky", 0): (0, 1), ("horizon", 0): P["ball"], ("horizon", 1): P["again"], ("sky", 1): P["second"], ("sky", 2): P["third"]}
    print(f"shadow radius {Rs:.2f} mm")
    for name, colour, strokes in gate.read(Path(__file__).with_name("render.svg")):
        op = [q for q in strokes if np.hypot(*(q[0] - q[-1])) > .02]
        off = [min(abs(e[0] - 15), abs(e[0] - 282), abs(e[1] - 15), abs(e[1] - 195)) for q in op for e in (q[0], q[-1])]
        L = sorted(np.hypot(*np.diff(q, axis=0).T).sum() for q in op)
        print(f"{colour} {name}: {len(strokes)} strokes, {len(op)} open, open ends off the frame by at most {max(off, default=0):.3f} mm, shortest open {np.round(L[:5], 1)}")
        for q in strokes:
            for p in q[rng.integers(0, len(q), 3)]:
                d, h, kind = end_of_ray(p); r = rows.setdefault((kind, h, colour), [0, 0.]); r[0] += 1
                r[1] = max(r[1], abs(circles(P, want.get((kind, h), (0, 1))) - d).min())
    for key, (n, e) in sorted(rows.items(), key=str): print(key, f"{n} points, worst {e:.3f} deg off its circle")
