"""One-field drawing: lines part around bodies, merge tangentially, and the gate counts lines that crash."""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "studio" / "kit"))

import field  # noqa: E402
import gate  # noqa: E402


def test_crashing_ends_are_counted_and_tangent_joins_are_not():
    wall = np.array([[100.0, 40.0], [100.0, 160.0]])
    assert len(gate.crash_ends([wall, np.array([[50.0, 100.0], [99.8, 100.0]])])[0]) == 1
    t = np.linspace(0, 1, 200)[:, None]                     # curves over until it lies on the wall
    join = (1 - t) ** 2 * [60.0, 60.0] + 2 * t * (1 - t) * [100.0, 90.0] + t ** 2 * [100.0, 130.0]
    assert len(gate.crash_ends([wall, join])[0]) == 0


def test_level_lines_flow_around_a_body():
    X, Y = field.grid((-10, -6, 10, 6), 200)
    body = np.hypot(X, Y) < 2
    F = field.flow_around(Y, [body])
    lines = field.level_lines(F, X, Y, np.arange(-5.05, 5.1, 0.5))
    assert len(lines) >= 20
    assert min(np.hypot(*q.T).min() for q in lines) > 1.85      # none enters the body
    assert all(abs(q[0, 0]) > 9.9 and abs(q[-1, 0]) > 9.9 for q in lines)   # none stops at it either


def test_merge_keeps_the_gap_and_joins_tangentially():
    x = np.linspace(0, 100, 800)
    a, b = np.column_stack([x, 50 + 0 * x]), np.column_stack([x, 50.1 + 0.0016 * (x - 50) ** 2])
    out = field.merge([a, b], gap=0.5)
    assert len(out) == 3                                    # the second line leaves, joins and leaves again
    assert len(gate.crash_ends(out)[0]) == 0


def test_soft_fill_is_closed_loops_with_the_requested_gap():
    t = np.linspace(0, np.pi, 200)
    half = np.column_stack([10 * np.cos(t), 10 * np.sin(t)])
    loops = field.soft_fill(half, near=0.5, far=1.0)
    assert len(loops) >= 5
    assert all(np.hypot(*(q[0] - q[-1])) < 1e-6 for q in loops)
    assert np.hypot(*(loops[1][:, None] - loops[2][None]).transpose(2, 0, 1)).min() > 0.4


def test_graded_disc_never_closes_up_below_near():
    rings = field.graded_disc((0, 0), 20, near=0.5, far=1.2, focus=(0.4, 0.1))
    gaps = [np.hypot(*(a[::10, None] - b[None]).transpose(2, 0, 1)).min() for a, b in zip(rings, rings[1:])]
    assert min(gaps) > 0.49
