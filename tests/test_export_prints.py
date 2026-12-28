"""The print export must never draw on a travel move, and must reproduce the strokes it was given."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from export_prints import colour_name, gcode, read_back  # noqa: E402


def test_gcode_reads_back_as_the_same_strokes():
    strokes = [np.array([[20.0, 30.0], [40.0, 50.0], [41.5, 50.0]]), np.array([[100.0, 100.0], [120.0, 90.0]])]
    back = read_back(gcode(strokes))
    assert len(back) == 2
    for a, b in zip(back, strokes):
        assert np.allclose(a, b, atol=0.006)


def test_drawing_with_the_pen_up_is_refused():
    with pytest.raises(AssertionError):
        read_back("M5\nG1 X10.00 Y10.00 F2200\n")


def test_pen_names():
    assert [colour_name(c) for c in ("#111111", "#c8102e", "#1f4fb4", "#2f7480")] == ["black", "red", "blue", "teal"]
