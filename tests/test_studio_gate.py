"""The studio's fabrication gate flags lines that run side by side too closely, and allows crossings."""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "studio" / "kit"))

import gate  # noqa: E402


def _svg(tmp_path, strokes):
    body = "".join('<polyline points="' + " ".join(f"{x:.2f},{y:.2f}" for x, y in q) + '"/>' for q in strokes)
    path = tmp_path / "plate.svg"
    path.write_text(f'<svg><g inkscape:groupmode="layer" inkscape:label="1 ink" fill="none" stroke="#111111">{body}</g></svg>')
    return path


def _line(y, x0=40.0, x1=240.0):
    return np.array([[x0, y], [x1, y]])


def test_parallel_lines_too_close_fail(tmp_path):
    result = gate.gate(_svg(tmp_path, [_line(100.0), _line(100.3)]))
    assert result["crowded_share"] > 0.9
    assert result["verdict"].startswith("FAIL")


def test_well_spaced_lines_and_crossings_pass(tmp_path):
    crossing = np.array([[60.0, 40.0], [220.0, 170.0]])
    result = gate.gate(_svg(tmp_path, [_line(y) for y in (60.0, 80.0, 100.0, 120.0)] + [crossing]))
    assert result["crowded_share"] == 0.0
    assert result["strokes"] == 5 and result["pens"] == 1 and result["on_page"]
    assert result["verdict"] == "PASS"


def test_ink_off_the_page_fails(tmp_path):
    result = gate.gate(_svg(tmp_path, [_line(100.0, x0=5.0)]))
    assert not result["on_page"]
    assert "on_page" in result["verdict"]
