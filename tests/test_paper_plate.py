"""Paper-safe plates: lines keep their distance, crossings survive, the covered ghost is hidden."""

import numpy as np

from eventHorizon.visualization.paper import clear_lines, isoradial_plate
from eventHorizon.visualization.plotter_export import export_render_data


def _length(strokes):
    return sum(np.hypot(*np.diff(s, axis=0).T).sum() for s in strokes)


def _circle(radius, n=400):
    t = np.linspace(0, 2 * np.pi, n, endpoint=False)
    return [(radius * np.cos(a), radius * np.sin(a)) for a in t]


def test_second_line_on_top_of_the_first_is_lifted():
    a = np.array([[40.0, 100.0], [240.0, 100.0]])
    b = np.array([[40.0, 100.3], [240.0, 100.3]])
    (_, _, first), (_, _, second) = clear_lines([("a", "#000", [a]), ("b", "#c00", [b])])
    assert _length(first) > 199 and second == []


def test_crossing_and_distant_lines_are_kept_whole():
    a = np.array([[40.0, 100.0], [240.0, 100.0]])
    crossing = np.array([[140.0, 40.0], [140.0, 170.0]])
    far = np.array([[40.0, 120.0], [240.0, 120.0]])
    (_, _, strokes), = clear_lines([("a", "#000", [a, crossing, far])])
    assert len(strokes) == 3 and _length(strokes) > 529


def test_strokes_are_clipped_to_the_margin():
    (_, _, strokes), = clear_lines([("a", "#000", [np.array([[-50.0, 100.0], [400.0, 100.0]])])])
    pts = np.vstack(strokes)
    assert pts[:, 0].min() >= 15.0 and pts[:, 0].max() <= 282.0


def test_isoradial_plate_hides_the_ghost_behind_the_disk():
    polylines = [_circle(10.0), _circle(30.0), _circle(20.0), _circle(5.0)]
    kinds = ["direct", "direct", "ghost", "ghost"]
    (_, _, direct), (_, _, ghost) = isoradial_plate(polylines, kinds)
    assert len(direct) == 2
    assert len(ghost) == 1                      # r = 20 lies between the direct curves: hidden; r = 5 shows
    centre = np.array([148.5, 105.0])
    assert np.hypot(*(np.vstack(ghost) - centre).T).max() < np.hypot(*(np.vstack(direct) - centre).T).min()


def test_export_writes_the_plate_beside_the_plain_files(tmp_path):
    data = {"polylines": [_circle(10.0), _circle(30.0), _circle(5.0)], "kinds": ["direct", "direct", "ghost"]}
    files = export_render_data("isoradials", data, str(tmp_path), ["svg", "gcode"])
    names = sorted(p.rsplit("/", 1)[-1] for p in files)
    assert names == ["isoradials.gcode", "isoradials.svg", "isoradials_paper.gcode", "isoradials_paper.svg"]
    svg = (tmp_path / "isoradials_paper.svg").read_text()
    assert "<rect" not in svg and svg.count("inkscape:groupmode") == 2
