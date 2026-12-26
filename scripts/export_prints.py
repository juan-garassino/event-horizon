"""Collect the final catalogue into one print folder: SVG, preview and one G-code file per pen for each drawing.

    python scripts/export_prints.py OUT_DIR                  # everything ticked in studio/final.json
    python scripts/export_prints.py OUT_DIR --also KEY ...   # plus these, e.g. plates/arcs-orbits/rounds/r12/opus

Copies only: the studio folders stay as they are. Every G-code file is read back and compared with its SVG.
"""

from __future__ import annotations

import argparse
import json
import re
import shutil
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO / "studio" / "kit"), str(REPO / "scripts")]
import gate  # noqa: E402
from studio_render import FEED, PEN_DOWN, PEN_UP  # noqa: E402

Image.MAX_IMAGE_PIXELS = None
MARGIN = 15.0


def colour_name(hexa: str) -> str:
    import colorsys

    r, g, b = (int(hexa[i:i + 2], 16) / 255 for i in (1, 3, 5))
    h, light, s = colorsys.rgb_to_hls(r, g, b)
    if light < 0.2 or s < 0.12:
        return "black" if light < 0.35 else "grey"
    h *= 360
    for top, name in ((14, "red"), (30, "rust"), (48, "ochre"), (70, "yellow"), (165, "green"), (195, "teal"), (212, "light-blue"), (255, "blue"), (320, "violet"), (361, "red")):
        if h < top:
            return name
    return "pen"


def gcode(strokes) -> str:
    out = ["G21", "G90", PEN_UP]
    for q in strokes:
        out += [f"G0 X{q[0][0]:.2f} Y{gate.H - q[0][1]:.2f}", PEN_DOWN]
        out += [f"G1 X{x:.2f} Y{gate.H - y:.2f} F{FEED}" for x, y in q[1:]] + [PEN_UP]
    return "\n".join(out + ["G0 X0 Y0"]) + "\n"


def read_back(text: str) -> list[np.ndarray]:
    """Strokes drawn by a G-code file; fails if the pen is ever down on a travel or up on a drawing move."""
    down, at, cur, out = False, None, [], []
    for line in text.splitlines():
        if line == PEN_DOWN:
            down, cur = True, [at]
        elif line == PEN_UP:
            if down:
                out.append(np.array(cur))
            down = False
        elif m := re.match(r"G([01]) X([-\d.]+) Y([-\d.]+)", line):
            assert (m[1] == "1") == down, line
            at = (float(m[2]), gate.H - float(m[3]))
            if down:
                cur.append(at)
    return out


def export(key: str, out: Path) -> dict:
    src = REPO / "studio" / key
    _, slug, _, rnd, line = key.split("/")
    name = f"{slug}-{rnd}" + (f"-{line[5:]}" if line.startswith("opus-") else "")
    d = out / name
    d.mkdir(parents=True, exist_ok=True)
    pens: dict[str, list] = {}
    for _, colour, strokes in gate.read(src / "render.svg"):
        pens.setdefault(colour, []).extend(q for q in strokes if len(q) > 1)
    shutil.copyfile(src / "render.svg", d / f"{name}.svg")
    im = Image.open(src / "render.png").convert("RGB")
    im.thumbnail((1600, 1600), Image.LANCZOS)
    im.quantize(128).save(d / f"{name}.png", optimize=True)
    files = []
    for i, (colour, strokes) in enumerate(((c, s) for c, s in pens.items() if s), 1):
        text = gcode(strokes)
        back = read_back(text)
        assert len(back) == len(strokes) and all(len(a) == len(b) and np.abs(a - b).max() < 0.006 for a, b in zip(back, strokes)), name
        p = np.vstack(strokes)
        assert p.min() >= MARGIN - 0.05 and p[:, 0].max() <= gate.W - MARGIN + 0.05 and p[:, 1].max() <= gate.H - MARGIN + 0.05, name
        f = f"{name}-pen{i}-{colour_name(colour)}.gcode"
        (d / f).write_text(text)
        files.append((colour_name(colour), colour))
    st = json.loads((src / "stats.json").read_text())
    return {"name": name, "key": key, "pens": files, "strokes": st["strokes"], "ink_m": st["ink_m"], "hotspot": st["hotspot_mm"], "crowded": st["crowded_share"], "png": d / f"{name}.png"}


def sheet(rows: list[dict], path: Path) -> None:
    w, h, n = 560, 396, 5
    im = Image.new("RGB", (w * n, (h + 30) * -(-len(rows) // n)), "white")
    d = ImageDraw.Draw(im)
    for i, r in enumerate(rows):
        x, y = i % n * w, i // n * (h + 30)
        im.paste(Image.open(r["png"]).convert("RGB").resize((w, h), Image.LANCZOS), (x, y + 30))
        d.text((x + 10, y + 6), r["name"], fill="black", font_size=18)
    im.quantize(256).save(path, optimize=True)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("out", type=Path)
    ap.add_argument("--also", nargs="*", default=[])
    a = ap.parse_args()
    keys = json.loads((REPO / "studio" / "final.json").read_text())["final"]
    keys_all = sorted({*keys, *a.also})
    with ProcessPoolExecutor(4) as pool:
        rows = list(pool.map(export, keys_all, [a.out] * len(keys_all)))
    stale = sorted({d.name for d in a.out.iterdir() if d.is_dir()} - {r["name"] for r in rows})
    if stale:
        print("in the folder but no longer in the catalogue (not deleted):", ", ".join(stale))
    sheet(rows, a.out / "catalogue.png")
    new = set(a.also) - set(keys)
    text = ["# Event Horizon: final prints", "", f"{len(rows)} drawings, A4 landscape (297 x 210 mm), 15 mm margin, 0.3 mm pen.",
            "Made by `scripts/export_prints.py` in the event-horizon repo; do not edit here.", "",
            "- `NAME.svg`: the master, in mm, one named layer per pen group. Plot at 100 %, no fit-to-page, no simplify.",
            "- `NAME-penN-COLOUR.gcode`: one file per pen, plotted in order. Origin at the bottom-left corner of the sheet; "
            "pen down `M3 S1000`, pen up `M5`, feed 2200. Keep the paper in place between pens.",
            "- `NAME.png`: preview. `catalogue.png`: all of them.", "",
            "Not plotted yet: run one short drawing with the pen lifted first.", "",
            "| Print | Pens | Strokes | Ink (m) | Note |", "|---|---|---|---|---|"]
    text += [f"| {r['name']} | {', '.join(f'{n} `{c}`' for n, c in r['pens'])} | {r['strokes']} | {r['ink_m']} | {'new, not ticked yet' if r['key'] in new else ''} |" for r in rows]
    (a.out / "README.md").write_text("\n".join(text) + "\n")
    print(f"{len(rows)} drawings, {sum(len(r['pens']) for r in rows)} G-code files checked against their SVG -> {a.out}")
    print("over the paper limits:", [r["name"] for r in rows if r["hotspot"] > 55 or r["crowded"] > 0.03] or "none")
    return 0


if __name__ == "__main__":
    sys.exit(main())
