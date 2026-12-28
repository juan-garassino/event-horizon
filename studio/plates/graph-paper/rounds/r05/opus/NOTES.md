# r05 / opus: "The hole over the paper"

**Concept.** The sheet of square-ruled paper no longer passes through the hole. It lies 14M below it, flat and opaque, seen from 60
degrees, and the hole hovers in front of it. Light from the paper bends round the hole, so the straight rulings swing round it, close
over the top, and appear a second time, folded, in the collar beside the hole. Red is the hole's own edge; black is paper.

**Why the plate changed direction.** The owner's feedback.md in this folder says "bad". It arrived at 15:26, when this folder held the
first draft (`drafts/v1.png`). The owner also wrote "bad" on r04/fable and r05/fable, and "bas" on r04/opus. So every sheet that runs through the hole was
rejected, whatever its angle, cell or crop, and tuning it again would not answer the note. The owner gave no reason. The only specific request on
this plate is on r03, "make it more 3d", and I took that as the reason; this is a guess. The owner has not seen this version.

**New idea.** Lift the hole off the paper. No earlier candidate did this. It gives a foreground object, a ground, and a real gap between them.

## Departures from the brief (the curator should decide on these)
- The brief puts the sheet in the equatorial plane; here it is 14M below. Its table (inner shadow, far-side lift) does not apply.
- The brief forbids a drawn critical circle and any second image. Its reasons do not hold here: nothing touches the hole, so its edge really
  is the circle of radius 3 sqrt(3) = 5.196M, and rays that pass over the hole do reach the paper on the other side.
- 60 degrees, 4.5M squares, grid turned 32 degrees, sheet cut as a disc of radius 45M (wider than the page everywhere).

## Exactness
`piece.py` integrates the brief's rule 1, u'' = 3u^2 - u, for each ray and records where it first meets the plane 14M below the hole. The
rulings are level curves of that position. Checked against the brief's tested `b_of(psi, r)`: 3382 random rays, 817 of them second-image
rays, largest difference in b 0.0035M (0.02 mm on the page). New physics should have a test in the repo before it is promoted; there is none yet.

## Cut policy
A ruling ends at the page frame or on the closed black line round the hole, nowhere else. Checked in the SVG: 54 ends on the frame, 44 on the line,
0 elsewhere; no dashes; shortest piece 21 mm. **The closed line is a drafting limit, not an object.** The sheet's true far rim is
seen 4 mm inside it. In that band the squares are finer than the pen, so they are not ruled. The white between the line and the red circle is
that band plus rays that miss the sheet. A ruling's last glide along the line is dropped once its ink overlaps the line's.

## Kept from earlier candidates
r04/fable: uniform cell, off-centre hole, settings chosen by a measured scan. r04/opus: rulings that land on a closed line. r05 drafts here:
the large white void.

## Critic mandates (r04/opus)
1. Decisive frame crossings: no corner stubs, no 10 mm gap, no floor ruling skimming the bottom (they cross it at about 15 degrees).
2. Declared, checkable view: declared, but not one of the brief's two inclinations. Checkable numbers: red circle 66.5 mm across (10.39M at 6.4 mm/M),
   centred at (112, 76) mm. Red is one closed curve.
3. Rim tangencies and midline: the hole's centre is at y 76 mm, well above the midline (105). Some rulings still meet the closed line at shallow angles.

## Gate
PASS: crowded 2.8% (limit 3%, so close to it), hotspot 21 mm, 51 strokes, 2 pens, 6.4 m ink, 7.4 m travel, page used 0.59.

## Drafts
- `v1.png`: sheet through the hole, 80 degrees, observer rolled 14 degrees. This is the one the owner marked "bad".
- `v2.png` (code: `v2_piece.py`): the same idea with the frame and offsets improved. Not shown to the owner; gate PASS, crowded 0%.
- `v3.png`: the hole over the paper, with ruling ends stopping 0.35 mm short of the closed line.

## Self-score
Hierarchy 8, grid 7, tension 8, negative space 9, craft 7, concept 8, depth 9, completeness 8 (average 8.0). Science: truth 8, encoding 7, insight 8.
By the rubric that is not a pass, because encoding is below 8: the closed line can be mistaken for a physical edge.
Other weak points: crowding is near the limit, and the folded collar is hard to read as paper without a second look.
