# Lensed graph paper, r04, line fable (Direction A, "the hood")

## Concept
An infinite, flat, opaque sheet of 5M square ruling lies in the equatorial plane of a Schwarzschild hole and is seen
from 80 degrees. Every point of every ruling is placed by `Sheet(80).image` (rule 3 of the brief) and by nothing else.
In front of the hole the sheet is a plain, evenly ruled floor; behind the hole the same rulings stand up and arch over
it. The hole sits in the middle of one cell, so the nearest rulings pass at r = 2.5M and wrap the black region without
falling in. Those four rulings are red: a "#" whose centre is domed. The hole itself is only the paper left white.

## Cut policy
A line ends at the page frame and nowhere else. There is no rim cut in Direction A, no occlusion (one opaque sheet),
no masking, no automatic pen lifting (no layer has a spacing value). Each ruling is followed to +-1500M and kept 1M
beyond the window so `finish` clips it exactly on the frame. Checked on render.svg: 47 strokes, 94 ends, all 94 within
0.3 mm of the frame; the shortest stroke is 20 mm (a corner crop at the top left).

## Kept, and from where
- From the brief's prototype A: i = 80, 6 mm per M, cell 5M, half-cell offset, turn 12 degrees, two pens.
- From r01 to r03 (curator): only the subject. Their mapping (sheet azimuth used as alpha), the 6M inner edge, the
  50M / 160M rim and the red ghost are all forbidden by the brief and are not here. There is no r04 candidate before
  this one, so there are no critic mandates on a true image yet.

## New idea: the frame is placed by measurement
The prototype left one stub at the lower right and an arch lying tangent to the top frame. I scanned the hole
position (104 to 123 mm by 88 to 100 mm) and scored each for the shortest on-page piece and for ink running within
1.5 mm of the frame away from a line's ends. The hole moved from (112, 92) to (122, 96) mm: the shortest piece went
from about 1 mm to 20 mm, the top arch now clears the frame by about 4 mm as a whole arch, and the next one is cropped
decisively. About 54 mm of ink still runs close to the bottom and top frame: two floor rulings cross the bottom edge
at 2 degrees, which no placement can avoid (the edge rises 9.8 mm against a 5.2 mm ruling spacing). Second, smaller
change: the rulings are drawn in serpentine order, so pen-up travel fell from 10.0 m to 2.1 m with the same ink.

A note for later rounds: 5M is close to the finest uniform cell that works here. With the hole centred in a cell the
nearest rulings sit at half a cell, and that must stay above 2M, so the cell must exceed 4M. A denser floor would
need a different scale, not a finer grid.

## Answers to earlier feedback
- Owner (r01/r02, "some are cut ... respect too much the boundaries of the disk ... cut the lines with intention"):
  the sheet has no inner or outer edge; all 47 strokes run frame to frame; there are no dashes or stubs.
- r01 critic (straight chord through the shadow, dashes, radial comb, stray red ticks): none of these exist; no ghost
  is drawn at all, because the opaque sheet hides it.
- r03 gate fail (crowded 5.6%): crowded is now 0.2%.

## Gate (stats.json)
PASS. Crowded 0.2% (18 mm, limit 3%); hotspot 12 mm at (52.5, 62.5) (limit 45); 47 strokes (limit 400); 2 pens;
ink 9.2 m; travel 2.1 m; page used 0.84; on page.

## Truth checks run
`Sheet(80).image`: (0, 20) -> y 11.89; (0, 100) -> y 31.15; (0, -20) -> y -3.47; (6, 0) -> x 6.93. Horizon rim
x -3.88 to 3.88, y -0.35 to 4.34. All match the brief's table. The rim is not drawn; the inner red ruling (r >= 2.5M)
arches just outside it.

## Drafts
- drafts/v1.png: prototype placement, hole at (112, 92): stub at lower right, arch tangent to the top frame.
- drafts/v2.png: hole at (122, 96). Same picture as the final render; the final only changes pen order.
Only two revisions were needed; the third was not used.

## Honest self-score
Art: hierarchy 8 (red domed "#" at 3 m, hood arches at 1 m, floor at 30 cm); grid and alignment 8; tension and
asymmetry 8 (hole left of centre, grid turned); negative space 7 (the hood is open, but the floor is airy too, so the
quiet zone is less distinct than it could be); craft for pen 9; concept legibility 8; depth 7 (no occlusion exists
here, and the far side is magnified, so density does not fall with distance in the usual way); completeness 9.
Average 8.0. Science: truth 9, encoding fidelity 9, insight legibility 8.

Weak points a critic may name: the hole is not outlined, so its exact shape is inferred from the red dome; the floor
is sparse at 5.2 mm spacing; the hole is a little nearer the page centre than the brief's placement (122 against 112 mm).
