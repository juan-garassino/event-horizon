# Lensed graph paper, r05, line fable: "the hood with a well in it"

## Concept
An infinite, flat, opaque sheet lies in the equatorial plane of a Schwarzschild hole and is seen from 80 degrees.
It is ruled in squares of one Schwarzschild radius (2M), with the hole in the middle of a cell (rulings at +-1, +-3,
+-5 ... M), turned 12 degrees. Every point is placed by `Sheet(80).image` (rule 3 of the brief) and by nothing else.
The front floor is a dense, perfectly regular field (2.6 mm between rulings). Behind the hole the same rulings stand
up and open into wide arches. Four rulings (two per family, at +-1M) run into the hole: they are red and end exactly
on the red rim, the image of r = 2, which is the real inner edge of the paper. The hole is the paper left white, and
it is now the largest white shape on the page by a wide margin.

Settings: i = 80, 7.5 mm per M, hole at page (106, 120) mm, cell 2M, offset 1M, turn 12 degrees, camera roll -2.11
degrees (see "New idea"). Two pens.

## Cut policy
A line ends in two places only: the page frame, or the horizon rim. Rulings are followed to +-1500M and kept 1M past
the window so `finish` clips them on the frame. For the four infalling rulings the inner end is the exact sheet point
with r = 2, not the last sample. No masking, no occlusion (one opaque sheet), no automatic lifting (no layer has a
spacing value), no ghost. Checked on the v2 render.svg (same code, hole 19 mm higher): 85 black strokes with 170 ends, all within 0.3 mm of
the frame; 8 red half-rulings with 8 ends on the frame and 8 ends within 0.3 mm of the rim; the rim is one closed
stroke. In the final placement the shortest stroke is about 9 mm (a corner crop at the top left).

## Kept, and from where
- r04/fable: 80 degrees, the 12 degree turn, exact mapping, serpentine pen order, placing the frame by measurement,
  the praised regular floor against the lifted hood, and clean strokes.
- r04/opus: the drawn rim as the edge of the paper, rulings that end on it, and red meaning "this ruling falls in".
  The critics praised its white egg as the one thing that dominated at 3 m. I did not keep its 60 degree view, its
  twelve red rulings (two wide bands) or its edge-to-edge even tone.
- Brief: Direction A's view and placement logic, Direction B's rim cut. This plate is A and B fused.

## New idea: camera roll, so the frame is parallel to the floor
With a 12 degree turn the near-horizontal family of the floor crosses the page at 2.11 degrees
(atan(tan 12 x cos 80)). Both r04 candidates were marked down for what that does at the bottom frame: scraps,
slivers and a sawtooth, and no hole position can remove it. Here the whole image is rotated by -2.11 degrees about
the line of sight, which is a roll of the camera and moves no line relative to any other. The floor family is then
exactly parallel to the bottom and top frame: it meets the left and right frame at 90 degrees and never touches the
bottom frame. The diagonal family still gives the floor its recession. Measured result: ink running within 1.2 mm of
the frame (away from line ends) fell from several tens of mm to under 4 mm, and the crowded share went from 0.7%
(first draft, no roll) to 0.0%. The hole's flat base is tilted 2.1 degrees on the page as a consequence, which adds
to the asymmetry. To check the brief's numbers on the print, measure along axes turned by 2.1 degrees.

Second, smaller novelty: the cell is one Schwarzschild radius, so the grid is its own scale bar. The rulings at +-1M
are the only ones that fall in; the first that survive (+-3M) are tangent to the photon sphere in the sheet.

## Critic mandates (r04/fable)
1. Enlarge the event to about 7.5 mm/M: done. The inner shadow is 58 mm wide and 35 mm tall, at about x 77-135 mm,
   y 87-123 mm, left of centre. Eleven complete black arches pass over it before the top frame crops the next.
2. Tighten the cell uniformly so the void is the one large white shape: done, and taken further than asked. 4.5M was
   the limit only while no ruling was allowed to fall in. Letting rulings end on the rim (a legal cut in the studio
   rules and in the brief's Direction B) allows a uniform 2M cell. The hood cells next to the void are now much
   smaller than it. Nothing is thinned or densified locally; the cell is 2M everywhere.
3. (a) Heavier red nib: not done, argued. The studio fixes the pen at 0.3 mm, and a doubled red line would be a
   near-coincident run that the gate counts as crowding. Instead the red figure is made to carry by shape: a closed
   red rim (the only closed curve on the page) with four red rulings ending on it, set against a white void inside a
   dark floor. (b) Re-phase so the frame is clean: done by the camera roll plus a scan of hole positions
   (96-120 mm by 98-132 mm). No ruling crosses the bottom frame at a shallow angle, so the 28 mm scrap and the
   paired shallow ends cannot occur.

From the r04/opus critique: a declared, checkable view (80 degrees, brief's table values reproduced below); red
reduced to the rim plus four rulings; the hole is off the horizontal midline and left of centre. One thing remains
from its third mandate: the front red ruling (1M in front of the hole) meets the rim's flat base at a shallow angle,
because at 80 degrees everything near the base is foreshortened. The gate measures no crowded run there.

## Owner's feedback
- `feedback.md` in this folder says only "bad". It was written at 15:26, when the folder held the first draft
  (drafts/v1.png: no roll, hole at (115, 100), part-lines along the bottom frame, floor filling more than half the
  page). The note gives no reason, so I cannot be sure what it objects to. I answered with the two changes I could
  justify: v2 removed the ragged bottom edge (camera roll), and v3, the final, moved the hole 19 mm down so the
  lifted hood takes the upper 60% of the page and the flat floor the lower 40%, which makes the sheet stand up more
  and reduces the even striped field. If the objection is to the idea itself (rulings ending on the rim, or the fine
  2M cell), this candidate does not answer it and the owner should say so.
- "Some are cut ... respect too much the boundaries of the disk ... cut the lines with intention": the sheet has no
  inner or outer radius. Every ruling runs to the frame. The only ends inside the page are the eight on the horizon,
  each touching the drawn rim. No dashes, no stubs, no masking.
- r03 note, "make it more 3d": the floor is now dense and flat and the hood is open and lifted, so the two halves
  differ strongly in tone; the diagonal family recedes; the rim with rulings running into it reads as an edge the
  paper falls over. I did not add any object that is not the sheet.
- Paper safety: crowded 0.0%, worst 5 mm cell holds 17 mm of ink.

## Gate (stats.json)
PASS. Crowded 0.0% (0 mm; limit 3%); hotspot 18 mm at (87.5, 122.5) (limit 45); 90 strokes (limit 400); 2 pens;
ink 16.5 m; travel 2.3 m; page used 0.97; on page.

## Truth checks run
`Sheet(80).image`: (0, 20) -> y 11.89; (0, 100) -> y 31.15; (0, -20) -> y -3.47; (6, 0) -> x 6.93. Rim x -3.88 to
3.88, y -0.35 to 4.34 (before the roll). All match the brief's table.

## Drafts
- drafts/v1.png: 7.5 mm/M, cell 2M, hole (115, 100), no roll. Four floor rulings cross the bottom frame at 2 degrees
  and leave part-lines; a stub at top left; crowded 0.7%.
- drafts/v2.png: roll added, hole moved to (103, 101). Clean frame, crowded 0.0%, but the floor still fills 55% of the page.
- drafts/v3.png: hole moved down to (106, 120). Identical to the final render.

## Departures from the brief, stated
- Direction A said no ruling falls in and a 5M cell; Direction B said 30 degrees. This is A's view with B's cut.
- The image is rolled 2.11 degrees on the page.
- The hole is at (106, 120) mm, not (112, 92).

## Honest self-score
Art: hierarchy 8 (white red-rimmed dome at 3 m, hood arches and red rulings at 1 m, floor weave at 30 cm);
grid and alignment 9 (floor parallel to the frame, margins exact); tension and asymmetry 8; negative space 8 (the
void and the open hood against the dense floor); craft for pen 9; concept legibility 8; depth 8;
completeness and cuts 8 (corner crops of 10 to 22 mm remain at the top corners; they are frame cuts, not stubs, but
a critic may name them). Average about 8.3. Science: truth 9, encoding fidelity 9, insight legibility 8.

Weak points a critic may name: the void's centre (y about 105 mm) lies on the page's horizontal midline, although
the hole is left of centre and its base is below the middle; the floor is an even dark field; the red rulings
are still 0.3 mm; the front red ruling merges into the rim's base at a shallow angle; top-left corner crops.
