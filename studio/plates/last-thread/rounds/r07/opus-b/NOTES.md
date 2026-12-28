# THREAD, round 7, line opus-b: "Spun", finished again

Anchor: r06/opus-b. Positions are page mm from the top left (A4, 297 x 210).

## Kept from the anchor
The idea (space inside the hole as a six-pleat star of true girth, twisted shut toward r = 0), the view nearly down the axis, the fans
upper left, the curl lower centre, the red pleat sweeping in from the right, the thread leaving by the left frame, black plus one red,
the full sheet cropped on four sides, and the mass (63.8 m of ink, the same as r06).

## Changed
1. **The thread** is one line for its last 95 mm of page width (r06: 42 mm). Counted in render.svg by `check.py`: 9 lines at x 169,
   7 at 164, 6 at 162, 5 at 148, 4 at 146, 3 at 133, 2 at 111, one red line from x 110 to the frame at (15, 138).
2. **The way into it.** Its outline is two unbroken limbs. Rays give way one after the other and each lands on its neighbour.
3. **One language to the end.** Broad faces are drawn across, folds along, everywhere. r06 switched direction near the knot.
4. **The figure is a little larger and turned.** Scale 180 mm per M (168), pattern turned by 16 degrees, tilt 39 (37), T 0.0353 M (0.0574).
   The turn hides the nested-arc lens behind the thread by true occlusion. T is a free choice: which hoop is followed.

## What is inside the hole, and why it is true
The whole sheet is inside the horizon, so there is no disc, rim or blank. Drawn: the girth 2 pi r of space at each moment, its true
distance along the axis T sqrt(2/r - 1), and the angle light has turned (phi = eta, 180 degrees in all). `check.py` compares the drawn
geometry with `data/physics.py` and passes: girth, r and turn agree to rounding. At the left frame r = 0.0008 M, a length is stretched
50 times, light has turned 177.7 degrees, 0.00001 M of time is left, and the whole body would be 0.27 mm wide: one pen line.

## Owner notes
- "the THREAD itself ... must visibly thin and lengthen, form after form, into one line that leaves the sheet": fans, folds, a strand of
  9 lines, then 5, 3, 1, from (175, 95) to (15, 138).
- "not as a node or a bundle": where the pleats meet, at (165 to 180, 92 to 100), each crease passes in front of or behind the next.
  Nothing piles up: the densest cell there is under the hotspot limit.
- "the red mark gets only half way round": the red ends as the last line at 177.7 degrees of the 180 light can turn. Only the
  second half of that turn is on the sheet (see limits).
- "even grey backdrop hatch": lower left, every line runs across a pleat at one moment, and the tiles fan toward the knot.
- "meander squiggles", "stripes filled with nested loops": none. Dark stripes are drawn in pairs with square corners on the crease.
- "seams where two hatch families collide without an edge": families meet only at a drawn crease, limb or fold.
- "burred or hooked line endings": every stroke end in render.svg was tested. All lie on ink or on the frame, except the 315 hatch
  ends that stop at the clear paper beside the thread, on purpose. None floats.
- "full representations please and cut the lines with intention": see cut policy.
- Mass, depth, 3D, poster, almost no text: dark folds in front of tiled faces, true occlusion, no text.
- "dont go far from the science": every line is a moment, a light ray or the limb of a fold.
- Fill the sheet, less white, no cylinders: all four margins are inked, pale tiles went from 1.4 to 1.25 mm, no hoop or circle.

## Critic mandates (r06/opus-b)
1. "Replace the widening white slot with a constant gap of about 1 mm each side ... Let each black strand run into the red line and end
   touching it ... Finish the last merge by about x = 110": done. The gap is 1.4 mm each side from about x 143 to the frame; it opens
   from nothing between x 175 and 143. The crease at (91, 117) and the hatch arrive at it. The black strands end on the red at
   (133, 108), (111, 113) and (110, 114). 1.4 mm rather than 1, so that a single line keeps its white against dark hatch.
2. "Remove the ladder ... Carry the cross lines on ... to about x = 175 ... Draw both edges of the red pleat as red lines from the frame to
   the knot, and let those two edges fuse into the thread": done. Cross lines run to x 172, both edges are red from the right and bottom
   frame, and they fuse at (160, 101).
3. "Delete the nested-arc lens ... Close the stubs at (174, 89) and the wedge ... take the dense stripes right to the crease with square
   ends ... end dropped fold lines against a neighbour or the crease": done. The lens is hidden, stubs and wedge are gone, stripes end square on
   the crease, dropped rays land on a neighbour over about 5 mm.
- "dark/light pitch jump has no legible meaning": the tiles are equal steps (1/14) of light time. The last three steps are all dark. This
  is true but still not legible without being told.

From r06/opus-a I took the single last line in its own clear white, the regular order of merges and the unbroken silhouettes.
Where critics and owner differ: the aim of 15 to 40 m of ink gives way to the owner's wish for mass.

## Pens
- Black: space. Across a pleat, one moment; along a pleat, the way light goes round.
- Red: one light, which left the horizon between two neighbouring creases. Across: where it stands at one moment. Edges: its first and
  last ray, which become the last line.

## Cut policy
A line ends at the frame, on a drawn crease or limb (which is also where a fold hides it), or at the clear paper beside the thread. Rays in
the folds may also end on a neighbour. No line stops in the open. Red and black stay 0.47 mm apart except where black lands on the red.
Drawing conventions, not data: the clear paper; the red edges eased together over 13 mm from where they are 1.25 mm apart; the limbs
drawn in to the red line over the last 13 mm, where the body is about two pens wide.

## Gate
PASS, exit 0 (rendered at 300 dpi): 2 pens, 1165 strokes, 63.8 m of ink (above the 15 to 40 m aim), travel 3.6 m, crowded 2.8 %
(limit 3), hotspot 54 mm (limit 55, near (182, 78)), page used 1.0. Both of these are close to the limit.

## Drafts
- v1 (png, py): first full render, 230 dpi. It had a burr of three short rays at (146, 62) and doubled ends in the last merges.
- v2 (png, py): burrs healed, rays give way in one direction. The final has the same picture; only two debug prints were removed.
- crop_*.png: full-size crops of the final (knot, thread and left frame, busiest fold and red, right frame, last merges).

## Honest limits
- Red comes onto the sheet when light has already turned 95 degrees. The first half of its turn is off the page, so "only half way
  round" is felt as a sweep that ends, not measured.
- The merges in the folds read as fine Y tips at full size. They are regular, but a strict eye may still see grain.
- With a 0.3 mm pen the crowded share leaves little margin. A softer pen would close the folds at (170 to 190, 95 to 105).
- The number and depth of the pleats are a choice, not data. The body joins many moments; it is not space at one moment.
- Lines in dark tiles are 0.62 to about 1 mm apart, in pale ones 1.25 to about 1.8, so the contrast between tiles is milder than in r06.

## Self-score
Hierarchy 9, grid 8, tension 9, negative space 9, craft 9, concept 8.5, depth 9.5, cuts 9, mass and surprise 9: average 8.9.
Science: truth 8.5, encoding 9, insight 7.5.
