# r04 / opus: "The well"

**Concept.** A flat square-ruled sheet seen from 60 degrees above, close to the hole. The pen colour answers one
question about each ruling: does it reach the horizon? Black rulings miss it (distance from the hole more than 2M) and run
unbroken from frame to frame. Red rulings cross r = 2: they come in from the frame and end on the red rim, the image of
the ring where the sheet meets the horizon. Two red bands, each of six rulings, meet at the white well.

**Settings.** i = 60, 11.5 mm per M, hole at page (194, 130) mm, cell 0.625M with half-cell offset, grid turned 15 degrees.
Exact map from `data/physics.py` (`Sheet(60).image`); no kit tables, so neither the alpha error nor the ellipse fallback.

**Departure from the brief.** Direction B says 30 degrees, 1M cells, only the rim red. I prototyped 30, 45, 50, 55 and 60. At 30 the
field is almost even and the hole looks like a disc laid on squared paper. At 60 the far side visibly lifts and opens while the
near floor stays regular, and the well still reads as a well. It stays Direction B: seen from above, rulings fall in.
Because of this the brief's 30-degree table does not apply. Values for 60 degrees, from the same module:
- inner shadow x -3.34 to 3.34 M, y -1.04 to 4.07 M (on the page 76.8 x 58.7 mm, measured in render.svg);
- 20M behind the hole: flat y 10.00, true 15.23 M; 20M in front: flat -10.00, true -10.04 M; beside, X = 6: true x 6.93 M.

**Cut policy.** Two kinds of end only: the frame, or the rim. Checked in render.svg: all 81 black strokes end on the frame at
both ends; the 24 red strokes have one end on the frame and one on the rim (within 0.13 mm; the r = 2 end point is
computed, not sampled). No lifting, masking or dashes. Page position and turn were searched so no ruling is a stub in a corner
(shortest 10.8 mm) and none skims along the frame.

**Kept from earlier rounds.** From r03: rulings run to the frame, uniform cell, no automatic lifting. Dropped: the 6M inner edge,
the ghost, the centred symmetric page, the 80-degree view.

**New idea.** Red marks fate, not just the rim, so the colour is a fact about each line and gives the page its large structure.

**Mandates (r01 critique).** Chord through the shadow: gone, nothing enters the well. Dashes: none. Comb under the shadow: gone,
crowded share 0.
**Owner's feedback (r02 feedback.md).** "Cut" lines and respect for the disk's boundary: there is no disk boundary; the sheet runs past the
page, and the only cuts inside the page are at the horizon.

**Gate.** PASS: crowded 0.0%, hotspot 17 mm at (167.5, 137.5), 106 strokes, 16.2 m ink, 2 pens, page used 0.94.

**Drafts.** `drafts/v1.png`: 13 mm per M, turn 14, hole (190, 128). One ruling skimmed the right frame as a 14.5 mm stub and the well
crowded the field; the final is a little wider.

**Self-score.** Hierarchy 8, grid 8, tension 8, negative space 8, craft 9, concept 8, depth 8, completeness 9 (average 8.25).
Science: truth 9, encoding 9, insight 8.
Weak points: tone is mid-grey over most of the field, so the pull comes from curvature and red more than from darkness; the outer red
rulings meet the rim at shallow angles, leaving small slivers at its left and upper right; the lifted far side can be misread as a
rubber sheet, since that reading is common.
