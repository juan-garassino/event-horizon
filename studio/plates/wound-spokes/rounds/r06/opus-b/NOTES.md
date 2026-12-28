# Wound Spokes, r06 opus-b: TWO BLADES

## Concept
Two broad fans of straight spokes are painted on the gas, on opposite sides of the hole: one blue, one black, bare paper between them. Then we wait 95M. The hole winds the fans into two blades that chase each other in to the horizon.

- **Stroke:** one painted spoke (one starting azimuth), 28 in each fan, evenly spaced. Every one runs from the frame to the horizon.
- **Tone:** shear and lensing only. The blades darken where the orbit has squeezed the spokes together and open where it has not.
- **Blue / black:** which side of the hole the gas was painted on. Gas does not swap sides, so the colours never mix; count the bands inwards and you count the winding.
- **Bare paper:** the unpainted third of the disk, wound by the same law.
- **Eye:** bare paper. Only the ends of the strokes shape it.
- **View:** 57 degrees from the pole, very close (page 23M wide), camera rolled 30 degrees. The roll turns the picture and bends nothing.

**New idea:** the spokes gain width. The brief's thin arms become two solid shapes, and the paper between them a third. The interlocking black and blue halves were already in r05/opus-a, but there as parallel ruling with hairpin folds, edged in red.

## Owner notes, one by one
- **"getting in a really nice direction but we need more"** (r03/fable): the camera's wound whirl stays. More: 24.0 m of ink against 7.4 m, solid blades, and an eye 75 mm wide.
- **"is missing something but going in a good direction"** (r03/opus): its bare eye and flame hooks stay. My reading of what was missing is a shape to follow. Now the black blade can be followed from the bottom edge, up the right, over the top, down the left and into the hole.
- **"okish. maybe blue?"** (r02/fable): blue is one of the two fans, 9.4 m of ink, and closes over the top of the eye.
- **r04 thumbs down:** no rings (the bands are open spirals, and both start at the frame), no hoop across the body, no sheet sculpture, no post, no red.
- **"i think we are not breaking the wall of creativity":** two large shapes on a tilted axis, with a wound paper channel between them, in place of an even field of lines.
- **"full representations please and cut the lines with intention":** 0 ends in mid-air, checked by script (below). No hairpin folds out in the field; the only turns back are the hooks at the horizon.
- **Mass, depth, 3D, poster, no text:** darkest at the upper left and lower left of the black blade and where blue passes under the eye. The near side is squeezed and the far side lifts open over the hole. No lettering.
- **"dont go far from the science":** the brief's gas law, light bending and light delay; nothing is adjusted for looks.

**Different from the liked plates:** two filled blades instead of even lines, a rolled camera, twice r03/fable's closeness or more, two pens.

## r05 critiques
- Blotted or frayed eye (a), ruled ball (b): nothing is drawn in the eye. Strokes end at r = 2.10M, the largest radius the brief allows, so the tails overlap less.
- Target reading (a): no red edge and no folds; the two blades enter the eye from opposite sides, with paper gaps between their tips.
- Quiet zone (a): the right edge and upper right corner are bare paper.
- Coil heavier than the corners (b): yes. The heaviest ink is round the hole and the corners are light.
- Angular hairpins (b): none left; the hooks look smooth in the render.

## Cut policy
Frame or horizon, nothing else. No masks, no spacing trick, 0 mm lifted. `drafts/ends.py` on the final SVG: black 28 strokes, 28 ends on the frame and 28 at the horizon; blue 48 strokes, 68 on the frame and 28 at the horizon. Blue spokes that swing off the left edge and come back add 20 extra pieces.

## Checks
- `drafts/forward.py`: 32 gas elements carried forward by their equations of motion land on their drawn blue strokes; worst miss 0.0004 mm. This uses the same delay table as the drawing, so it tests the gas law and the plotting, not the delay itself.
- Turns wound, before light delay: 1.38 at 2.1M, 0.85 at 6M, 0.36 at 12M, 0.06 at 40M.

## Gate
PASS. 2 pens, 76 strokes, 24.0 m ink, 7.5 m travel, crowded 2.2% (limit 3), hotspot 53 mm (limit 55) at (92.5, 157.5).

## Drafts
`v1.png`: 26 spokes a side, 60 degrees. `v2.png`: 28 a side, 57 degrees; scraps of 0.7 and 3 mm in the left corners. Final: same drawing, window slid about 3 mm by `drafts/corner_scan.py`. Many settings were compared on contact sheets first (`drafts/sheet.py`), including 3 to 7 rays.

## Honest weak points
- The page is so close that the straight outer part of the fans is off the sheet. The strokes only begin to straighten at the lower right, so "these were straight spokes" is less obvious than in r03/fable.
- Two interlocking spirals can recall a yin-yang or a galaxy.
- The quiet zone is a strip and a corner, not a full third of the page.
- Short pieces remain where blue crosses the left corners: 6, 9 and 11 mm.
- The hotspot is near its limit; the lower left of the black blade will plot very dark.
- The hook tails are close together at the lower right of the eye and may touch in ink.
- Departures from the brief: 56 spokes in two groups instead of 14 to 16 even ones, blue instead of one red spoke, page 23M instead of 44 to 60M, 57 degrees instead of 60, a rolled camera, and r03/opus's smooth join of the gas law at 6M.

## Self-score
Hierarchy 9, grid 8, tension 8.5, negative space 8, craft 8.5, legibility 8.5, depth 8.5, completeness 9, mass and surprise 8.5 (average 8.5). Science: truth 9, encoding 9, insight 8.
