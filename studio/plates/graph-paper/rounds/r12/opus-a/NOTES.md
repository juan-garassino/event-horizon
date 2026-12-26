# r12 / opus-a: "Solid grid"

The thumbs-up idea of r10/opus-b (white bars of falling space pouring into the red disc) redrawn as a real solid. The bars are now square
beams with a white front and shaded sides. The flat rings behind them are gone, so the openings are open space and you look through the front wall
to a second wall. The hole has swallowed one joint of the front wall: only four broad arms go in, and the cells around them are dragged after them.
Positions are mm from the top-left of the sheet; the hole is at (113, 107), radius 32 mm. No text.

## Kept from r10 / opus-b
White bars, the red disc of time left at the left of centre, arms that cross the horizon and run toward r = 0, the same fall law, two pens, no text.

## Changed
- Figure and ground are reversed: tone is on the sides of the beams, not on a flat target behind them.
- Four arms instead of sixteen. Cells of 5.6 M instead of 7.8 M, so the sheet shows a grid and not only spokes.
- Beams are true blocks: every point of the block falls by itself. r10 used round bars with an approximate width.

## The true thing
Rain (Gullstrand-Painleve) coordinates: at one moment of the falling clock, space is exactly flat, through r = 2M and down to r = 0. A plain perspective view of
that slice is therefore true. Each point falls by r^1.5 = r0^1.5 - 1.5 sqrt(2) T with T = 3.47 M. What started inside 3.78 M is already at r = 0;
what started at 4.7 M is crossing the horizon now. `drafts/check_physics.py` compares the law with numerical integration: largest error 5e-11 M.
- **Shading = rulings.** Each side face was ruled across at equal steps before the fall. The rulings now stand farther apart where the beam is stretched. Best seen on the
  beam falling from (65, 40) to (85, 94) and the one from (160, 178) to (115, 140); perspective also opens the second one.
- **Red rings**: 24 equal steps of the time left between the horizon and r = 0. They open toward the centre because the fall speeds up.

## Pens
- **Black**: space outside the horizon. **Red**: outlines where a beam is inside r = 2M, plus the rings of time left.

## Owner notes
- **"make it better, but really interesting"** (r11/opus-b): it is now an object you look into, not white strips over a target.
- **"too many lines in the structure"**: two walls and four arms. The stroke count, 1290, is close to r11/opus-b's 1216, so the gain is in the structure, not in the count: nearly all strokes are shading.
- **"3d space ... create a 3d grid"**: every beam shows its front and its sides. Beams running away from the viewer join the walls, for example at (170-215, 95-120) and (165-213, 155-188).
- **"3dness needs to go where it's white as well"**: every opening shows the wall behind it, also in the quiet right side (175-280, 60-150).
- **"horizon is too sharp of a cut"**: the four arms run through it and only the pen changes. The far wall does stop at the disc, because the hole stands in front of it. That edge is still crisp.
- **"what's inside?"**: the arms narrowing toward r = 0, and the time left.
- **"what about otside?"**: the grid reaches the frame on all four sides.
- **"seem to be repeated"**: tone, structure, number of arms and depth all differ from r07 to r11. The disc left of centre is the part that is meant to look familiar.
- **"time space curvature and singularity"**: rings, grid, the dragged cells, and the point where the arms close.

## Cut policy
A line ends at the frame, at an outline, at the disc (the hole hides what is behind it), or 1.5 mm from r = 0, where the pen has no room left.
Back-and-forth shading keeps 0.5 mm clear of outlines so that ink does not pile up. Shading stops where a face crosses the horizon; inside, the arms are bare so the rings can be read.

## Simplified or declared
- The ruling step is set per face, so that its closest rulings stand 0.66 mm apart (x sides) or 1.0 mm (y sides). Compare spacing along one beam, not between beams.
- The front wall is drawn in front of the rings everywhere, although parts of the left arm lie a little behind the ring plane.
- There is no beam from the hole toward the viewer: the lattice is cut open at the front wall so that the hole can be seen.
- Light bending is not drawn (as in r08 to r11): this is a map of space, not a photograph. It departs from the written brief in the same way.

## Gate
PASS: crowded 1.8% (limit 3), hotspot 45 mm (55), 1290 strokes (1500), 22.2 m ink, 3.7 m travel, 2 pens. Render time was about 2 minutes on the loaded machine.

All stroke ends are within 0.75 mm of other ink, on the frame, or at the centre (same check script).

## Drafts
v1 and v2 showed the beams inside out (a sign error, back faces drawn); v3 fixed it; v4 to v7 cleaned shading, outlines and the frame. An eighth re-render closed four tiny gaps in red outlines. That is eight re-renders, more than the three allowed.
v1 to v7 are in `drafts/` with their code.

## Self-score
Hierarchy 9, grid 8, tension 8, negative space 8, craft 8, concept 9, depth 9, completeness 8, mass and surprise 9: average 8.4. Science: truth 9, encoding 8, insight 8.
Weak points: a few tiny slivers in corners, for example (54, 148) and (130-147, 134); the ruling step differs from face to face; some shading is back-and-forth and some is single lines;
the bending is strong only in the cells next to the hole.
