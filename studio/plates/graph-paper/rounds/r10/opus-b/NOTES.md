# r10 / opus-b: "Sixteen arms" (finishes r09 / opus-b)

The white lattice of r09, thinned to two walls and let fall a little longer. Sixteen bars reach the hole. Each runs from the page frame to
r = 0 and has its own direction. The tone behind them is now the fall itself: packed at the horizon, open paper far away. No text.

## Kept from the anchor
White bars left as bare paper on a toned ground, the red disc left of centre (now at 104, 115 mm; it was 112, 116), the same scale (15 mm per M),
nearly the same viewpoint, the big near beams at right, concentric arcs, two pens, and the same fall law. The outline engine is the anchor's, cleaned up.

## Changed
- **Two walls instead of three.** The lattice is 57 outlines and 5.2 m of ink; the anchor needed 181 and 7.5 m.
- **A longer fall** (what is now at the horizon started at 8.7 M; it was 7 M). In the anchor, bars from one swallowed joint arrive 0 to 5 degrees apart and knot.
  Here the closest two of the 16 arms are 12.7 degrees apart at the centre.
- **One rule for every bar that falls in**: it goes to r = 0. In the anchor, bars from behind stopped at the rim.
- **Graded tone** with a stated law, in place of the even hatch.
- Viewpoint and lattice position came from a scripted search for the fewest slivers, no bar running along a frame edge, and separate uprights at right.

## What is inside the hole, and why it is true
- The plate is a map of space at one moment of the infalling clock (rain, or Gullstrand-Painleve, time), not a photograph. In that
  slice space is exactly flat through r = 2M and down to r = 0, so a bar crosses the horizon smoothly. Nothing stops there, so no line does.
- **The bars.** Falling space squeezes a bar sideways by r/r0, which goes to zero at r = 0. So each bar narrows until the pen can only draw it as one line.
  That line ends at the singularity. The centre is not a knot of bars: it is 16 single lines, about 3.5 mm long.
- **The red rings.** Inside the horizon r runs like time. Each ring is one thirtieth of the time left before r = 0 (4/3 M from the
  horizon). They open toward the centre because the fall speeds up. The last two steps are left without rings.
- **The horizon** is not an outline. Black arcs outside and red rings inside have nearly the same pitch at the rim (0.61 and 0.67 mm), so the tone runs through and only the pen changes.

## Pens
- **Black**: space outside the horizon. Bar outlines, plus one arc for every 0.01 c of falling speed, v = sqrt(2/r). The speed reaches c at
  the horizon, which is where the pen changes. Pitch: 0.6 mm at the rim, 1.7 mm at 4 M, 6.7 mm at 10 M.
- **Red**: everything within the horizon's circle on the page. Bar outlines, plus the rings of time left.
- Caveat: the page flattens depth. Twelve arms cross r = 2M within 5 mm of the red edge. Four come steeply from the front or back and
  really cross at 11.5 to 13.5 mm from the centre, so their outer red part is still outside the horizon. I chose one clean colour edge over 16 separate ones.

## Checked, and simplified
- `check_physics.py`: fall law against numerical integration, 7e-12 M; flatness of the slice, 7e-15; speed steps and time steps exact.
- Simplified: bars are drawn round, and the lengthwise stretch of their cross-section is ignored. So that they close, arms are narrowed faster than true: all of them in the last 4 mm, the four
  steepest in the last 11 mm. The arcs lie in the plane through the centre but are drawn behind the whole lattice. Light bending is not drawn, as in r08 and r09.

## Owner notes
- "what about otside?": the lattice and the arcs run to the frame on all four sides. The arcs thin out by the speed law; they do not stop at a radius.
- "horizon is too sharp of a cut": no rim line and no chopped ends. See the disc edge at (74-134, 85-145 mm).
- "MUUUUUCH better. too many lines in the structure": 57 outlines, two walls, no box edges.
- "3d space we need to try to create a 3d grid": three bar directions, near bars about 10 mm wide and far ones 5 to 6, over and under crossings.
  Clearest at the joints (37, 50), (39, 107), (34, 164), (92, 177), (195, 133), (225, 98), (235, 26) and (219, 164).
- "the 3dness of the space needs to go to where its white as well": the disc holds the same bars. The open upper right still has two uprights, the top beam and its joint.
- "full representations please and cut the lines with intention": see the cut policy.
- "mass, depth, 3D, poster-like": 21 m of ink with the weight around the hole and light corners. That is less than the anchor's 30.5 m, because the even hatch far away is gone.
- "time space curvature and singularity": time is the red rings, space the lattice, curvature its fall, the singularity the point where the arms end.
- Digest for line B, "grade it so it means something (stronger near the hole, open paper far away)": the black arcs.
- Digest, "bars narrow or tighten as they arrive": all 16 do, with no shared end ring.

## Critic mandates on r09 / opus-b
1. "Cut the hatch by at least half. Leave the openings at upper right as open paper ... thinning outward": **mostly.** The number of arcs was not halved near the hole, but pitch at upper right is now
   4 to 9 mm. That area is quiet, not empty: about a dozen thin arcs cross it.
2. "End every bar on the horizon rim ... remove the knot and the sliver tip ... without the record rings": **partly, on purpose.** The knot and the sliver are gone. The bars still go to the
   centre and the rings stay, because the owner voted r09 up and stopping at 2M would be false in this map. The rings now mean time left.
3. "Sort the left third by depth ... clear the fragments ... and the kink": **done.** The farthest wall is gone, and so are the fragments and the kink.

From r09 / opus-a: "use the same rule for front and rear bars" is done; its near-parallel upright at right is avoided (6 to 12 mm of clear ground between the two); no hooks.

## Cut policy
A line ends at the page frame, on the outline of a nearer bar, or at r = 0. Measured on render.svg: all 2654 stroke ends are within 0.37 mm of other ink or the frame.
- Packed arcs stop 0.26 mm from an outline's centre line, so a 0.3 mm pen touches it without piling ink there. The preview draws lines
  thinner than the real pen, so a hairline of white shows beside the bars near the disc.
- Arcs that would show only as a hairline beside a bar, or as a tick in a corner, are left out. Cells too small for the pen are absorbed into a neighbour.

## Gate
PASS: crowded 2.3% (limit 3), hotspot 40 mm (55), 1327 strokes (1500), 21.0 m ink, 3.8 m travel, 2 pens. About 15 s to render.

## Drafts
- `drafts/v1`: first draft; top beam against the frame, a ring like a wheel hub at the centre, gate FAIL (crowded 4.4%).
- `drafts/v2`: new lattice position, no turns along the outlines, gate PASS; a visible gap at the arc ends.
- `drafts/v3`: sharper arm tips and corners, 33 rings.
- `render.png`: 30 rings, stray arcs removed. That is three re-renders. Many small previews were also made while choosing the viewpoint; they and the search scripts are in `drafts/work/`.

## Self-score
Hierarchy 9, grid 8, tension 8, negative space 8, craft 9, concept 9, depth 8, completeness 9, mass and surprise 8: average 8.4.
Science: truth 8, encoding 8, insight 9.
Weak points: with two walls there is less deep space than in r09. At upper left and lower right of the disc two arms cross just outside the rim and pinch a narrow cell.
The rings can still say "record" at first glance. A few small cells are cropped by the top frame (121-159, 15-24 mm). The meaning of the arcs needs telling.
