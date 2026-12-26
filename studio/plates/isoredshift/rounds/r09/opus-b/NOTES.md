# Close in (isoredshift r09 / opus-b)

**Concept.** Every earlier plate looks from infinitely far away. Here the eye hovers 12 M from the hole, 46 degrees above the disk,
and looks down through a flat pane, banked 23 degrees. The disk fills the whole sheet and runs down to the horizon. Blue comes from the left,
red closes round the hole ring after ring, and the dark ball in the middle is the horizon itself.

**New idea.** The observer is inside the gravity field, so the observer's clock counts too. It runs at 0.913 of the far-away rate,
and every shift is measured against it. So all light arrives 9 % bluer than it would
far away, the no-shift line sits closer to the hole, and very distant gas would look blue.

**Difference from the thumbs-up plates.** r07/opus-a and opus-b are nearly edge-on views from infinity, with a second (ghost) field below.
This is one field, seen from above and close, in true perspective.

## Owner notes, one by one
- *"MOREEEE BUT IS REALLY GOOD"* (r07/opus-b): 33.6 m of ink against 25.4 m. About 65 red levels, all whole lines, and 70 rings on the horizon. Red
  reaches the top, right and bottom frame; blue the top, left and bottom.
- *"the lines sometimes are too sharp of a cut"* (r07/opus-a): no elbow. The sharpest turn of any coloured line is about 5 degrees per 0.5 mm.
- *True join of direct and ghost image*: there is no join on the sheet. The disk is opaque and goes from the horizon outward without end, so
  every sight line meets it once, or meets the horizon. The ghost would be hidden behind the disk, so it is **absent**, not cut.
  Someone who loved the lower ghost field of r07 will miss it.
- *Contours must not run into each other*: nothing merges, shifts or is trimmed. 1.1 % of the ink is closer than 0.45 mm to another line; the
  closest two lines come is 0.40 mm.
- *"cut the lines with intention"*: read back from render.svg: 157 strokes, 101 closed, 56 with both ends on the frame, 0 loose ends.
- *"can get better needs lines between the lines, but also not saturation"* (r03): one spacing rule for the whole sheet (below). The blue side stays open, up to
  about 12 mm between lines at the left edge.
- *"mass, depth, 3D", "breaking the wall"*: perspective from a real place near the hole; a round dark ball in a red bowl. No text.
- *"dont go far from the science"*: see Physics.

## Answers to the r08 critiques
- Blue bundle too tight: blue lines now have the same minimum distance as red.
- Elbow seam: see "One modelling choice".
- Dark centre must be the true horizon oval: yes. Red runs to the horizon's edge, where the shift is infinite, and stops being drawn when
  the next line has no room. No black ring stands for a redshift.
- Guillotined rim and straight black line (r08/opus-a): both gone.

## What is encoded
- Blue 1+z < 1, red 1+z > 1, black 1+z = 1 (the one line between blue and red).
- Black ball: latitudes of the horizon sphere, each where the swallowed sight lines land. Latitude 0 is the rim (the disk plane); the small ring is the pole.
- Level rule, same for both pens: each step in ln(1+z) is as small as the steepest place on the sheet allows at about 0.49 mm. Steps grow from 0.0096 at zero
  shift to about 0.4 near the horizon. **So spacing is not an even scale**: read order and nesting, not gap width. The horizon's latitudes follow the same rule at 0.505 mm,
  so they are not evenly spaced in degrees either.

## Cut policy
A line ends at the page frame or closes. No mask, occlusion, fusing or pen lifting. One level, the bluest, would show only as a 30 mm scrap at the bottom left; it is left out whole.

## Physics (`near.py`, checks in `check.py`)
- Photon orbit u'' = -u + 3u^2 from r = 12; six rays against scipy's integrator: difference below 2e-12.
- Gas: circular orbits outside 6 M (Luminet eq. 19), fall with L = sqrt 12 inside. Hovering observer: 1+z times sqrt(1 - 2/12).
- Level recomputed from render.svg: varies by at most 8e-4 along any line (r > 3; closer to the horizon the shift is so steep that the file's 0.01 mm rounding dominates).
- **One modelling choice.** In the ideal plunge the inward drift starts at exactly r = 6 with infinite steepness, and that made the elbows in r08
  and in draft v1. Here the drift sets in over about 0.6 M, as gas with some pressure would: 0.6 % of light speed at r = 6. The four-velocity is still
  normalised exactly. Far-away 1+z differs from eq. 19 by 1e-3 at r = 7, 2e-4 at r = 8 and 2e-5 at r = 10. The width was chosen by me, not derived from a disk model.

## Gate
PASS: crowded 1.0 % (limit 3), hotspot 51 mm (limit 55), 157 strokes, 3 pens, 33.6 m ink, 8.5 m travel, page used 0.90.

**Drafts.** v1: sharp onset of the fall, elbows on the blue side, lighter ball. v2: elbows gone, darker ball. v3: banked only 8 degrees, blue
side too empty. v4: back to the bank of v2, slightly more room between lines. Final: v4 without the blue scrap. That is one pass more than the three asked for.

## Departures from the brief
Finite observer at 44 degrees from the axis instead of a far one at 80 or 30; gas shown inside 6 M; a filled centre. The owner's notes outrank the brief here.

## Honest self-score
Hierarchy 9, grid 8, tension 8.5, negative space 8, craft 9, legibility 8, depth 8, cuts 9.5, mass and surprise 8.5 (average 8.5).
Science: truth 8.5, fidelity 8, insight 8.
**Weak points.** The ball's rings can read as a vinyl record or a bullseye. Blue is light (2.3 m of ink against 21 m of red). The
slow-clock effect cannot be read off the sheet without being told. It looks less like the familiar Luminet picture than r07 does.
