# Close in, soft rim (isoredshift r11 / opus-b)

**Anchor: r10/opus-b.** Kept: the eye hovering 12 M from the hole over an endless disk, the banked page, the dark hole right of centre, red closing
round it, blue coming in from the left with its own eye, the black balance line, three pens, no text.
**Changed:** the hole has no black outline any more, its lines are respaced, the red opens at the waist, the blue lobe is fuller, line ends are exact.
To make room for this the view is 8 % closer (pane 200 mm, was 185), the eye stands at 49 degrees from the disk axis (was 50) and the bank is 16
degrees (was 18). The hole sits about 12 mm further right and 8 mm higher.

## What is inside the hole, and why it is true
Inside the rim every sight line reaches the horizon before it reaches the disk. No gas light can come from there, so **no shift is drawn there**. What the
sight line does have is the place where it lands on the horizon, and that is what the black lines map.
- **Each black line joins the places on the horizon at one distance from its front point**, walked along the surface. The front point is where the
  disk's gas meets the horizon on our side (lower right, the smallest hoop). The far end is the opposite point, 6.28 M away (top of the oval).
- **The steps are even: 0.0436 M, 1/144 of the way, up to 5.17 M.** Beyond that bent light packs the far side so tightly that even steps would
  fuse, so there the lines are 0.47 mm apart instead and the step grows to 0.06 M. That is the last 18 % of the walk, the top edge of the oval.
- **Front and back show at once**, because light turns up to 139 degrees round the hole on its way in. The hole gets darker toward the top for that reason alone.
- The lines are open arcs that end on the rim. No loop closes inside the hole.

**The rim** is drawn once, in red, as the last line of the red family: the shift grows without limit there. The gas is opaque and reaches the horizon, so the
direct image covers everything outside the rim. **The ghost image lies behind it and has no join to show**; drawing it would need a gap in the disk that is not there.

## Owner notes
- *"siii! this BUT BEEEETTER and we are at 90%"*: same picture; the work went into the rim, the hole, the lobe and the line ends.
- *"MOREEEE BUT IS REALLY GOOD"*: 37.8 m of ink (34.3 before). Blue 10.4 m (7.7), black 12.1 m, red 15.2 m (15.3).
- *"horizon is too sharp of a cut"*, *"the lines sometimes are too sharp of a cut"*: the outline is gone. Red closes round the hole and the black
  starts at nearly the same pitch, about 0.6 to 0.8 mm on both sides (table below).
- *"what's inside?"*: see above. *"what's outside?"*: the field reaches the frame on all four sides.
- *"full representations please and cut the lines with intention"*: read back from render.svg: 253 strokes, 31 closed, 170 ends exactly on the frame, 274 on the
  rim, **0 loose**. The shortest coloured piece is 12.6 mm, across the top right corner, one of a regular series.
- *Line B: "bring back the fuller blue lobe of r08/opus-b"*: 63 blue levels (48 before), 10 whole loops on the sheet, never closer than 0.50 mm.
- *"mass, depth, 3D"*, almost no text: the hole darkens from its near side to its far side. No text.
- *"dont go far from the science neither"*: see Physics.

## Critic mandates on r10/opus-b
1. *"Respace the black arcs by equal distance along the horizon's surface instead of equal area, about 110 arcs"*: done, with **137 arcs, not 110**. At 110 the
   middle turned pale and the owner asked for a dark centre and more mass (compare `drafts/explore/interiors.png`, left). The white lamp at the front is filled and the
   sliver under the top rim is down to small wedges. Pitch in mm, red outside / black inside, from front to back:

   | flank | 0-30 deg | 30-60 | 60-90 | 90-120 | 120-150 | 150-180 |
   |---|---|---|---|---|---|---|
   | left | 0.60 / 0.83 | 0.62 / 0.79 | 0.66 / 0.71 | 0.69 / 0.63 | 0.67 / 0.60 | 0.63 / 0.64 |
   | right | 0.61 / 0.83 | 0.66 / 0.79 | 0.74 / 0.72 | 0.79 / 0.63 | 0.76 / 0.60 | 0.67 / 0.64 |

2. *"Finish the stroke ends"*: closed loops start at places spread round the loop, at least 8.5 mm from each other. Every open line is cut exactly at the 15 mm frame.
3. *"Ease the red at the waist ... at least 0.6 mm, so the red is tightest where it meets the hole"*: done in the level law, for the whole family. The waist is
   now 0.67 mm or more and the pitch closes steadily to the hole. **One spot misses**: the last two red lines before the rim come to 0.57 mm at about (188, 136).
   A slightly wider law fixes it at the cost of one red line (`drafts/explore/redgap.py`, GAP 0.68, end 0.63). I found it after the third re-render and stopped there.

Taken from the critique of r10/opus-a: the rim in red as the level of infinite redshift; no white lamp inside the hole.

## Pens
- **Blue:** light arrives bluer than it left. **Red:** light arrives redder, up to the rim, where there is no limit.
- **Black:** neither. The two effects cancel (the balance line), or no light comes at all (the horizon).

## Level law
One rule outside, for both pens: the next line lies as near as the pen allows at the tightest place along it. The aim is 0.69 mm at the balance line, closing to 0.60 at the hole and 0.50 in
the blue. Steps in ln(1+z) run from 0.017 to 0.68 in the red, and from 0.013 down to 0.0009 round the bluest point. **So a blue line is a much smaller step of shift than a red one.** That
is the price of the full lobe; equal numbers would leave about a dozen blue lines.

## Cut policy
A line ends on the page frame, or on the rim of the hole, or it closes. Black lines stop half a pen width short of the red rim's axis, so the inks touch. No mask,
smoothing, fusing or pen lifting. Crumbs are left out whole: blue loops under 22 mm, and the last black arc at each tip.

## Physics (`near.py`, `horizon.py`, both unchanged; `check.py` runs everything)
- Photon orbits against scipy: 2e-12. Turn to the horizon against a separate quadrature: 3e-10 rad.
- Shift against the package's `redshift_vec`: 1e-3 at r = 7, 2e-5 at r = 10, 1e-8 at r = 50.
- Read back from render.svg: the rim sits at 1/r = 0.5 within 1.1e-4; ln(1+z) varies along a line by at most 8e-4; walked distance varies along a black line by at most 0.0013 M.
- **The eye hovers at 12 M, not far away.** The balance line is zero shift for that eye; a distant one would see it elsewhere.
- **Two modelling choices carried over:** the gas glows and is opaque all the way in, and its fall starts gently over about 0.6 M round r = 6. That width is a choice, not derived from a disk model.

## Gate
PASS: crowded 0.4 % (limit 3), hotspot 53 mm (limit 55, so close), 253 strokes (limit 1500), 3 pens, 37.8 m ink, 13.6 m travel, page used 0.98.

## Drafts (three re-renders; `drafts/vN.png`, `vN.py`)
- v1: black at a nearly constant pitch, 147 lines. v2: even steps of distance. v3: bank, frame and blue law changed for the full lobe. Final: far side a little tighter.
- **`drafts/explore/deep/render.png` is worth a look**: the darkest hole, 151 lines, but its steps are not even.
- `drafts/explore/` also holds the trial renders behind these choices, besides the three re-renders. One early trial went to the session's scratch folder instead.

## Honest self-score
Hierarchy 9, grid 9, tension 8.5, negative space 8, craft 9, legibility 8, depth 8.5, cuts 9, mass and surprise 9 (average 8.7).
Science: truth 9, fidelity 8, insight 8.
**Weak points.** Along the top left of the rim, about (150-180, 41-60), the black meets the red at a shallow angle and leaves a row of small white wedges, and the last arcs curl in
their final millimetres. Both are true, but visible at full size. The small hoops at the front (200, 131) can still hint at a target. Nobody will read "distance along the horizon" without
being told. The hole looks less like a ball than in r10. The far right stays airy.
