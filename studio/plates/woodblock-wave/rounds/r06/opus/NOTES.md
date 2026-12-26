# woodblock-wave, round 6 (opus): the lip closes

**Concept.** A calm sea comes in from the left, is wound up on the right by its own orbital motion and lifted over the hole by bent light. The
crest rolls over as one smooth lip that thins and closes to a single point under the small black disc. The red crescent is the same wave seen a second time.

## Owner's notes (no round has a marks.json, so there are no boxes to answer)
- **r04, down: "thos look like claws... i dont like that part"** and **r03, down: "the claws"**: no fingers, branches or repeated tips. The one end
  left was r05's bare, upturned nib; it now points level, its lines run almost to the end, and it is shorter and lower.
- **r02, down: "needs improvement"**: nothing of r02 is used.
- **r01, up**: its sweep, still disc, heavy blue on the right, open paper and white cuts are kept; the red again sits heavier on one side.
- Spray: none; drops by the tip could read as fingertips.
- Cold look: I see a rolling wave or a scroll, not a hand or claw. The oval opening with a dark disc in it can still suggest an eye.

## The critic's fixes
1. Tip: two nested blue lines, the outer one ending about 8 mm before the end; both contours meet on one tangent (moved at most 0.4 mm). Done.
2. Blue hairpins: the drawn field is smoothed over 1 mm near the ridge. They are rounder, though the ones on the left are still narrow. Mostly done.
3. Bottom-left slivers: those pieces are dropped; the last line clears the edge. Done. It leaves a small white wedge in that corner.
4. Hole: graded with a shifted focus, but less than asked (about 2.5 mm, not 4-5; about 0.47 mm at the rim to 0.7 mm). A draft with 4.3 mm (`drafts/v2.png`)
   looked like an iris with a highlight and made the hole paler. Partly done, on purpose.
5. Red: 6 passes on the lower left, thinning to one long tail on the right. Done.
6. Pale crest: blue gathered against the outer contour, ridge left white. Done.
7. White cuts: three, about 2 to 3 mm wide, tapering at both ends: two in the upper sea, one down the right side. The second upper one is the weakest.
8. Air under the disc: the lip's upper edge is about 15 mm below the disc and about 6.5 mm below the red (5 mm before). Done.

## What the lines are
Depth D = level - y - bay exp(-((x - bx)^2 + (y - by)^2) / 2 s^2) on the disk plane, turned by t r^-1.5 (exact orbital rate), seen through exact
Schwarzschild bending at 50 degrees. Changed from r05: t 360 to 400 M, turn -26 to -38 degrees, level 1.5 to 0, centre 2 mm lower
(contact sheets `drafts/s1.png`, `s2.png`).
- Exact: the black contour is D = 0 (within 0.006 M), except the last 24 mm of the lip.
- **Not exact, unlike r05**: blue lines are level lines of a drawn height V, which is D bent by hand to gather lines on the crest, reach the
  tip, open the cuts and round the turns. Along a blue line D varies by 0.03 M (median) and 2.1 M (worst). They no longer mark one exact depth.
- The red's inner edge is the true edge of the second image. Its width is the true width times a hand taper with a factor of 1.95, so it is
  up to about 1.7 times too thick. The weight on the left is a drawing choice, not computed flux.
- The extra black passes are drawn, line density is not brightness, light travel time is left out, and the bay is an invented start.

## Balance
Dense blue at right and below against the black disc left of centre and the open paper at upper left and under the lip.

## Gate
PASS: crowded 0.027, hotspot 53 mm, 104 strokes, 3 pens, crash_ends 0. Ink 26.2 m against 28.2 m in r05, so slightly less ink:
the disc is more open, the corner slivers are gone and the white cuts are new.

## Drafts
v1 first cuts and new pose; v2 gathered crest, pointed lip, asymmetric red; v3 lines to the tip; v4 frame curls removed; final: red tail kink
removed, first cut widened. That is four revisions, one more than asked. `drafts/verify.py` gives the numbers above.
