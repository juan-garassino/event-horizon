# woodblock-wave, round 4 (opus): the hole bends the sea

**Concept.** A calm sea runs in from the left, passes under the hole, is wound up on the right by its own orbital motion, is lifted
over the hole by the bending of light, and breaks on the left in three foam fingers and one big claw that reaches for the small black
disc. The red crescent is the same wave seen a second time, by light that went once round the hole.

## Which function the lines are level lines of
D(r, phi) = -(r - a^2/r) sin(phi - turn - t r^-1.5) + lift ln(r/a) on the disk plane, seen through exact Schwarzschild light bending at 57 degrees.
- Before winding it is a calm sea that parts round a clearing of radius a (ideal flow past a disc, with circulation `lift`, new this round).
- r^-1.5 is the exact orbital rate. The bold contour is the shore, D = 0.12 M. **The big claw is that exact contour, not a drawn shape**
  (only its last 1.5 mm is sharpened).
- Bending lifts the far side by 18 to 20 mm. The far rim, at 11 M, stands 43 mm above the centre (25 mm with straight light); the near
  rim, at 18 M, stands 42 mm below it.
- Chosen numbers: a = 11 M, t = 125 M, turn 26 degrees, lift 8.5 M, 4.15 mm per M, page tilt 15 degrees, which levels are drawn.

## Owner's notes
- **r01, thumbs up**: back to its great sweep, open paper upper left, small still hole (43 mm, was 42) and heavy blue body beside the hole.
- **r02, thumbs down, "needs improvement"**: nothing of r02 is reused.
- **Boxes**: no marks.json exists for any round of this poster.
- "Empty comb": the fingers now sit on the outer leading edge, where a wave breaks, and blue lines run into each and turn back.
- "Closes the wave into an eye or shell": the contour is open at the left and right frames. The cave is a round barrel, not an almond.
- "One continuous field", "lines never crash", "more tangent": crash_ends 0. Added passes and finger edges leave and join on tangents.
- "Space must visibly deform": straight swell at the left and right edges, strongly bent beside the hole.
- "Scaling but stable": right of the hole the gap goes 1.0, 0.57, 2.9 mm (paper band), 1.4, then 2 to 5 mm and more, with no sudden jump
  between neighbours. The step is never closer than the pen allows at the tightest place of that level.
- "No trims": the sea fills the whole lower part and leaves by the left, bottom and right edges, as in lensed-sky r12.
- "Bold contour that swells and thins": 1 to 6 passes. "Flat blue bands": one dense, one paper, one mid, then a pale sea.
- "Too tangent": claw to red 12 mm, red to contour 7 mm, red to disc 2.6 mm at the closest, finger tips clear of the next finger.
- "Lone thin lines", "every body explained": no axes, rings, dots or extra bodies.
- "Balance": dense blue right of and under the hole against the fingers and black disc left of centre and the empty upper left.
- Inside the hole: darkness as tone only (rings at about 0.46 to 0.48 mm). It carries no other data.

## Critic of round 3
Technical
1. End the sea natively. Right: done as asked. Left: **done differently, no tapering tail.** The owner's direction asks for calm swell lines
   at one side that rise; a tail would remove that calm side and bring back the almond corner. The sea fills the corner instead.
2. Outline as one swelling stroke: joins are now 18 to 22 mm on the long contour (were 2.5), 7 to 14 mm on the short fingers.
3. Hole darkest: mean grey 147, against 153 for the outline and 178 or more for the blue (my measure on render.png). No open centre.
4. Small ends: both red tips and every claw tip come to one point; no kinks at the notches.

Artistic
1. Hole as the cause: blank paper to the right of the disc 27 mm (was 51), the dense band now follows the rim facing the hole.
2. Raise the lower contour: 42 mm below centre (was 54). **Not the full 35 asked**: the red crescent is now wider and needs the room.
3. Hierarchy: small, medium, larger finger, then the dominant claw. Overlap: each next finger begins as a crease inside the wave, so it
   lies over the one before. I did not add a separate closed claw, because the direction says "not added claws".
4. Mass: one wide dense band. The crest is darker than the first drafts, but still the lighter part of the blue (grey 212).

## By hand, or not exact
- The three fingers and their creases. They are not a flow simulation.
- Near the fingers, and under the crest where lines would be closer than the pen allows, D is relaxed to the smoothest field that fits.
- The red crescent uses the two true edges of the second image, but its ends are tapered by hand. The thin remainder round the top is left out.
- Not included: light travel time across the sheet, and brightness. Line density is spacing of the field, not flux.
- The three creases end as free tips in white foam. In v7 two of them ended close to a blue line and counted as crashes; I widened the
  white around the tips to about 1.75 mm.

## Checks
`drafts/check.py` traces the finished SVG back with an independent ODE solver. Free sea: median error 0.001 M, 95% under 0.02 M, largest
0.30 M. Under the crest the lines are off by 1.5 M (median), in the fingers by up to 5 M, from the relaxation above.

Gate PASS: crowded 0.026 (limit 0.03), hotspot 55 mm (**exactly at the limit**, in the hole), 162 strokes, 3 pens, 32.5 m of ink, crash_ends 0.

## Weak points
- A dark disc in a round opening can still suggest an eye for a moment, though much less than in r01 and r03.
- Along the bottom left, the last few lines meet the frame at a shallow angle.
- The paper band opens widely at the saddle near (215, 90): gaps of 6 mm and more there.

## Drafts
v1 to v11 (png and py) are the steps to the final: more than the three revisions asked for. Crops and measuring scripts are beside them.
