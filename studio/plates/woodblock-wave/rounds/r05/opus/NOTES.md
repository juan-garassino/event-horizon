# woodblock-wave, round 5 (opus): one lip, no claws

**Concept.** A calm sea comes in from the left, passes under the hole, is wound up on the right by its own orbital motion and lifted over
the hole by bent light. The crest rolls over as one long smooth lip that thins, passes under the small black disc and ends in a single
soft tip. The red crescent is the same wave seen a second time.

## Which function the lines are level lines of
D = level - y - bay exp(-((x - bx)^2 + (y - by)^2) / 2 s^2), with x = r cos(a), y = r sin(a), a = phi - turn - t r^-1.5, on the disk plane,
seen through exact Schwarzschild light bending at 50 degrees.
- A straight-shored sea with one smooth round bay at the hole. r^-1.5 is the exact orbital rate; t = 360 M.
- The bold contour is D = 0. **The whole crest, lip and tip are that contour.** Every blue line is another value of D.
- Chosen numbers: bay (16.3 M deep, 19.4 M wide, centre -4.9, -10.1), level 1.5, turn -26 degrees, page tilt -2.5 degrees, 3.4 mm per M,
  and which levels are drawn. They were picked from contact sheets (`drafts/x1` to `x9`).

## Owner's notes
There is no marks.json in any round of this poster, so there are no boxes to answer. I looked at the fingers and the big claw of r04.
- **r04, down, "thos look like claws... i dont like that part"**: the fingers, the creases and the hand-made field around them are gone,
  not shortened. r04's sharpened big claw is gone too: the lip now follows on round the hole instead of stopping as a hook.
- **r03, down, "the claws"**: same answer. Nothing on the sheet branches or repeats; there is one tip.
- **r02, down, "needs improvement"**: nothing of r02 is used.
- **r01, up**: its sweep, small still disc, heavy blue body on the right and open paper are kept.
- Spray: none. Drops round the tip could read as fingertips again, and would be bodies to explain.
- Cold check for a hand or claw: I see a scroll or a rolling wave, no hand. The bare end of the lip is the only pointed form.
- Eye look: paper from the disc to the shore is about 65 mm right, 39 left, 35 above, and 13 to the lip below. The white opens to the left
  frame under the lip, so it is a spiral channel, not a closed almond.

## Standing rules
- "One continuous field", "lines never crash": crash_ends 0. No relaxation, masks or cuts inside the drawing, unlike r04.
- "Scaling but stable": lines are tightest on the side facing the hole and open to 2 to 3 mm at the right.
- "Bold contour that swells": 1 to 6 passes, joined over about 30 mm.
- "Too tangent": lip to red 5 mm, red to disc about 6 mm at the bottom.
- Balance: dense blue at right and below against the black disc left of centre and the empty upper left and lower left paper.
- Inside the hole: darkness as tone only, rings about 0.47 mm apart.

## By hand, or not exact
- The extra passes that thicken the shore lie outside D = 0; they are drawn, not level lines.
- The red crescent uses the two true edges of the second image; its ends are tapered by hand and the thin rest of the ring is left out.
- Line density is the spacing of D, not brightness. Light travel time across the sheet is not included. The bay is an invented start.

## Checks
`drafts/check.py` traces the finished SVG back with an independent ODE solver. Along each blue line D is constant to 0.001 M (median),
0.008 M (worst sampled). Shore: 0.003 M at worst.
Gate PASS: crowded 0.030 (**at the limit**, all in the joins of the black passes), hotspot 54 mm, 122 strokes, 3 pens, 28.2 m, crash_ends 0.

## Weak points
- A dark disc inside a rounded white opening can still suggest an eye or a snail shell at first glance.
- Less ink than r04 (28.2 m against 32.5): the fingers and some of the deep sea are gone.
- The crest comes close to the top margin (about 3 mm inside the frame).
- Some lines meet the bottom frame at a shallow angle at lower left.

## Drafts
v1 first field; v2 wider bay, red crossed the lip; v3 lip clear of the red; v4 flatter shoulder; v5 = final, more air between lip and red.
That is four revisions, one more than asked.
