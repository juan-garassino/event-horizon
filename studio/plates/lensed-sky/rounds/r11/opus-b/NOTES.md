# Lensed sky, r11, opus-b: "The well and its edge"

**Concept.** r10/opus-b, finished. The black current still pours into a tilted well with the mirrored sky, red, on its walls and the hole lying dark on its floor. The band between them, where sky and horizon both repeat without end, was the emptiest part of the sheet. It is now ruled with whole views of both.

## Kept from the anchor
The tilted well and oblique camera; depth meaning "how far the light was turned"; the black field to all four frame edges; the sky's black nest at lower left with the red nest opposite it at upper right; the hole on the vertical centre line; the pen rule; circles only, no text.

## What is inside the hole, and why it is true
The horizon, ruled with the same circles as the sky. A line of sight with impact parameter b < 3 sqrt 3 M never comes back. It lands on r = 2M after sweeping Phi_in(b) = integral from 1/ro to 1/2 of du / sqrt(1/b^2 - u^2 + 2u^3), which is 0 at the centre and grows without limit at the shadow edge. So the horizon is seen whole, then again mirrored, and so on, crowding onto that edge from inside as the skies do from outside.
- Black disc (x 129 to 169, y 99 to 130 mm): first view of the whole horizon, both poles visible.
- Red ring: second view, mirrored. Inner blue: third view, then one circle for each of the next three.
- The shadow edge itself is one blue circle, the photon ring (x 103 to 194, y 81 to 152 mm). Both families tighten toward it. Nothing stops at it and nothing crosses it.

Checks at this plate's 16 M: horizon sweep against the orbit equation u'' = -u + 3u^2, largest difference 2.6e-8 rad; sky sweep, 3.6e-6 rad. `horizon.py` is unchanged from r10.

## One radial map for the whole sheet
e = distance from the shadow edge in shadow radii, exact stereographic. Drawn distance = (e + c e^(1/p)) / (1 + c), c = 5.695, p = 4.616. That is the true distance plus a fixed share of its p-th root: the same law outside and inside, true proportion far away.
Depth = h (1 - exp(-delta/tau)), delta being the angle by which the light was turned. Light that never returns lies on the lowest level.

| Border between views | exact radius | drawn plan radius |
|---|---|---|
| sky 1/2 (Einstein ring) | 1.9612 | 1.987 |
| sky 2/3 | 1.0228 | 1.378 |
| sky 3/4 | 1.0009 | 1.188 |
| photon ring | 1 | 1 |
| horizon 4/3 | 0.9997 | 0.859 |
| horizon 3/2 | 0.9942 | 0.721 |
| horizon 2/1 | 0.8844 | 0.450 |

Order, closure and steady thinning are true; the widths near the edge are stretched, and nothing on the sheet says so.

## Pens: how far round the hole the light went
- Black: less than half a turn (first view of the sky outside, of the horizon inside).
- Red: half a turn to one turn (second view of either).
- Blue: one turn or more (all later views, and the photon ring).

**One ruling.** A circle every degree. The first sky shows all of them. Every other full view shows a whole fraction: sky 2 every 7th; sky 3, sky 4 and horizon 3 every 28th; horizon 2 every 14th; horizon 1 every 7th. Every blue circle is therefore also a red one and a black one. Views narrower than that show one circle each, the 84th degree.

## Owner notes
- "siii! this BUT BEEEETTER and we are at 90%": same sheet; the work went into the shadow edge, the pinches, the loop tips and one ruling.
- "but whats inside" / "what about inside": the horizon, above.
- "whats outside?": the first sky, to the frame on all four sides.
- "MORE": 38.2 m of ink (r10 35.7, r09 33.7), 87 closed loops inside the Einstein ring (r10 82). The well is wider, 206 mm against 187.
- "full representations please and cut the lines with intention": the sky's third and fourth views and the horizon's first three are whole nests; see the cut policy.
- "dont go far from the science": every stroke is the computed image of one whole circle, or the photon ring.
- "yes but more centered": ring and photon ring centred on x = 148.5 mm, ring mid-height y = 104.9.
- "horizon is too sharp of a cut": no outline, no chopped lines.

## Critic mandates on r10/opus-b
1. "Finish the blue band at the shadow edge ... fourth sky and the horizon's third view as complete families, crescents included, at one declared step shared with the third sky": done, step 28 degrees for all three. "The edge appears as the densest blue tone": partly. The densest blue is the fourth sky, just outside the edge; the photon ring itself sits among single circles with a little paper round it.
2. "Open the south-west pinch and the red-black contact ... every gap to 0.45 mm or more ... do not delete lines": both named places are open. Red to red: 1 % smallest gap 0.49 mm. Red to black at the disc: 0.54 mm, was 0.38. The red step went from 7.5 to 7 degrees, so there are more red loops, not fewer. Not every gap on the sheet reaches 0.45: see weak points.
3. "Clean the line work at 30 cm": tips now follow the curve to about 0.003 mm (method from r11/opus-a: short chords round the tips, loops started at their sharpest point). Corner scraps: improved only in part, shortest stroke 1.8 mm.

Taken from the other line: finer tips, and a single lattice of circles for sky and horizon. No critic asked for a blank hole or a thinner plate this time.

## Cut policy
Measured on render.svg by `check_ends.py`: 181 open strokes, all black, all ends on the page frame (error 0.000 mm); 91 closed loops. Nothing is hidden: `piece.py` checks that the page map never folds on the sheet. No masking, no lifts, no skipped lines.

## Gate
PASS. crowded_share 0.009 (limit 0.03; r10 0.025), hotspot 50 mm at (82.5, 167.5) (limit 55), 272 strokes, 3 pens, 38.2 m ink, 2.6 m travel.

## Weak points
- The plunge is a little shallower than r10: the floor sits 12 mm below the middle of the ring, against 17 mm there. That is the price of opening the near red wall and the blue band without hiding anything. r09's shaft still looks deepest.
- In the fourth sky the two arms of the narrowest loops close to about 0.3 mm near the tips, around (103, 137) and (175, 83). About a tenth of that view's ink is closer than 0.45 mm.
- Four corner strokes are 1.8 to 3.6 mm long (brief: 8). About 250 small shifts were tried; all left some.
- The outermost black line on the right runs about half a millimetre inside the frame near y = 125.
- The black disc has 25 circles, r10 had 31. It is slightly lighter, in exchange for the common ruling.
- A cold viewer may still take the black disc for the whole hole.
- The preview shows faint dots where some loops close. The SVG has no kink there; a real pen may leave a small dot at any loop start.
- The brief says to leave out third and higher images and leave the shadow blank. Both departures are for the owner.

## Drafts
v1: this layout with black disc every 6 degrees and blue every 27; red and black 0.44 mm apart. v2: pole moved, so one red loop hugged the black ring at 0.39 mm; rejected. v3: the final ruling, with a 0.1 mm dot in the top right corner. Final: v3 shifted by under 0.3 mm. `drafts/trials/` has the searches; `b_double.png` is a denser blue band with steps that double from view to view.

## Self-score
Hierarchy 8.5, grid 8.5, tension 8, negative space 8, craft 8.5, legibility 8, depth 8.5, completeness 9, mass and surprise 9: average 8.4. Science: truth 9, encoding 8.5, insight 8.
