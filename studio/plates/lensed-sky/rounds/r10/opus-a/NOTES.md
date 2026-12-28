# Lensed sky, r10, opus-a: "The torn patch, with its inside"

Finishes r09/opus-a.

**Kept from the anchor.** Frontal view from 11.5 M, hole at the exact centre of the sheet, the same axis of the ruling (38 degrees), black eye at lower left, black current every 0.5625 degrees to all four frame edges, blue nest at upper right, red crowding onto the shadow, no text, true scale. The ring went from 83.4 to 85 mm and the axis turned by 1.25 degrees, both small, to clean up the corners.

## What is inside the hole, and why it is true
The horizon itself. A ray seen inside the shadow falls in, and it lands on the horizon after turning round the hole by L(b) = integral from 1/11.5 to 1/2 of du / sqrt(1/b^2 - u^2 (1 - 2u)). That is the same angle that places the sky outside, stopped at r = 2M instead of at infinity. So the ruling is not changed at the shadow: circles about one axis, the same axis inside and out. Outside they lie on the far sky, inside on the horizon.

- **Black ball**, 43 mm radius: the first image of the whole horizon, front and back, 35 closed circles, one every 5.0625 degrees. The eye right of centre is the pole that faces us. The thin crescents at its left edge are the opposite pole, on the far side.
- **Between the ball and the shadow edge**: the start of the horizon's second image, two blue and two red loops, one every 45 degrees. It mirrors what the sky does on the other side of the edge.
- The shadow edge (48.5 mm) is not drawn as an outline. Lines tighten onto it from both sides.

This is where light rays end, not light. The shadow is still dark; the ball is a map of the darkness.

## Pens, one meaning each, everywhere
- **Black**: light that turned less than half way round the hole (far sky outside, horizon inside).
- **Blue**: light that went more than half way round, circles in the half nearer the black eye's pole.
- **Red**: light that went more than half way round, circles in the other half.

Nothing on the sheet explains this, and black for both sky and horizon has to be read from the shape.

## Owner notes
- "but whats inside" (r09/opus-a), "can get better, what about inside" (r03): the ball, x 105 to 192, y 62 to 148 mm.
- "whats outside?" (r04, r05): the current reaches the frame on all four sides, as before.
- "MORE" (r07/opus-b): 37.0 m of ink (was 33.5), and 60 closed loops inside the ring (was 27). The centre now has weight.
- "this BUT BEEEETTER and we are at 90%": same sheet; the hole is filled and the interior recoloured and re-ruled.
- "full representations please and cut the lines with intention": see the cut policy.
- "i like including the blue": 3.7 m of blue. That is a little less than the anchor's 4.1.
- "dont go far from the science": every stroke is the computed image of one whole circle, at true scale.
- Mass, depth, 3D, almost no text: the ball reads as a solid because its lines crowd toward its edge. No text.

## Critic mandates (r09/opus-a)
1. "Fill the red half of the second sky at the same degree step as the blue half ... if the gate refuses, use one coarser step for both": done with one coarser step, 9 degrees for all 20 loops. In trials 8.4 degrees and finer failed the gate. The left band the critic called empty now has evenly stepped loops.
2. "Make the innermost image ... read as a sky, not an outline: stay at true scale, separate it from the red ... give it a colour not shared with the shadow edge": partly. The third sky is one blue circle, 0.04 to 0.18 mm outside the edge, with paper between it and the red bundle and no separate edge line. It is still one line, so it reads as a hairline and not as a sky.
3. "Give each colour one meaning": done, see Pens. The lone blue line in the black current is gone.

## Cut policy
Lines end on the page frame or they close. Measured in render.svg: 171 open strokes, all ends on the frame (0.00 mm off); 69 closed loops. No masking, no lifts, no occlusion. Nothing crosses the shadow edge, because no ray does.

## Ruling
One uniform step per image: far sky 0.5625, second sky 9, horizon 5.0625, horizon again 45 degrees; third sky, one circle at 45. All are members of the black ruling. Steps differ between images, so spacing compares within an image only. The change from the dense ball to the open band around it is partly this change of step.

## Checks
- `horizon.py`: L(b) against direct quadrature 9e-13, against the orbit equation u'' = -u + 3u^2 7e-10 rad; horizon point to image and back 2e-5.
- `check_plate.py`: takes sample points from the finished render.svg, integrates each ray, and compares where it ends with the intended circle. Worst error 0.005 degrees in the far sky, 0.06 in the ball, 0.18 in the second sky, 0.5 in the horizon's second image, 1.4 in the third sky. The growth fits the 0.01 mm rounding of the file where the image is squeezed hardest.

## Gate
PASS. crowded_share 0.027 (limit 0.03), hotspot 54 mm at (187.5, 72.5) (limit 55), 240 strokes, 3 pens, 37.0 m ink, 2.2 m travel.

## Weak points
- The blue nest has 4 loops where the anchor had 13. That is the price of one uniform step, and that corner is lighter than before.
- At the right of the shadow about six red lines share roughly 1.2 mm and print as one solid band. That is the true squeeze, but a wet pen will soak the paper there: plot red slowly.
- The hotspot is 1 mm under the limit.
- Six corner strokes are 2.5 to 5.6 mm long (brief: 8). Every layout tried left some.
- The renderer places a point every 0.5 mm, so the crescent tips in the ball are slightly blunt under magnification.

## Drafts
v1: first version of this layout, passes. v2: blue nest shifted outward, larger, passes at the 55 mm limit. v3: v2 with rounder tips, fails on hotspot (56). Final: v1's second sky, v2's second horizon image, rounder tips in the ball. Only the step and offset of a few loops differ. Trial scripts are in drafts/trials.

## Self-score
Hierarchy 9.5, grid 9, tension 8, negative space 8.5, craft 8, legibility 8, depth 9, completeness 9, mass and surprise 9: average 8.7. Science: truth 9, encoding 8.5, insight 8.
