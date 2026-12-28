# Spiral, round 10, line opus-b: "The comb", finished

Same sheet as r09/opus-b, drawn better. Black: one line that draws the frame, turns in from it, trembles with the light, goes still, falls, and winds up on the hole itself. Red: one line of light that went round the hole; it comes in trembling, swells into a broad band at the lower left, goes still, falls, and closes round the hole. Positions are mm from the top left.

## Kept from the anchor
74 degrees, roll -28, 7.7 mm per M, hole at (180, 119). Three black turns and the 27 mm comb left of the hole. The still fall. One loudness scale for both pens. Red crescent at the bottom left, red entry at the bottom right. Two strokes. From r08/opus-b (also thumbs up): the black line first draws the frame.

## Inside the hole, and why it is true
The black line does not stop at the horizon. It goes on over it, in 21 equal steps of latitude (4.3 degrees each), from the equator, where the disk plane meets the horizon, to the pole at (189, 103).
- Every point sits where the light ray that lands on that spot of the horizon arrives in the picture. Equal steps in space; all the crowding at the upper right and the opening at the left is done by the lens.
- There is no outline. The fall runs straight into the first turn, and the horizon shows only as the place where the spacing tightens.
- This is a grid on a dark surface, not matter and not light. Falling gas stays at the equator; it does not climb to the pole.
- Only the upper half of the horizon is drawn. The lower half would appear between the black winding and the red ring, seen through the falling gas; it is left as paper.

## What changed
1. **Red path.** It falls from 6M as matter that started from rest far away (E = 1), so it reaches the horizon in 139 degrees instead of more than one turn. That removes one red lap.
2. **Red body.** The crescent now sits where the second image is brightest: up to 10.4 mm wide (tallest at (132, 150)).
3. **Black front lanes** moved outwards. The outer one passes below the crescent and the middle one passes below the red ring, so both have paper round them.
4. **Crossings.** Where a black band stands in front, its gas blocks the red light: the red goes still 1 mm before the band, passes under as a plain line, and trembles again on the other side. Black lies on top.
5. **Loudness power** 0.72 instead of 0.85: more mass in the outer turns.
6. **Clean crests.** The exporter samples every 0.5 mm and used to cut the crests to points. The piece now chooses the points itself, so every crest has a round cap.

## Owner notes, one by one
- "siii! this BUT BEEEETTER and we are at 90%": same picture; the work went into the red, the hole, the crossings and the crests.
- "the red and balck shoudl be always visible not the black coversin the red? why it cuts?": both lines run whole. Black ink lies on 33 mm of the 1736 mm of red, never more than 2.5 mm in one stretch (draft v2 had 7.5 mm at (128, 105)).
- "both shouydl be more continues like one line drawing": the SVG holds 2 strokes.
- "the lines start to much out of nowhere": black starts as the frame itself and turns in at (282, 98), already trembling 3.8 mm. Red starts on the frame at (202, 195), trembling 0.9 mm.
- "the red is cut, and the black is not super continues we it gets to the horizon": red ends 0.04 mm from its own line. Black has no ending at the horizon any more; it slides in at (212, 110) and goes on.
- "its missing the bottom partt!": the red lobe is the second mass of the sheet, (115-192, 118-175), and the ring's lower half is on clear paper.
- "red not clotting over the hole": two red passes over the top instead of three, one trembling and one still, about 1.9 mm apart at (180, 78).
- "full representations please and cut the lines with intention": see the cut policy.
- "mass, depth, 3D, almost no text": 23.9 m of ink (18.5 before), the horizon reads as a rounded body, bands pass in front of the red. No text.
- "dont go far from the science": every centre line is an exact light path; see below.
- "horizon is too sharp of a cut" / "what's inside?" / "what's outside?": no outline and no chopped ends at the horizon; its own surface is inside; outside, the outer turn follows the frame on all four sides at 3 to 7 mm and the frame crops the entering band.

## Critic of r09/opus-b
1. "open the three strands to at least 3 mm, or cut to two passes": cut to two. 3 mm is not possible there: above the hole the lens squeezes everything from 2M to infinity into 2.1 mm.
2. "move the merge off the black ribbon ... with a long visible taper": the red leaves the band at (203, 159), 10 mm from the ring, closes to 2 mm at (216, 137), touches it at (219, 126) and is one line with it by (209, 92), all on clear paper right of the eye.
3. "make them arrive with intent": both tremble at the frame; the 45 mm fade-in is gone.
From the r09/opus-a critic: depth at the crossings without lifting the pen (point 4 above); no abrupt red start: the crescent swells over about 40 mm.

## Pens
- Black: light that comes over the hole (first image), and the horizon as that light path shows it. The frame is the edge of the picture.
- Red: light that went round the hole (second image).

## Cut policy
Black starts on the frame and ends at the pole of the horizon. Red starts on the frame and ends where it closes on itself, on the second image of the horizon's equator. No other end. Earlier passes outside the frame are not drawn.

## True, and chosen
- Exact: all positions, the flux, the free fall inside 6M, the horizon grid. `check.py` tests the new parts: rays shot in space land on the right horizon point to 3e-7; the grid meets the falling line's horizon curve to 3e-6 mm; the red fall has E^2 = 1.0000.
- The red ring is the horizon's equator by light that went round. It lies on the edge of the shadow at the top and up to 0.6M inside it at the bottom.
- Chosen: the winding outside 6M. It is led by eye and its radius is not always falling (black reaches about 31M in front). It is not a gas orbit.
- Chosen: the power 0.72 mutes the real contrast. Wavelength and phase mean nothing; the phase was picked so that no strand runs along the red.
- Drawn, though it would not be seen: the red line under the black bands (kept because you want it always visible). Paper between bands is treated as clear, gas inside 6M too.
- Swings under about 0.85 mm are damped. The last 0.15M of the fall is rounded. The red lies on its own ring for about 60 mm, (219, 126) to (193, 82): that is the merge, and it plots slightly heavier.
- Light travel time is ignored.

## Gate: PASS
2 pens, 2 strokes, 23.9 m, travel 0.1 m, crowded share 0.010 (limit 0.03), hotspot 50 mm at (132.5, 102.5) (limit 55). Tightest turns on the horizon: 0.44 mm, for a short stretch at the upper right.

## Drafts
v1 (kinked crests, red patches between bands), v2 (clean crests, denser horizon, red hidden under the comb for 7.5 mm), v3 (same as final but the red still hidden there), render.png. Layout trials are in `drafts/trials/`. `drafts/final_*.png` are the close-ups of the final.

## Self-score
Hierarchy 9, grid 8, tension 8.5, negative space 8.5, pen craft 9, legibility 8.5, depth 8.5, completeness 9.5, mass and surprise 9. Science: truth 9, encoding 8.5, insight 8.5.

**Weakest points.** The strands fan open at the tip of the comb (90-110, 60-85), so the loudest place is paler than its flanks. Under the comb the red runs at a shallow angle to the strands and is the hardest stretch to follow; if the two pens are misaligned by more than about 0.1 mm it will look busier there. The lower left corner is bare paper, on purpose, but it is the emptiest part of the sheet.
