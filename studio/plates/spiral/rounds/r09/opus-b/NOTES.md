# Spiral, round 9, line opus-b: "The comb"

**Concept.** Two pen strokes. The camera is rolled the other way from the thumbs-up plates, so the bright, approaching side stands up at the upper left and the disk slides down to the lower right. The black line enters at the right edge, sweeps over the top, and grows from a 7 mm hem into a 27 mm comb beside the hole. Then it goes silent and falls in. The red line, light that went round the hole, hangs below as one crescent.

**New idea: one loudness scale for the whole sheet.** Crest length in mm = 27 x (F/Fmax)^0.85, with F the observed flux. The same rule holds for both pens, every turn and every direction. Earlier rounds let the lane width or the lens decide the size. Here an equal length means equal light, so the ribbon grows inward by itself: about 7, 14, 27 mm on the left, about 2 mm on the right.

**Settings.** 74 degrees, roll -28, 7.7 mm per M, hole's centre at (180, 119). Positions below are mm from the top left.

## Owner notes, one by one
- "this direction but much better" (r07/opus-a): its clarity is kept (one black, one red, open paper between lanes); the ink goes from 8.0 to 18.5 m, and the comb at (97-124, 60-95) dominates.
- "this is getteig really somewhere" (r07/opus-b): the ribbon mass is kept, and it now peaks next to the hole instead of on the outermost turn.
- "the red and balck shoudl be always visible not the black coversin the red? why it cuts?": no line hides another. Red is whole through its crossings at (113-134, 100-130) and (188-210, 145-170).
- "both shouydl be more continues like one line drawing": the SVG holds 2 strokes, one per pen.
- "the red is cut": red runs from the bottom frame (220, 195) to its own horizon image without a lift.
- "the black is not super continues we it gets to the horizon": the trembling dies at about (210, 147), the line makes a wide still turn, then slides along the horizon curve at (208, 102). No wedge, no spur.
- "the lines start to much out of nowhere": black starts at the right frame (282, 98), red at the bottom frame (220, 195). Both enter as still lines, and black's trembling grows over 45 mm.
- "red and black are not both visible, if we get to too many lines": few turns (black three trembling turns, red one). The exporter's line removal is off.
- "its missing the bottom partt!": the red crescent is complete at the bottom, (104-195, 120-160), and the black front lanes are whole.
- "full representations, cut the lines with intention": see the cut policy.
- Red must not clot over the hole: three thin passes over the top at (180, 77-80), roughly 1 mm apart, with paper between them.
- "mass, depth, almost no text", "dont go far from the science": wide comb against bare hole and bare lower left; no text; exact light paths.

## Critics of round 8
- a1/b3, red tangled in black: red now swings under about 2.5 mm where it crosses on the left. At (195, 168) a short patch of red wave still lies over black wave.
- a2/b1, red bundle: three passes instead of four.
- a3/b2, loudness: single scale; right tips calm; front and back equal at equal radius.
- b3, alternating crests: gone. Crest directions are smoothed round the tips, so the strands fan evenly.
- b1 also asked for the red to end on the BLACK horizon curve. Not done: that would be false. The second image has its own, larger horizon image, and the red ends there.

## Cut policy
A line starts at the page frame (15 mm margin) and ends where it closes on its own image of r = 2. There is no other end. Earlier passes of the threads outside the frame are not drawn.

## True, and chosen
- Every point of the centre lines is an exact photon path (`data/physics.py`): black is image order 0, red order 1. Inside 6M both are free fall, rounded over 0.15M at the horizon.
- The winding outside 6M is chosen for the pen and is not a gas orbit. Black is wound eccentrically: its radius is larger toward the bright side and is not strictly falling. Red drops steeply from about 40M to 12M so that it is quiet where it crosses black and loud only at the bottom.
- Black and red are two threads on one disk, not one thread seen twice.
- Crests under about 0.85 mm are damped to a still line, and the first 45 mm of black is damped at the frame. The exponent 0.85 slightly compresses the contrast.
- Crests are drawn on the page, not displaced in the disk. Near the tips they lean from the line's normal. Wavelength means nothing; it opens a little at the tips to keep strands apart.
- The disk is drawn transparent, because the owner wants both lines visible. Light travel time is ignored.

## Gate: PASS
2 pens, 2 strokes, 18.5 m of ink, travel 0.1 m, crowded share 0.027 (limit 0.03), hotspot 53 mm at (142.5, 112.5) (limit 55). The margins are thin.

## Drafts
v1 (gate FAIL, 0.060 and 62 mm), v2 (PASS, spur at the landing), v3 (FAIL, 0.032), then render.png. Low-resolution layout trials before v1 were made in a scratch folder.

## Self-score
Hierarchy 9, grid 7.5, tension 9, negative space 8.5, pen craft 8, legibility 8.5, depth 8, completeness 9, mass and surprise 9. Science: truth 8.5, encoding 8.5, insight 8.5.

**Weakest points.** The strands are slightly more open at the tip of the comb, so the brightest spot is not the darkest tone. Crest ends look pointed close up, because the renderer samples every 0.5 mm. The red is light against the black (1.5 m against 17 m). The red patch at (195, 168) is busy.
