# Wound Spokes, r05 opus-b: ZEBRA

## Concept
Broad straight stripes, all the same painted width, are laid across the whole disk of gas. Then we wait 88M. Orbit winds the stripes round the hole, and the camera, 71 degrees from the pole and close in (page 34M wide), sees them through bent, late light. Dark ruled stripes alternate with bare paper stripes, so the paper itself is wound too. Far from the hole the stripes are still nearly straight.

- **Stroke:** each line was painted straight, parallel to all the others. On the sheet it is the set of seen points whose gas, run back by the brief's law with the light delay, sat at one fixed distance from the centre line.
- **Blue:** the one stripe painted through the hole. Every blue line has already lost its middle to the horizon, so it is now two pieces, each running from the frame into the hole. Every black line is whole and still in orbit. The code decides the pen from this fact.
- **Hole:** level chords filling the image of the horizon. The dark means "no light from here".
- **Pens:** two (black, blue). A red centre line was tried; it muddied the blue and was dropped.

The interrupted draft in this folder (`drafts/v1.png`) was two coloured halves. Line A's draft has the same idea, so I left it for stripes.

## Owner notes, one by one
- **"getting in a really nice direction but we need more"** (r03/fable): the liked idea, straight parallel lines wound by the hole, stays. More: 31 m of ink against 7 to 11 m, bands with weight, about 0.8 turn at 6M and 1.3 at the horizon.
- **"is missing something but going in a good direction"** (r03/opus): the missing centre is now a solid dark hole right of the middle, with blue visibly pouring into it from the top right and from below.
- **"okish. maybe blue?"** (r02/fable): the blue stripe. It comes in from the right edge at the top, goes over the hole, down the left, under it, and in. Its other half comes in from the left edge at the bottom.
- **r04 thumbs down:** no rings in the eye (level chords only), no hoop across the body, no sheet sculpture, no post. The camera's view of the whirl is back.
- **"we are not breaking the wall of creativity"**: op-art stripes instead of thin even arms. The paper stripes are shapes in their own right.
- **"full representations please and cut the lines with intention"**: see the cut policy; checked by script, 0 ends in mid-air.
- **Mass, depth, poster, no text:** darkest corners top left and bottom right, open paper stripe at the left, no lettering. The bands squeeze under the hole and open above it, which gives the tilt.
- **"dont go far from the science"**: nothing is invented or bent for looks; see checks.

**Different from the liked plates and line A:** bands and voids instead of an even field of lines, a lower camera (71 degrees against 60 to 66), two pens, a dark hole instead of a bare eye.

## Cut policy
A gas line ends at the page frame or at the horizon (r = 2.05M), nowhere else. `drafts/ends.py` on the final SVG: 148 black strokes, 296 ends, all on the frame; 16 blue strokes, 16 ends on the frame and 16 at the horizon. The hole's chords end at the horizon's edge. No masks, no spacing trick, no lifted strokes. The needle-like turns are folds: the line continues back.

## Checks
- `drafts/check.py`: gas carried forward by its equations of motion lands on its own seen line, worst error 0.003M (0.02 mm) over the sampled cases.
- Paint now at the horizon started at 5.6 to 5.7M. Blue lines were painted within 2.9M of the centre line and black ones beyond 7.3M, so the two pens mean what they say. The boundary lies in the bare stripe.

## Gate
PASS. 2 pens, 232 strokes, 31.2 m ink, 19.4 m travel, crowded 2.5% (limit 3%), hotspot 51 mm (limit 55), on page.

## Drafts
- `v1.png`: the interrupted draft (two halves).
- `v2.png`: first full stripes render. A lone needle fold floated over the eye, and four black lines were cut in two on the far side by a joining bug.
- `v3.png`: same as the final `render.png`. Fold gone, bug fixed, blue ruled finer.

## Honest weak points
- Line spacing inside a stripe is my choice, not physics: it is a function of the painted distance only, set so the tightest place stays plottable. Stripes near the hole are therefore ruled more openly than those far out, so the first black stripe is lighter than the corners.
- The central stripe has one line more than that rule gives.
- Some strokes in the bottom right corner are only 2 to 9 mm long, where the frame clips the last stripe.
- Blue runs near the minimum spacing just under the hole and may plot as a solid dark band there.
- Departures from the brief: stripes instead of 14 to 16 radial spokes, no red spoke, hatched hole instead of a bare eye, r03/opus's smooth join of the gas law at 6M.
- No ghost image: the disk is opaque, as the brief declares.

## Self-score
Hierarchy 9, grid 8, tension 8.5, negative space 9, craft 8.5, legibility 9, depth 8.5, completeness 9, mass and surprise 9 (average 8.7). Science: truth 9, encoding 8.5, insight 8.5.
