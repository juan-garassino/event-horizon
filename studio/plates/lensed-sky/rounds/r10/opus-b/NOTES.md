# Lensed sky, r10, opus-b: "The well has a floor"

**Concept.** r09/opus-b's shaft, finished. The heavy black current still pours into a tilted well with the mirrored sky, red, on its far wall and the third sky, blue, at its foot. The well no longer runs out of sight behind its own lip. It has a floor, and on the floor lies the hole itself.

## Kept from the anchor
The tilted well and the oblique camera; depth meaning "how far the light was turned"; the black field to all four frame edges; the pole of the ruling at lower left and the red nest opposite it at upper right; the hole on the sheet's vertical centre line; ruled circles only, no text.

## What is inside the hole, and why it is true
The horizon, ruled with the same circles as the sky.
- A line of sight with impact parameter b < 3 sqrt 3 M never comes back. It lands on the horizon after sweeping Phi_in(b), the integral from 1/ro to 1/2 of du / sqrt(1/b^2 - u^2 + 2u^3). That is 0 for the ray aimed at the centre and grows without limit at the shadow edge.
- So the hole's surface is seen whole, then whole again mirrored, and so on, crowding onto the shadow edge from inside exactly as the skies crowd onto it from outside. It is the mirror of the repeating skies, and not one sky line is inside the shadow.
- Black disc, x 128 to 169, y 101 to 137 mm: the first complete view of the horizon, including its far side. Both its poles are visible, at (154, 115) and (136, 128). Red ring round it: the second view. Blue: the later ones.
- Between the two families lies the photon ring, where light circles for ever. The copies tighten onto it from both sides instead of stopping at an outline.

New physics: `horizon.py`, checked before drawing. Against direct integration of u'' = -u + 3u^2, largest difference 6e-9 rad at 10.57 M. On both sides of the edge, one e-fold closer costs one more radian. The sky's sweep was rechecked at 10.57 M: 2e-6 rad over eight rays up to two full turns.

## One radial map for the whole sheet
rho is the exact stereographic radius in shadow radii. It is drawn at 1 +- x/x0 (+ outside, - inside), with |rho - 1| = x^p / (x^(p-1) + c), p = 3.97, c = 3.33. That is true proportion far away and very nearly a fourth root at the shadow edge, the same law outside and inside.
Depth is h (1 - exp(-delta/tau)), with delta the angle by which the light was turned. Light turned without limit and light that never returns share the lowest level, the floor.

| Border between images | exact radius | drawn plan radius |
|---|---|---|
| sky 1/2 (Einstein ring) | 1.705 | 1.863 |
| sky 2/3 | 1.0201 | 1.301 |
| sky 3/4 | 1.0008 | 1.134 |
| photon ring | 1 | 1 |
| horizon 3/2 | 0.9949 | 0.787 |
| horizon 2/1 | 0.894 | 0.530 |

Order, closure and steady thinning are true. The widths are stretched, and nothing on the sheet says so.

## Pens: how far round the hole the light went
- Black: less than half a turn. First view of the sky outside, first view of the horizon inside.
- Red: half a turn to one turn. Second, mirrored view of either.
- Blue: one turn or more. Third view of the sky, all later views, and the photon ring.

Rulings, all multiples of 15/16 degree: sky 0.9375 black, 7.5 red, 15 blue; horizon 5.625 black, 15 red. From the fourth sky and the third horizon view on, each view is one line, the equator (two outside, three inside, plus the photon ring).

## Owner notes
- "BUT BEEEETTER and we are at 90%": the four changes are the floor, whole loops, a stated map, and no pinched ink at the lip.
- "but whats inside": the horizon, above.
- "whats outside?": the first sky, to all four frame edges.
- "MORE": 35.7 m of ink (anchor 33.7), 12.6 m of it inside the ring in 82 closed loops (anchor 19 closed red and blue loops). Red is ruled at 7.5 degrees, was 9.
- Drama: the far red wall is 45 mm tall on paper against 13 mm for the near one.
- "yes but more centered": ring and floor are centred on x = 148.5 mm; the ring's mid-height is y = 105.
- "i like including the blue": 3.6 m, a complete third sky with both nests.
- "full representations please and cut the lines with intention": see the cut policy.
- "dont go far from the science": curvature is the depth; no sky is invented.

## Critic mandates on r09/opus-b
1. "Clear the centre ... one large blank shadow": not done as written. The owner asks what is inside, so it holds the horizon instead of paper. The later skies that filled the throat are gone.
2. "Put the higher-order skies where they belong ... within about 2%": partly. They are pressed on the photon ring and thin steadily, but under the stated stretch, not at true width.
3. "More complete, closed red loops at one uniform sky step ... no rim cut, no pinched knots at (100, 137) and (197, 137)": done. 23 whole red loops round the well; both knots are gone.

## Cut policy
Measured on render.svg by `check_ends.py`: 151 open strokes, all black, all 302 ends on the page frame (error 0.000 mm); 86 closed loops. Nothing is hidden: `piece.py` checks that the page map never folds on the sheet. No masking, no lifts for spacing, no skipped lines.

## Gate
PASS. crowded_share 0.025 (limit 0.03), hotspot 52 mm at (132.5, 167.5) (limit 55), 237 strokes, 3 pens, 35.7 m ink, 1.5 m travel.

## Weak points
- Showing every loop whole costs some plunge. The anchor's shaft, which hid its near wall, still looks deeper at first glance.
- Red has two steps, 7.5 degrees on the sky and 15 on the horizon. Compare spacing within one ring, not between them.
- The third horizon view is one line, while the third sky is fully ruled: on the inside it is too narrow for the pen.
- The horizon is in the same black as the sky. The pen rule is consistent, but a cold viewer may read the dark disc as more sky.
- Black and red come within 0.38 mm at the upper right of the dark disc. Let the black dry first.
- Shortest corner line 2.6 mm (brief: 8). At this ruling every layout tried leaves short ones.
- The brief says to leave out third and higher images and leave the shadow blank. Both are departures, made for the owner.

## Drafts
v1: first floor, rounder ring, hotspot 57, fail. v2: wider ring and darker floor, pass, but closer to a dish than a pit. v3: the final layout before a 0.2 mm dot in the top right corner was moved out. `drafts/trials/` holds the search scripts and contact sheets; `t12.png` shows deeper wells that fold over their own lip.

## Self-score
Hierarchy 9, grid 8, tension 8, negative space 8, craft 8.5, legibility 8, depth 8.5, completeness 9.5, mass and surprise 9: average 8.5. Science: truth 8.5, encoding 8, insight 8.
