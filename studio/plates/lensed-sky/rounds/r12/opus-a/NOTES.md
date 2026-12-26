# Lensed sky, r12, opus-a: "The striped sky"

Built on r11/opus-a. Same view, hole, ring, ruled ball and mass. The colour rule is new.

## Concept
The sky is ruled with 324 circles about one axis and dyed in 18 bands of 10 degrees: blue, red, black, blue, red, black, from the pole at lower left to the opposite pole. **Pen = which part of the sky a line comes from.** A band keeps its pen in every image. So the wide stripes that sweep past the hole come back inside the Einstein ring, mirrored and squeezed. Read outward from the blue eye at lower left: blue, red, black, blue, red. Read outward from the smallest blue loop at upper right: blue, red, black, blue, red. Same five bands, seen twice. Both skies meet the empty Einstein ring in the same band, red.

This refines "which hemisphere of the sky" to 18 zones. Two halves do not work here: nearly everything seen directly lies in one half, so the outer field would have been one colour. Image order is now read from position (outside the ring, inside the ring), not from the pen.

## Owner notes
- "really good, i would say more play of colors": all three pens now run through every part of the sheet. The outer field, all black in r11 and mostly black in every earlier round, is broad red, black and blue stripes to all four edges; the loops round the hole change pen one by one; the ball inside alternates in pairs. Ink: red 13.9 m, blue 12.0 m, black 11.2 m.
- "really good" (keep): composition, hole at the page centre, 84.4 mm ring, observer at 11 M, ball and its second image, 37 m of ink. The axis moved by 0.2 degrees.
- "seem to be repeated": no earlier candidate colours the outer sky in bands. The line geometry is deliberately close to r11; the difference is the colour.
- "we are not breaking the wall of creativity": the lens now acts on a coloured pattern, so you can follow a stripe and find it again on the other side.
- "full representations please and cut the lines with intention": see the cut policy.
- "whats inside": the horizon, ruled and dyed by the same rule about the same axis (x 100 to 197, y 56 to 154 mm).
- "whats outside": the direct sky, to the frame on all four sides.
- "horizon is too sharp of a cut": no outline disc; loops tighten from both sides.
- "dont go far from the science": every stroke is one computed circle, true scale, no stretch.
- Mass, depth, poster, almost no text: no text at all.

## Critic mandates on r11
1. Unclot the red collar: the second sky is now every 18th circle (was 16th), exactly one per band. Crowded share 0.030 to 0.025. The upper right of the collar, about (190, 78), is still tight.
2. More circles in the horizon's second image: tried at steps of 54, 72 and 36 circles (trials i, j, k). They added collapsed, dash-like loops, and two of the three failed the gate. Kept three loops. The ball could not be denser either (trial m, 0.051).
3. Corner scraps: improved only in part, see weak points.

## Cut policy
Every open stroke ends on the page frame at both ends (measured in render.svg, 0.000 mm off); everything else is closed. No masking, no lifts, no occlusion.

## Ruling
Circles 0.5556 degrees apart. Direct sky: every circle, 18 per band. Second sky: every 18th, one per band. Horizon: every 9th, two per band; its second image every 99th. Third sky: one circle, on the shadow edge. Spacing compares within one image, not between images.

## Checks
`check_plate.py` samples points from the finished SVG and integrates each ray back to the sky or horizon. Worst distance from the nearest ruled circle of that image: direct sky about 0.01 degrees, horizon about 0.05, second sky about 0.1, the rim lines under 2 degrees. It checks position, not the pen; the pen comes from one line of code, `pen(p, k)`.

## Gate
PASS: crowded_share 0.025 (limit 0.03), hotspot 53 mm at (187.5, 72.5) (limit 55), 247 strokes, 3 pens, 37.2 m ink, 3.4 m travel. r11 sat exactly on both limits.

## Weak points
- The hole is less dark than r11's black ball, so it reads more as a coloured globe than as a void.
- Sky and horizon share the same pens. They are told apart by the white gap and the coarser ruling only.
- The horizon has no colours of its own. Dyeing it with the sky's bands is a marking choice, like the ruling.
- At upper right, about (190, 78), lines of different pens run closer than 0.45 mm. Wet inks could mix: let each pen dry.
- A few very short strokes remain at the page corners (shortest 1.2 mm), and one black line runs just inside the right frame edge.

## Drafts
v1: phase 0.75, with a 0.2 mm dot in the top left corner. v2: phase 0.5, still a 0.1 mm dot. Final: phase 0.55, no dot. `drafts/trials/`: sheet1 to sheet4 compare band widths (4.5 to 20 degrees), dithered mixing, a black ball, and pen orders.

## Self-score
Hierarchy 8, grid 8.5, tension 8, negative space 8, craft 8, legibility 8, depth 8, completeness 8.5, mass and surprise 9: average 8.2. Science: truth 9, encoding 8.5, insight 8.
