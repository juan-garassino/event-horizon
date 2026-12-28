# woodblock-wave, round 1 (opus)

**Concept.** One sheet of disk gas trails in from the lower left, passes in front of the hole, swings round the right, is
thrown up behind the hole by light bending, and breaks over it as a crest of claws. The small black disc sits still underneath.

## What is exact and what is chosen
- Exact: every outline is a curve (phi, r) in the disk plane put through the exact lens map at 60 degrees. The hole is the true
  shadow, radius 3 sqrt 3 M, at the same scale. The red crescent is the image-order-1 picture of the same sheet, drawn only
  where its two edges are at least 0.5 mm apart (the rest is thinner than the pen can show).
- Exact direction: the gas moves right to left over the top, so the crest breaks on the approaching side (1+z is 0.85 to 0.93 at
  the claw tips: blueshifted). The sheet is a trailing spiral.
- Kepler: each claw runs ahead of the crest by r^-1.5 x dt. dt (58 to 100 M) and a common 12-degree head start are chosen.
- Chosen by hand: the sheet itself (a gas arm from r = 41M to about r = 13M; its width, tail and where it breaks) and the page tilt
  of 10 degrees. It is not a full uniform disk and not a simulated flow.
- Tone follows flux in order, not in value: at each azimuth checked, line density falls from the back stripe to the inner stripe while
  the computed flux rises (0.8 to 1.9 at the right, 1.4 to 3.8 near the crest, table units). The white foam is on the brighter side.
- Departure from the brief: 60 degrees, not 80. At 80 the sheet flattens into a hat brim and no longer curls like a wave.

## Owner notes
- "lets try with some": Japanese woodblock. Swelling key line, flat Prussian blue stripes, graded wipe, one great curl over one still disc.
- "Balance": heavy blue body on the right against open paper on the left; the claws and the long tail reach into that void from above
  and below; the black disc is the pivot.
- "Proportions": all radii share one scale, 4.02 mm per M. Hole 42 mm across, wave 267 mm: about 1 to 6.4.
- "Meaningful details": the red crescent is the same wave seen twice, by light that went round the hole. No other extra bodies. Spray
  drops were tried (drafts/render_d.png) and removed, because they raised "what are the other bodies?".
- "Not just lines": bokashi in each stripe (0.5 mm at its back edge opening to 1.05 to 1.4 mm); hole at 0.52 mm; key line up to 6 passes.
- "Native boundaries, not trims" / "Too trimmed": the wave is one closed line. Stripes, claw shades and crescent are closed leaves with
  their own tips; nothing meets the frame.
- "No serpentine hatch", no 45-degree hatch: none used. Tone lines run beside one edge of a stripe and end on the other.
- "No offset look": the lines inside a stripe are evenly stepped from its back edge, but end one by one on its front edge, so no nested loops.
  contour_fill is used for the hole only. I wrote a local `flow` instead of flow_fill, which bunched lines on these slanted stripes.
- "Too tangent": stripes, claws, hole and crescent have clear gaps. The tightest is the red crescent's upper tip, about 2.5 mm from the hole.
- "Lone thin lines": no axes, rings or connectors. The inner side of each claw is one pass on purpose, the thin part of a swelling line.
- "More more more": three layers: sheet, crest, second image.
- Boxes: none (new poster, no marks.json).

## Weak points to look at
- The red crescent is true to scale, so it is slim (about 2 mm).
- At high zoom, each extra pass of the key line starts as a small step.

## Gate
PASS: crowded 2.5%, hotspot 53 mm, 150 strokes, 3 pens (blue = gas, red = second image, black = key line and hole). Earlier renders a to f
are in drafts/ (more than the three revisions asked for).
