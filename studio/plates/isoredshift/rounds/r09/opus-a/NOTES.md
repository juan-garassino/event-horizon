# One skin (isoredshift r09 / opus-a)

**Concept.** r07/opus-b with its two cuts healed. There the view was 1.2 degrees off the disk's edge, so a blade edge sliced the
sheet and about 80 red levels had to squeeze through a slit left of the hole; most were fused. Here the view comes up to 48
degrees from the disk axis (42 above the disk) and the opaque gas is followed down to the horizon. The first thing every ray meets, above and below the hole,
is then one continuous sheet of gas. No blade edge, seam or inner rim is left for a line to stop at.

**New idea.** Choose the view so that the physics removes the cuts. The slit left of the hole opens into a wide red river, and all
68 levels run through it whole. The steps between levels are solved, not guessed: each next level is the nearest one that stays 0.475 mm clear along
its whole length, and the step never shrinks.

## Owner notes, one by one
- *"MOREEEE BUT IS REALLY GOOD"* (r07/opus-b): 68 whole red levels and 15 blue ones, 28.0 m of ink against 25.4 m. The red mass now
  fills the centre (95-150, 60-140 mm from left and top), and the horizon is bigger and darker (45 rings against 19). The field runs to all four sides.
- *"the lines sometimes are too sharp of a cut, but 45% there"* (r07/opus-a): no elbow, seam, fork or stub. Measured on render.svg: 114 open ends, all on
  the frame; the other 74 strokes close. Lines turn as curves where the gas starts to fall (around 90, 75 and 105, 145 mm).
- *"where direct and ghost image meet, the join must be the true one"*: they do not meet on this sheet. Gas down to the horizon covers the
  whole ghost image, so nothing had to be joined. **The price: the lower face (ghost) of r07/opus-b is gone.** The area below the hole is the near side of the disk.
- *Contours must not run into each other*: closest approach on render.svg is 0.47 mm red to red, 0.55 mm blue to blue, 0.48 mm between pens. Nothing is merged,
  moved or trimmed.
- *"full representations please and cut the lines with intention"*: every line closes or leaves by the frame.
- *"not breaking the wall of creativity"; mass, depth, 3D, poster, no text*: a dark globe right of centre, red streaming round it, one calm blue bay at the
  lower left. Head rolled 22 degrees, so nothing sits level. No text.
- *"dont go far from the science"*: the rings of red are light losing energy without limit towards the horizon.

## r08 critiques
- Rim that cut every coloured line, and the straight black line across (opus-a): both gone. Red keeps its pen all the way to the horizon.
- Fused blue bundle and elbows (opus-b): gone, see above. The spacing no longer jumps, because the step never shrinks.
- "Draw no black rings inside": **not followed.** The owner liked r07/opus-b, where the globe carries them. Here they lie only on the horizon, and red ends
  one line-gap before it.

## What is encoded
- Red 1+z > 1, blue 1+z < 1, black line between them 1+z = 1. Same levels for both pens, ln(1+z) from 0.005 to 4.17; steps grow from 0.005 to 0.7.
  Spacing is therefore not an even scale: read nesting, not gap width.
- Black globe: the horizon. Rings are its latitudes every 2 degrees above the disk plane, where each swallowed ray lands. They are not redshift levels.
- Scale 13.02 mm per M, hole at 59 % / 53 % from left / bottom.

## Cut policy
A line ends at the page frame or closes. Nothing else. Red has infinitely many levels at the horizon; the family stops when the next would come closer than
0.475 mm to it.

## Physics and assumptions
- u'' = -u + 3u^2 from the observer. Gas on circular orbits for r >= 6; inside, free fall from r = 6, assumed opaque and still glowing.
- **One change of model:** the start of the fall is softened (`SOFT` in field.py). In the ideal case it bends the contours almost like a corner.
  Pressure in a real disk makes gas drift across r = 6; here at 0.8 % of light speed. The width is my choice, not a computed disk model. Infall speed changes by at most 0.009 and the four-velocity stays exactly normalised.
- Check: random points of the drawn coloured lines, each re-solved with scipy's ODE solver: ln(1+z) varies along a line by 0.001 at most, 9e-5 in the median (smallest
  level step 0.005). Redshift agrees with the package's `redshift_vec` to 8e-5 at r = 10 and 2e-6 at r = 20 (the rest is the drift).

## Gate
PASS: crowded 0.0 % (limit 3), hotspot 53 mm (limit 55), 131 strokes, 28.0 m ink, 9.8 m travel, 3 pens, page used 0.92.

**Drafts.** v1: 66 degrees, 32 levels, too thin. v2: 53 degrees, 53 levels. v3: 52 degrees, hole moved right, hotspot 56 (FAIL). Final: 48 degrees, closer in. A few
other views were test-rendered outside this folder.

## Departures from the brief
48 degrees instead of 80 or 30; gas inside r = 6; a filled centre. The owner's votes on r07 outrank the brief here.

## Honest self-score
Hierarchy 9, grid 8, tension 8.5, negative space 8.5, craft 9, legibility 8, depth 8.5, cuts 9.5, mass and surprise 8.5 (average 8.6).
Science: truth 8.5, encoding 8, insight 8.
**Weak points.** No ghost image. The globe is an egg, less striking than r07's flat-bottomed dome, and its rings can read as a bullseye. The far right is still
open, about 4 to 8 mm between lines, because every red level must also fit through the river. Red and black pack at under 0.5 mm in places, so a wet pen could fill in.
