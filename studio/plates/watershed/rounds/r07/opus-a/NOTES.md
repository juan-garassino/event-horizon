# watershed r07 / opus-a: "The Standing Beam"

## Concept
The same light, aimed straight out, sent from three places. Space is the ground seen from 48 degrees above; height is time.
- **Black**, sent just outside the horizon: bends away and leaves over all four sides of the sheet.
- **Blue**, sent exactly on the horizon (r = 2): goes nowhere. Its lines are straight and upright, for ever.
- **Red**, sent just inside: closes over and shrinks onto r = 0 (the small eye on top).
At the foot, left and right (page 67 and 163 mm, y 155 mm from the top), all three start side by side and part. That is the horizon.

New here: the light that stands still is drawn. Six rounds left it as white paper and the viewer had to guess it.

## Owner notes, one by one
- "we needs to maybe make itmore understandable" (r06/opus-a): three behaviours, three pens, three shapes: bends out, stays straight,
  closes in. Only light aimed straight out is used, so there are no creases, leaning cones or second openings to explain.
- "siii! this BUT BEEEETTER and we are at 90%" (r04/opus-b): kept: the red ringed body closing on an eye, standing in a black sheet of rays seen from above, the
  black lip in front of its foot, full bleed. Changed: the empty white behind the red is now the standing beam.
- "this is better, but can get better" (r03/fable): the red body in a black shell is kept, now with the reason why they part.
- "werid" (r05): no forks, terraces, seams or eye-shaped hole.
- 'seem to be repeated': the upright blue beam and the round, unbent geometry are in no earlier candidate. Nearest relative: r01/fable (down), also a
  dome with an opening sheet, but grey rings, side view, no standing light.
- "i think we are not breaking the wall of creativity": one large image, a beam standing in a burst of light. For the owner to judge.
- "full representations please and cut the lines with intention": black runs whole from lip or beam to the frame; blue runs whole to the top frame. Red has a
  weak point, see below.
- Mass, depth, 3D, poster, no text: 28.9 m of ink; lip hides red, red hides blue, blue hides black; no lettering.
- "dont go far from the science neither! is about time space curvature and singularity": every line is the closed form in `data/physics.py`.
- STUDIO.md, "too sharp of a cut / what's inside / what's outside": the horizon is a family of lines, not an outline; inside is the red light ending at r = 0; outside reaches all four frame sides.

## Cut policy
- Black ends at the frame, at the lip (where the sheet turns over and hides itself), or behind the beam.
- Blue ends at the top frame and behind the red body; its two edge lines end at the lip.
- Red fronts close on themselves, or end near the outline of the body (or the beam's edge) where they turn out of sight, or at the lip.
- Near the red outline a front stops 0.40 mm short of ink already there. Every 8th runs furthest, then every 4th, 2nd, and the rest.

**Known defects, not fixed (the three allowed revisions were used):**
- Low on the red body, the lip splits a front into a left and a right piece and the code keeps only the longer one. Some pieces are missing, so there are
  two uneven white slivers above the lip (about page 80, 160 and 150, 160 mm). Likely fix, not rendered: in the red loop replace `got = [max(got, key=len)]` with
  `got = [p for p in got if len(p) * R / 255 > 4]`, then check the gate again (hotspot is 53 of 55).
- Close up, some red tips on the left and right edges read as short loose strokes.

## Choices, not physics
- Only the far half of the beam is drawn. The near half would stand in front of the red.
- Flashes at T = 0: r = 2.30 (black), 2.00 (blue), 1.99 (red; it reaches r = 0 at T = 17.98). Lines are followed back in time until the lip hides them.
- 1 M of time is drawn as 0.16 of 1 M of length; 24 mm per M across.
- Black rays are not evenly turned: 0.55 to 3 degrees apart, chosen so they do not stack at the foot. So black density is not a measure of brightness.
- Red fronts are evenly spaced on the page (1.3 mm on the near side), not equal ticks of time.
- Blue lines are evenly spread round the circle except at the rim, where they are held 0.62 mm apart or a little less.

## Gate
PASS: 3 pens, 377 strokes, 28.9 m ink, 20.2 m travel, crowded_share 0.015, hotspot 53 of 55 mm, page_used 0.99.

## Drafts
v1: first beam, rays stacked black at the foot (FAIL, hotspot 146). v2: lip and red outline drawn, spacing law, but fronts broken down the middle by a bug.
v3: fronts whole, white halo inside the red outline. Final: halo mostly closed.

## Honest self-score
Hierarchy 9, grid 8.5, tension 7 (off centre, but the figure itself is symmetric), negative space 7 (little quiet paper), craft 7.5, legibility 9,
depth 9, cuts 7.5, mass and surprise 8.5 (average 8.1). Truth 9, encoding 8, insight 8.5.
Risk: cold, it may first read as a dome or a bullet in a tube, and that upward means time is not said on the sheet.
