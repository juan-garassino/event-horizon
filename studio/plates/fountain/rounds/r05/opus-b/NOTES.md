# Fountain, round 5, opus-b: "Down the throat", finished

Positions are mm on the A4 sheet from the top left.

## The owner's vote on this folder
At 01:44, when `render.png` was still v1, the owner voted **up** and wrote: "the previous was really good, this one a bit less". The previous is
r04/opus-b. v1 to v4 had fewer folds and a flatter view than r04. The plate now has r04's view and folds back, with the clean line work of this round.
The vote and note do not cover the present render.

## Kept from the anchor (r04/opus-b)
The eye 26 degrees in front of the lamp, the scale (117 mm per unit), the roll, the lamp at (156, 103), the hole at (118, 176), sheets of light every 5.45
degrees of launch angle, two pens, no text, the mass (46.7 m; it was 46.8).

**Changed.** All line work. The plane of the cut is now filled with its own rays wherever we do not look into a hollow. Nine sheets are seen through the hollows.
Red is one flat fan. Lines part from one another like branches instead of starting in open paper.

## What is inside the hole, and why it is true
The same light, still falling. Rays follow u'' + u = 3u^2, which is regular at r = 2. The page radius is e^x / 2 with r = 1 + cosh x outside and
r = 1 + cos x inside, the continuation x -> ix. Every ray meets r = 2 head on and then swings aside; inside, no ray leans more than 45 degrees
from straight in, because r is a time there. r = 0 is the bare ring, 2.5 mm in radius, at (118, 176): nothing goes on from it.

Checks (`through.py`, run again this round): r(phi) against an independent integration through r = 2, relative error 2e-5; angle swept inside
against a quadrature, 2e-7; no corner at the horizon; rays do not cross before the axis behind the hole.

**The horizon** has no outline and no ray stops there. Two things change at r = 2: the rays swing, and they may stand closer (0.455 mm of room
instead of 0.78 outside), so new rays part from the old ones and the tone drops. The dark bowl runs (65, 150) - (90, 125) - (140, 127) - (175, 175).

## Owner notes
- "horizon is too sharp of a cut": now a soft change of tone with every line running on. See (85-150, 120-150).
- "whats inside?": the mane itself, down to r = 0.
- "full representations please and cut the lines with intention": see the cut policy; all four corners are now filled.
- "dont go far from the science": only light rays, plus the outline where a sheet turns edge-on.
- Red fan: no rungs, no wedges. All 184 red strokes end on the frame.

## Critic mandates (r04, opus-b)
1. "Lower left: replace the hatch with the true rays": done. At (15-108, 150-195) the outer mane rays bend right and run to the hole or leave by the
   bottom frame; the mane has no lower edge any more.
2. "Under the hole: remove the V corners. Carry one family whole across the axis ... tuck the other behind it": done. The light from the right passes
   in front, from the ring down to (111, 195); the light from the left ends on its edge.
3. "Red hatches: take them out. Fill both areas with the fan's own missing outermost rays": done. Red is one flat fan in the plane of the cut, up to
   the cone's edge at 32.68 degrees.

From opus-a I took the flat red fan. Its critic asked for rays that "split off like a branch"; that is used everywhere. Its blue inside was not taken:
it makes a crisp disc again and it is lighter than the mane. No critic mandate conflicts with the owner this time.

## Pens
Black: light that falls in. Red: light that escapes. The same everywhere on the sheet.

## Cut policy
A line ends on the frame, at the lamp, on the ring r = 0, or on the edge of a nearer sheet. One declared exception, the pen's limit: where rays stand
too close to separate, one of them waits and parts from its neighbour when there is room. Counted on the SVG (`drafts/ends.py`), of 1676 line ends:
328 on the frame, 46 at the lamp, 23 at r = 0, 1276 touching another line, 3 loose, each 0.46 mm from a neighbour just under the ring.

**Declared distortion.** Of the line ends that touch another line, 696 are eased out of their neighbour over a few mm. In that stretch the line is off its true path:
0.44 mm on average, 0.80 at the 95th percentile, 1.11 at most. After it, the line is exactly the ray.

So most captured rays merge with a neighbour before r = 0; there is room for only about 23 at the ring.

## Gate
PASS. 46.7 m of ink (31.6 black, 14.8 red), 838 strokes, 2 pens, crowded_share 0.020, hotspot 49 mm at (142, 167), travel 3.6 m.
Ink is above the 15 to 40 m aim on purpose: the owner asked not to lose mass.

## Weak points
- Density steps by halving. In the red it shows as finer bundles near (220-282, 18-55) and a soft arc about 45 mm from the lamp.
- Inside, the halving gives two inner "flames" at (110-140, 140-165). That is the pen's rule, not light.
- A white teardrop at (119, 173) with one straight ray in it. It is the real parting of rays about the one aimed straight in; the finer rays that would
  fill it are too short to draw.
- A dark patch at (65-88, 150-165), just inside r = 2 on the left, ends in a row of merging rays. It is the same halving.
- A slim bare crescent at (118-126, 181-183), under the ring, where the front lips crowd.
- The bowl is a tone, not a contour: someone who has not been told may read it as a fold before a horizon.

## Drafts
More than the three re-renders the brief allows, because the owner's note came during the round. All are kept, each with its `vN_weld.py` (copy it to `weld.py` to run it).
v1: the version the owner voted on (gate FAIL, crowded). v2: edges cleaned, PASS. v3: darker hole, fuller red. v4: corners filled; five wide folds, eye at 18 degrees.
v5: r04's folds and view back, with a white slit above the ring, closed in the final render. Trial renders: a1 to a3 (tone), b1 (as r04, lower left still a hanging sheet), b2 (25 percent
wider folds, defects under the ring), b3 (as final, with a clot under the ring).

## Self-score
Hierarchy 8.5, grid 9, tension 8.5, negative space 7.5, pen craft 8.5, concept 8.5, depth 8.5, completeness 8.5, mass and surprise 9 (average 8.5).
Science: truth 8.5 (the easing costs half a point), encoding 8, insight 8.
