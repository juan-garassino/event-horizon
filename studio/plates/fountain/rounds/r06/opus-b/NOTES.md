# Fountain r06 / opus-b: "The drop"

Positions are mm on the A4 sheet from the top left.

## Concept
The surface we draw light on does not stop at the horizon. Its exact shape, r = 2 + z|z|/8, is Flamm's flare outside, stands vertical at r = 2, and
closes in a point at r = 0. Seen from BELOW, in perspective, space is a ceiling from which one heavy drop hangs. A lamp at r = 2.1 (175, 44) flashes
once: black light spills over the lip, turns blue where it crosses r = 2, and runs down the drop to the singularity at (184, 189). Red light gets
away across the ceiling to the frame.

New against r01 to r05: those show a hole (a bare oval, or a cut-open nest of shells round it). Here there is no hole: the inside is a solid body, in
front of everything else. New eye (below, 52 degrees), new surface (`spike.py`), new balance: drop on the right, open red on the left.

## Owner notes
- "whats inside the white?" / "whasts inside?": there is no white. The inside is the blue body: the same rays, still falling, to a point.
- "horizon is too sharp of a cut": no outline and no stopped ink at r = 2. Each ray crosses in one sweep and only the pen changes, along
  (175, 50) - (212, 39) - (268, 80).
- "lines are dense but its pretty ok. maybe just a bit less dense": 31.4 m and 514 strokes. r04/opus-b had 46.8 m and 1098, r05/opus-a 53.1 m and 1262.
- "the previous was really good, this one a bit less" (r04/opus-b): kept from it are the black mane curling out of the lamp, the red fan, and the light that
  goes on inside. Its nested shells are not here; the other line carries those.
- "seem to be repeated": different object, viewpoint, crop and mass.
- "full representations please and cut the lines with intention": see the cut policy.
- Mass, depth, 3D, almost no text: one large body hides the ceiling behind it; no text.
- "time space curvature and singularity": the curved surface, the horizon and r = 0 are the drawing itself.

## Truth
- Rays: u'' + u = 3u^2 from a static lamp, 1280 equal steps of launch angle, never topped up. Pale and dark follow how the light spreads, apart from the
  halving steps described below.
- Inside r = 2 the vertical direction is a time, so the surface lives in Minkowski space there and is drawn as if Euclidean. This is a declared chart: nobody
  outside sees the drop. The cone at its tip is 45 degrees.
- Checks (`through.py`, run this round): rays against an independent integration through r = 2, relative error 2e-5; angle swept inside, 2e-7; lengths on
  the surface against the metric, 4e-7. Rim of the drop: normal square to the sight line to 3e-15. Hidden-line test: same answer with 260 and 4000 samples.

## Pens
Black: light that falls in, outside r = 2. Blue: the same light inside. Red: light that escapes. The rim, where the surface turns edge-on, is drawn in the
pen of the part it bounds.

## Cut policy
A line ends at the frame or behind the drop. Declared exceptions:
1. **Pen limit.** Where rays come closer than 0.51 mm (red near the lamp 0.75), every second one waits: at the lamp, along the rim, near r = 0.
   This makes the scalloped steps of tone. It is the pen's rule, not light. Few lines are drawn all the way to the point.
2. **First light.** A falling ray is followed until it meets its mirror twin on the far side of the hole. That meeting line shows as a thin strip just inside
   the right rim, (271, 102) to (185, 188); blue lines end on it. In the physics they go on to r = 0.
3. **Second lap.** 10 of 232 red rays wind more than 0.7 of a turn; they are left out whole.
By count on the SVG, every line end is on the frame or within 1.3 mm of another line; none is in open paper.

The few red lines that cross others at lower right (235-282, 113-195) are real: light that went round the hole the other way.

## Gate
PASS. 3 pens, 514 strokes, 31.4 m ink, 2.6 m travel, crowded_share 0.005, hotspot 54 mm at (172, 47) (limit 55), page_used 0.98.

## Known flaws
- The hotspot has almost no margin: the small black lobe left of the lamp (166-174, 45-60) is seen edge-on and is tight.
- The scallop steps in the blue can be read as petals; the whole can be read as a seed or a shell before it is read as space.
- A small white wedge between black and red at the right frame (272-282, 90-104), where the omitted second-lap rays would be.
- The crossing lines at lower right are few enough to look accidental.

## Drafts
v1: 800 rays, paler red, tiny hooks at the frame (fixed). `explore.py`: viewpoint previews. About 20 scratch settings were tried outside this folder:
lamp angles, the drop at left, and red rays ended at the meeting line, which made false corners.

## Self-score
Hierarchy 9, grid 8, tension 9, negative space 8, pen craft 8, concept 8, depth 9, completeness 8, mass and surprise 9 (average 8.4).
Science: truth 9, encoding 8, insight 8.
