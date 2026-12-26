# The Fall, round 2, opus: "the fall falls"

**Concept.** The faller's whole sky is drawn against depth, and the drawing descends. The fall axis enters at the upper
left at 25M and drops 21 degrees across the sheet, 72 mm per e-fold of r. Across the axis, distance is signed solid angle,
118 mm x (1 - cos psi) to either side. The chart is only rotated, never stretched, so equal widths across the axis are equal
areas of the view. Each black line is the first image of one ring of the real sky, 36 equal-area steps
(cos sigma = 1 - 2k/36), so line density is real sky per unit of view. Red is light that went round the far side: the
sigma = 180 track at the lip, and sigma = 20. The dark is bare paper: a slit at the left that takes the lower-right corner.

**Cut policy.** Every line is computed from 900M to 0.12M and ends only where the page frame cuts it. The largest
distance from a stroke end to the frame is 0.09 mm. Nothing ends at the lip; no masks, no pen lifting (spacing 0). The
shortest stroke is a 16 mm crop in the top right corner, the next 31 mm.

**New idea.** The fall axis is tilted, and the sheet is a window cut out of the whole sky (ahead, sideways, behind).
- Earlier candidates ran the fall parallel to a page edge, so one frame was a "last radius" that sliced all lines at the
  same moment. Here no frame is a radius or an angle. The red lines meet the frame at 0.64M to 0.73M, at different places.
- The two lips leave through different frames (right and bottom), so a symmetric sky gives an asymmetric sheet.
This departs from Direction B's horizontal axis, one-sided sheet and "top = sideways" frame. Area law, log r, star law and
pen meanings are kept.

**Kept.** From r01/opus: equal-area height, log r, equal-area rings, both sides of the hole, red lip pair. From r01/fable:
the sense of a descent, and full sky on both sides of the mouth. From the brief: all physics (`data/physics.py`).

**Critic's mandates (r01/opus).**
1. *Hold the dark on both sides (raise the axis to 62 mm, keep the 138 mm scale).* Aim followed, recipe changed. The axis is
   tilted instead of raised. The lower lip now stays on the sheet to sheet x = 236 mm (was 204; the recipe predicted 250), the
   upper lip runs to the right frame at y = 89 mm, and the far side is a full mass of lines (was 9). The scale is 118 mm.
2. *Open the knot (40 to 42 rings, pitch at least 0.9 mm, hotspot at most 36 mm).* 36 rings under the same uniform law, no
   local thinning. Hotspot 29 mm, no crowded runs. The tightest pitch is 0.78 mm, short of the 0.9 asked: with 33 rings it
   only reached 0.85 and the tone thinned. It stays above the 0.7 mm house limit.
3. *Separate the red pair.* sigma 45 replaced by sigma 20, order 1. The pair is never closer than 2.6 mm
   anywhere on the sheet, and 6.6 mm apart at its widest.

**Owner's standing feedback.** No cut lines, stubs or invisible rim: lines cross the sheet and leave it. There is no
feedback.md for this plate yet.

**Checks.** Lip 17.32, 42.10 and 62.79 deg at 10M, 2M and 0.5M, as in the brief. The drawn lip read back from the SVG is
8.8 to 8.9 deg at 25M (true edge 8.9 at 24M). Nothing is marked at 2M or 3M.

**Gate.** PASS: crowded 0.0 percent, hotspot 29 mm at (277.5, 77.5), 60 strokes, 11.1 m ink, 0.5 m travel, 2 pens, page
used 0.74.

**Drafts.** v1 (22 deg, 34 rings, 78 mm per e-fold): lips almost straight, it read as a perspective wedge. render.png is v2:
shorter depth scale and larger area scale, so the lips flare and the dark is larger.

**Self-score.** Hierarchy 9, grid 8, tension 9, negative space 9, pen craft 9, concept 8, depth 8, completeness 9
(average 8.6). Truth 9, encoding 8, insight 8.
**Weak points.** Flat by construction: depth comes only from converging lines. The tilted scales cannot be read off the page
edges. "Half the sky" is not literal: the last lip angle on the sheet is about 60 degrees, a quarter of the full sky.
