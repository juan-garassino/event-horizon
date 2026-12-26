# Fountain r04 / opus-a: "Poured"

Anchor: `rounds/r03/fable`. Positions are mm on the A4 sheet, from the top left.

## Kept from the anchor
The view (same camera, roll and scale), the lamp at r = 2.1 near (156, 105), the hole low left at (118, 176), the nest of shells in equal
steps of launch angle, cut open by one plane, the black mane on the left, the plume on the right and the red fan to the frame.

## Changed
- The ball and its outline are gone. The captured light is drawn on through r = 2.
- The shells are followed to infinity. The anchor cut them at r = 50, and that rim is what made its torn red wedge and its rungs.
- The red is now one flat fan in the plane of the cut, not overlapping petals. This costs some depth in the red half.
  `drafts/x6.png` is an earlier test with layered red shells.

## What is inside the hole, and why it is true
The same rays, after they cross r = 2, on their way to r = 0.

- One chart covers both sides (`through.py`). Outside, r = 1 + cosh x; inside, r = 1 + cos x; radius on paper = e^x / 2. The inside is the
  analytic continuation of the outside.
- Outside, a radial step against an angular step on paper is the ratio of proper lengths. Inside, r is a time: the same step is proper time
  against proper length round the hole. So 45 degrees is the light cone there, and no ray leans more than that.
- The dip at the horizon is real in this chart: every ray meets r = 2 head on, then swings out to 45 degrees at r = 0.
- r = 0 is a circle of 2.5 mm radius at (118, 176), left white: the chart ends there. The V marks just below it are rays meeting their
  mirror twins on the axis behind the hole, not hits on r = 0.
- The inside is a declared choice of coordinates. Nobody outside can see it; the outside is drawn in the same chart, not as a camera view.

Checks (run `through.py`): the chart matches proper length and proper time by quadrature (< 1e-7). The rays agree with an independent affine
geodesic in ingoing Eddington-Finkelstein coordinates to 2.0e-04 rad. Lean at r = 2 is at most 0.14 degrees, greatest lean inside 45.0.

## The pens
- Black: light that falls in, still outside r = 2.
- Blue: the same light after it has crossed r = 2.
- Red: light that gets away.

## The owner's notes
- "horizon is too sharp of a cut" / "i thin the sharp cut needs to be rethink": there is no outline and no edge where ink stops. At r = 2
  the pen changes and the lines may sit closer (0.47 mm of room instead of 0.79). No ray stops on the horizon. Look along the upper rim,
  (95-172, 122-175). The change of colour is still a clear boundary. If it is still too sharp, `drafts/alt_black.png` is the same drawing
  with the inside in black: there the horizon shows only as a swing in the lines and a darker tone (`FT_INSIDE=black` makes it).
- "whasts inside?": the light, still falling, and the small white ring where the chart ends.
- "full representations please and cut the lines with intention": every red line reaches the frame. See the cut policy for the captured light.
- "dont go far from the science neither! is about time space curvature and singularity": one exact chart from the frame to r = 0, checked.

## The critic's mandates
1. "Clear the two ladders": done. Both gaps (190-282, 60-82) and (132-157, 15-64) are now part of one even fan.
2. "Resolve the torn red wedge at upper right": done. 191 of 191 red strokes end on the frame. New rays still begin in steps, which show as
   arcs of line starts across the fan, for example (125-215, 50-100).
3. "Make the horizon a perfect edge": not followed. The owner asked for the opposite, so the edge is gone. The stubs and short sheets it names
   went with it.

## Cut policy
A ray is drawn while there is room for the pen, and dropped when it gets too close to its neighbours. Counted on the final SVG with
`drafts/ends.py`:

| pen | ends on the frame | ends on another line, or changes pen | ends at r = 0 | ends beside a neighbour (< 1.7 mm) |
|---|---|---|---|---|
| black (681) | 200 | 422 | - | 59 |
| blue (344) | 0 | 18 | 20 | 306 |
| red (191) | 191 | 0 | - | 0 |

So the checklist's "every line ends at the frame, the singularity or an occluder" is NOT met strictly. Every captured ray does go to r = 0 in the
physics, but only 20 blue strokes are drawn all the way: at a 2.5 mm ring there is no room for more. The other blue lines thin out on the
way in. Likewise most lines begin beside a neighbour, not at the lamp. No line ends in open paper by this count, but the count does not
catch small groups of lines that float together (below).

## Gate
PASS. 3 pens, 1216 strokes, 48.6 m of ink, 71.8 m of travel, crowded share 0.019, hotspot 53 mm at (107.5, 157.5) against a limit of 55,
page used 1.0. The ink is above the 15 to 40 m asked for. I kept it because the owner wants mass; the anchor has 45.1 m.

## Known flaws
- White windows between the folds at (78-92, 140-165) and (142-168, 172-192), with small floating groups of black hatching at about
  (88, 158) and (149, 191), and two loose black arcs at (95, 144).
- A small black hook at (153, 178).
- Tone steps ("flames") inside the blue, where lines double. They come from the spacing rule, not from the light.
- A few tight pairs at upper left (26-62, 54-58), and 71 strokes under 5 mm, 13 of them under 3 mm.

## Renders
v1, v2, v3 and the final one (three re-renders). `drafts/x1` to `x11` and `alt_black` are extra test renders made into drafts. v2 had holes in the
stream, so its rules were relaxed.

## Self-score
Hierarchy 8, grid 8, tension 8, negative space 6, craft 7, concept 8, depth 7, completeness 6, mass 8: average 7.3.
Truth 9, encoding 7 (line density is partly spacing, not only equal steps of angle), legibility 7.
By the rubric this is still a FAIL, on completeness, negative space, encoding and legibility. It is better than the anchor on the horizon and
the red fan, which were the two things asked for.
