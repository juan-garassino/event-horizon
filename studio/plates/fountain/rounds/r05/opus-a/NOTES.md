# Fountain r05 / opus-a: "Poured", finished

Anchor: `rounds/r04/opus-a` (view of `r03/fable`). Positions are mm on the A4 sheet from the top left.

## READ FIRST: the owner's vote is on v1, not on this render
`vote.txt` (up) and `feedback.md` ("lines are dense but its preetty ok. maybe just a bit less dense") were saved at 01:43. At that time
`render.png` was `drafts/v1.png`. I saw the note only after the last allowed re-render. **render.png (v4) does not answer it:** it has
53.1 m of ink, v1 had 51.4 m. v4 mends white holes and loose ends in v1. The next step is v4 with more room between the lines: `C_OUT`,
`C_IN`, `C_RED` at the top of `piece.py` (now 0.95, 0.57, 0.78 mm; v1 had 0.95, 0.74, 0.85), or fewer red rays (`NFAN`). Not tried yet.

## Kept from the anchor
Camera, roll, scale, lamp (156, 105), hole (118, 176), the nest of light shells cut open, black mane, red fan, three pens, and the chart
that carries the rays through r = 2 (`through.py`).

## What is inside the hole, and why it is true
The same rays, after they cross r = 2, on their way to r = 0.
- One chart for both sides: r = 1 + cosh x outside, r = 1 + cos x inside, radius on paper e^x / 2. Outside, all angles are true. Inside, r is a
  time and 45 degrees is the light cone, so no ray leans more than that.
- Every ray crosses r = 2 head on, then swings out. That bend is in the chart, not a style.
- r = 0 is the small white ring (radius 2.5 mm) at (118, 176). It is bare because the chart ends there.
- This is a declared choice of coordinates; nobody outside can see it.
- Checks (`through.py`, passed): rays agree with an independent affine geodesic through r = 2 to 2.0e-04 rad; greatest lean inside 45.0 degrees.

## Changed since r04
- One placement law (`flow.py`): rays are added in golden order, so the places where they split off are scattered instead of lying in rows.
- Behind the hole, the light that came round the right lies whole over the light that came round the left and runs on to r = 0.
- Just outside r = 2, the hollow between two shells is closed at one ray of its wall. From there on the cut face is drawn solid. This is a
  drawing choice (rays of in-between launch angles, all true), so that the pour has no holes.
- Room per line falls gradually from R = 0.80 (outside the horizon, R = 0.5) inwards: the pour gets denser with no jump of tone at r = 2.

## Owner notes
- "horizon is too sharp of a cut": no outline, no stopped ink. The pen changes at r = 2 and the lines run on. The change of colour is still
  a clean circle.
- "whats inside?": see above.
- Clean red fan: 216 of 216 red rays end on the frame. No rungs, no torn wedges. See the flaws for the starts.
- "MORE" mass: 53.1 m. The newest note asks for a bit LESS, see the top.

## Critic mandates (r04/opus-a)
1. "Finish the arrival at r = 0": done for the V corners and the false focus at (114, 183.5). One sheet passes in front, the other ends on its
   edge, (106-116, 173-195). 21 blue lines reach the ring; the others merge on the way because there is no room. The short straight ray is
   still a stub at the ring, (119, 174).
2. "Remove the three stepped fronts from the red fan": the rows are gone, but not every loose tip. Starts are scattered over (120-215, 37-105).
   Starting each ray in contact with its neighbour was tried (`drafts/v2.png`) and made one hard front, so I went back.
3. "Make the rim a pure change of pen": done. No blue line begins just inside r = 2 without a black line that leads into it. The black scraps in
   the blue are gone. One pen inside.

From line B: its even, solid pour into the hole. No critic asked for something the owner forbids.

## Pens
- Black: light that falls in, still outside r = 2.
- Blue: the same light after r = 2.
- Red: light that gets away.

## Cut policy
A line ends at the frame, at r = 0, on the edge of a nearer sheet, or where the pen has no room left beside its neighbour. That last case is a
declared exception to "every line ends at the frame, the horizon or an occluder". Counted on the final SVG (`drafts/ends.py`):

| pen | strokes | ends at frame | ends at r = 0 | ends on a line / pen change | ends beside a neighbour < 0.8 mm | farther |
|---|---|---|---|---|---|---|
| black | 723 | 237 | - | 411 | 75 | 0 |
| blue | 323 | 1 | 21 | 34 | 265 | 2 |
| red | 216 | 216 | - | - | - | 0 |

Starts: 213 red, 335 black and 24 blue begin beside a neighbour (< 0.8 mm), 4 black at 0.8 to 1.3 mm. 48 strokes are under 5 mm.

## Gate
PASS. 3 pens, 1262 strokes, 53.1 m ink (aim was 15 to 40), 108 m travel, crowded share 0.006, hotspot 43 mm (limit 55).

## Known flaws
- White slits where a ray was left out: (127, 163-172), (62-68, 148-152), (62-75, 187-193).
- One short blue line inside the black at (71-76, 193).
- White wedges between the red starts, for example (123, 38) and (190, 50).
- Combs of short black lines right of the hole, (177-182, 163-194), read as a second hatch direction. The edge between them is a real ray.
- Line density is partly the pen's spacing rule, not only equal steps of angle.

## Drafts
- v1: the interrupted draft as found; the owner's thumbs up is on this one.
- v2: starts pulled into contact; hard red front, hole at lower left.
- v3: front softened, inside denser; dashes in the blue, white corners.
- v4 = render.png: corners filled (a bug had dropped short lines that run from edge to edge), dashes gone.
- `v1_flow.py` is the `flow.py` of v1; it has not changed since.

## Self-score
Hierarchy 8, grid 8.5, tension 8.5, negative space 7.5, craft 7.5, concept 8.5, depth 8.5, completeness 7, mass 9: average 8.1.
Truth 9, encoding 7.5, legibility 7.5. By the rubric that is just short, on encoding and legibility.
