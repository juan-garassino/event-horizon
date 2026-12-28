# r08 / opus-b: "Falling blocks"

**Concept.** The cubic lattice of space drawn as its cells, not as bars. Big steps of solid cubes, seen in close perspective, fall
into a red horizon. Each ruling of the lattice is exactly one pen line; there is no bar with sides. Depth comes from one
cube hiding the next and from one shaded side. Far from the hole the blocks are nearly square; near it they are pulled into
spikes that all end on the ball.

**Why not rods.** My first draft (drafts/v1.png) was a lattice of round rods: 1945 strokes, still "too many lines", and the other line of this round
was drawing nearly the same thing. I kept its fall law and changed what is drawn.

## The true thing
- The lattice is cubic (2 M cells, blocks of 2 x 2 x 2). Every point is a freely falling clock that started at rest far away. After one
  common clock time it has moved straight inward: r^(3/2) = r0^(3/2) - C, from dr/dT = -sqrt(2/r), the exact Schwarzschild fall in
  Painleve-Gullstrand time (M = 1). The shell now on the horizon began at r0 = 9 M; elapsed time 11.4 M.
- A slice of constant T is exactly Euclidean, so ordinary perspective gives true lengths. The bending on the page is not a lens effect and
  not an ornament: a cell is narrowed by r/r0 and stretched by sqrt(r0/r). That is the tide.
- What it is not: light bending is left out (a drawing of space at one moment, not a photograph), and so is anything inside r = 2.
  The singularity is implied by the lines all aiming at one centre. It is not drawn.
- Declared choices: which blocks are removed so that we can see in (steps a + b + c <= bowl), the viewpoint (22 M away), and which side is shaded.
- Checked: the closed formula against a scipy integration of the fall for 60 starting radii (throwaway script, no repo test):
  largest difference below 1e-8 M.

## Owner notes, one by one
- "interesting direction but can get MUUUUUCH better. too many lines in the structure": an edge that took two to four outlines now takes one.
  The whole structure is 85 pen strokes (8.2 m of 22.3 m). Only one of the three visible sides is hatched; the right half of the sheet is
  mostly bare cells.
- "yes and no" (r07/opus-b): I take the yes as the 3D depth and the no as the fraying and blank zones at the hole. Depth is kept
  (big steps at left and top centre). At the ball every cell runs up to the horizon and closes on it, all the way round.
- "3d space, we need to try to create a 3d grid" / "make it more 3d": cubes, not a sheet: three faces per block, real occlusion, close perspective.
- "the 3dness of the space needs to go to where it is white as well": there is no empty ring round the hole; cells touch the ball on every side.
  White on this sheet is always the face of a cube.
- "no blue scribble": two pens, black and red. No second image.
- "not breaking the wall of creativity": solid space carved like a quarry, then dropped. No earlier round has it.
- "full representations please and cut the lines with intention": see the cut policy.
- "mass, depth, 3D, poster-like, almost no text": dark stepped mass at left, open right, one red ball right of centre, no text.
- "dont go far from the science ... time space curvature and singularity": space falling at the exact rate, at one instant of clock time.

## Cut policy
A line ends at the page frame, on the horizon, at a corner or edge where its cube face closes, or behind a cube in front. Occlusion is analytic:
the sight line is walked in the fallen space and carried back to the lattice. Hatch lines run a whole cell face, from edge to edge, never
part of it; a face too narrow for them gets fewer lines, not broken ones. Measured on render.svg: every one of the 1516 stroke
ends is on the frame or touches another line, except one that stops 0.2 mm short of the frame (page mm 281.8, 54.4).
The red circles are true parallels of r = 2; one that would only graze the ball's outline may be left out.

## Gate
PASS: crowded 2.7% (limit 3), hotspot 44 mm (55), 758 strokes (1500), 22.3 m ink, 27.2 m travel, 2 pens. Renders in a few seconds.

## Drafts
v1 rods (gate FAIL); v2 single-cell steps, clean but flat; v3 bigger blocks with relief (crowding FAIL). Relief and viewpoint were chosen from three
sets of small previews that were not kept. Final: wider hatch, red circles respaced.

## Self-score
Hierarchy 9, grid 8, tension 8, negative space 8, craft 8, concept 8, depth 8, completeness 9, mass and surprise 9: average 8.3.
Science: truth 9, encoding 8, insight 8.
Weak points: it is solid, so you cannot look through it as you could through the r07 bars; if the owner wants the open scaffold, that is a real loss.
At upper right the big bare faces read flatter than the left. The crowding margin is thin. Red circles still bunch at the ball's right edge.
