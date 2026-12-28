# r07 / opus-a: "The lattice"

**Concept.** Space is drawn as a solid cubic lattice: square bars (0.8M thick, 7M apart) along X, Y and Z, stacked sheets and the
uprights that join them. One node of the lattice sits on the black hole, so five bars run straight into the hole and end on the
horizon. The camera is close (30M), so there is real perspective, and near bars hide far ones.

**Pens.** Black: bars seen by light that came the short way. Blue: the same bars seen a second time, by light that went the long way
round the hole. Red: the horizon r = 2, ruled with its parallels every 6 degrees. No text.

## The mapping, exactly
- The lattice is straight and square in Schwarzschild coordinates, X = r sin(th) cos(ph) and so on: `X, Y or Z = 7n M`. A declared convention, as in the
  brief. The bars are not bent; only light is.
- Camera: static observer at r = 30M, 30 degrees round from +X and 20 degrees above the XY plane; flat picture plane, 235 mm per unit
  tan(delta), where delta is the angle from the hole that this observer measures: sin(delta) = b sqrt(1 - 2/30) / 30.
- Light: u'' = 3u^2 - u from the camera to each point, swept angle gamma (black) or 2 pi - gamma (blue). Images of still higher
  order lie within a hair of the shadow edge and are left out.
- Hiding: each drawn point's own bent ray is followed back to the camera and tested against the bars, so one bar hides another
  along curved light. `folds()` adds the outlines flat faces get because light bends.
- `forms.Camera` and `HiddenLine` were not used: they are straight-ray and orthographic.
- Block drawn: X from -21M to 0, Y from -49M to 21M, Z from -35M to 35M. It is cut open at the hole's own layer (X = 0) so that nothing stands
  in front of the hole. It is finite: the back can be seen through in a few gaps at upper right.
- Checked: 80 random points (r 2 to 25M, both images) against scipy's adaptive solver, largest page error 0.011 mm; traced ray paths
  against the same solver, 2e-8 in u. This check was a throwaway script. There is no test in the repo, and one is needed before promotion.
- The horizon is a limit: a static observer never receives light from r = 2 itself. Redshift and brightness are not drawn.

## Owner notes, one by one
- "3d space, we need to try to create a 3d grid" (r05/fable, up): the whole sheet is one. Four layers in depth, uprights and
  cross-bars, with perspective, occlusion and shaded side faces.
- "i think the 3dness of the space needs to go to where its white as well" (r05/opus, up): what was a white disc is now the red horizon with
  bars entering it from above, below, left, right and behind. The band round it that r05 left white is mostly filled by the blue second
  image. White that remains: a patch at lower left of the ring (about x 125-145, y 120-140 mm) and the open gaps between bars.
- "i think we need to try to make it more 3d" (r03): thickness, hiding, shading of the faces that look along Y, and near bars about 5 mm wide against far ones of 1-2 mm.
- "we are not breaking the wall of creativity": no earlier round has bars, perspective or a second image of the lattice.
- "full representations please and cut the lines with intention": see below. The lattice fills the page to all four frame edges.
- "dont go far from the science": every line is a bar edge, a face, or the horizon, put where its light arrives.
- Built on r05/opus (hole in front, second image shown, red for the hole's edge) and r05/fable (rulings that end on the horizon, dense field).

## Cut policy
A line ends at the frame, on the horizon, or at the edge of a bar standing in front. Occlusion is an addition to the owner's own list; it is
allowed by STUDIO.md and is what makes the lattice solid. Measured on render.svg: 2984 ends, 199 on the frame, 2782 within 0.5 mm of other ink,
**3 in mid-air** (page mm 113,69 black; 145,136 and 144,136 blue).

Drafting liberties, stated:
- Where lines run closer than about 0.47 mm, the later line is eased onto the earlier one over its last 1.8 mm and stops. Short leftovers (under about 5 to 9 mm) are dropped. This matters most in the blue ring, which is thinned, not complete.
- An end whose hiding edge was too fine to draw is run on along its curve, at most 5 mm, to the next ink. A few such run-ons cross a bar face.
- The shade is three lines per face, left out where they do not fit. It marks which way a face looks, not real light.

## Gate
PASS. crowded 2.5% (limit 3), hotspot 48 mm (limit 55), 1492 strokes (limit 1500), 30.2 m ink, 158.6 m travel, 3 pens, page used 0.97.
Strokes and crowding are both close to their limits. Travel is long because strokes are not ordered for the pen.
Render time 1.7 to 2.6 minutes on the loaded machine, slightly over the two-minute request at worst.

## Drafts
More than the three revisions asked for. v1: lattice with the blue second image, no shade. v2: shaded faces (1662 strokes, gate FAIL). v3: under the stroke limit, many loose ends.
v4: ends landed and fold outlines added. v5: cleaner joins. Final: ends cut exactly at edges and frame.

## Self-score
Hierarchy 8, grid 8, tension 8, negative space 6 (little rest on the page), craft 7, concept 9, depth 9, completeness 8, mass and surprise 9: average 8.0.
Science: truth 9, encoding 8, insight 8. By the rubric this is not a pass, because negative space is below 7.
Weakest points: the blue ring reads as a swirl before it reads as a lattice, though nothing here rotates; the left half is evenly busy.
