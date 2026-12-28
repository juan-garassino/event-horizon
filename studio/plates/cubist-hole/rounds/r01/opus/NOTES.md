# ALL SIDES AT ONCE, round 1 (opus)

A thin disk is cut into flat pieces. Each piece is drawn as light really shows it from one side, and all of them meet round one
black eye. The eye is the only form left whole, because a Schwarzschild shadow looks the same from every side.
Straight cuts on the disk arrive as bent edges: that bending is the lensing.

| Plane | True view | Tone |
|---|---|---|
| Top left fan ("crown") | 60 deg, from above, rolled -8 | black spokes |
| Top right pane ("right") | 30 deg, from below, rolled 10 | blue orbits |
| Left triangle ("sail") | 60 deg, from below, rolled 20 | blue grains of gas |
| Low disc ("ghost") | 80 deg, ghost image, r = 6 to 150M, rolled -16 | blue orbits |
| Right arch ("brow") | 60 deg, from above, r = 6 to 20.5M, rolled -16 | ochre and black orbits, one blank cell |
| Left fan ("tip") | 60 deg, from above, r = 6 to 20.5M, rolled -16 | ochre spokes |
| Upper left band ("hat") | 80 deg, from above, r = 6 to 17M, rolled -16 | ochre orbits |
| Right blade ("wing") | 80 deg, from above, r = 6 to 27M, rolled -16 | ochre orbits, close |
| Strip across the eye ("lid") | 80 deg, near side of the disk, r = 6 to 19M, rolled -16 | white, five black orbits |

Pens: ochre = the disk's upper face; blue = its underside; black = hole, contours, and cells where two planes share the paper.
Exceptions: the fan top left and the lid are upper-face views drawn in black, for contrast.

## Owner's request and standing notes
No boxes exist yet (first round).

| Note | What I did |
|---|---|
| "picasso? and miro" | This poster takes the Picasso half: interlocking planes, bold contour, several viewpoints, ochre / blue / black. No known picture, figure or guitar is restaged |
| "Balance" | The heavy eye and blue disc sit left of centre; the ochre blade and pale blue pane pull right. The empty lower right answers the crowded upper left |
| "Proportions" | One scale everywhere, 4.85 mm per M: shadow 3 sqrt 3 M, disk edge 6M. The eye is at 42 % of the width |
| "Meaningful details" | Blue band over the eye: the ghost image squeezed against the shadow. Grains lie on orbits. Eye bottom shows under the lid, as it does in the true image |
| "Not just lines" | Seven tones: closed rings, close and open orbits, fans, grains, open strip, blank paper |
| "Boundaries ... not just with trims" | Every edge is an orbit, a spoke, or a straight cut on the disk seen through the lens. Fill lines end on a bold contour |
| "Zig zags", "45 degree", "the parallel lines" | None. Fills are only orbits, spokes and grains |
| "This is offsets?" | No nested outlines in fills. Contours are made of 2 to 5 side-by-side passes |
| "What are the other bodies?" | No loose bodies. The small circles are a texture inside the left triangle |
| "Too tangent" | Tips and planes overlap clearly; the right pane was raised so its corner no longer sits beside the blade's tip |
| "Lone thin lines" | The blue line over the eye became a band. Its two ends are still thin |
| "More more more" | Where planes pass through each other the cell changes tone, and the lower plane's contour stays visible |

## Physics
- Views use the exact tables (30, 60, 80 deg). A disk point is mapped to its bearing on the sheet, then to b(bearing, r).
- Checked: sheet to disk and back agrees to 1e-14 M (one bug-catching test of the code, not of the physics). At r = 150M the near
  side is within 0.3M of the flat picture, and the far side at 80 deg is raised 15.3M; the thin-lens formula gives about 15M.
- Liberties: the whole sheet drifts by up to about 0.7 mm per axis so it looks drawn by hand; the bold contours and the
  blue band have weight added by hand. The band's inner line is the true curve for r = 150M. Line density is tone, not flux.

## Gate
PASS, exit 0: 3 pens, 711 strokes, 25.7 m ink, crowded_share 0.024 (limit 0.03), hotspot 55 mm (limit 55, **no margin left**).

## Known faults, left because the three revisions were used up
1. The blue band's right end stops about 1 mm short of the lid, and its passes end in visible steps.
2. Upper right of the blue disc: lines squeezed together break into short slivers.
3. Some inner contour passes end as visible steps, clearest at zoom.

Drafts: `drafts/v1.png` to `v3.png`, final copy `v4_final.png`, zoomed crops `crops.png`.
