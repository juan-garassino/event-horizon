# SWISS TIME, r01 / opus

Five clocks at rest around a black hole all start on the red line. The far-away clock makes one full turn, back to
that line. Each nearer clock has only got as far as its black band. The white between the ends of the bands and the
red line is the time they lost.

**Canon: Swiss.** Two pens on white, no type, no ornament, one huge cropped form. The vocabulary is concentric solid
bands, not Bauhaus furniture. The brief's "strict columns" became concentric columns: each clock is one band.

## Grid and scale
Sheet 267 x 180 mm (origin bottom left), 12 x 8 modules of 22.25 x 22.5 mm. 1M = 11.25 mm, half a module height.

## Elements
| Element | Where | Meaning |
|---|---|---|
| Red disc | centre (178, 112.5), node column 8 / row 5; radius 22.5 | horizon at 2M; a clock at rest there has rate 0 |
| Red rule | y = 112.5, x = 0 to 155.5 | the common start, and the far clock's finish after one turn |
| Band 1 | 2.25 to 2.75 M | clock at 2.5M, rate 0.447, turns 161 deg |
| Band 2 | 3 to 4 M | clock at 3.5M, rate 0.655, turns 236 deg |
| Band 3 | 4.5 to 6 M, tangent to the top edge | clock at 5.25M, rate 0.787, turns 283 deg |
| Band 4 | 7 to 10 M, tangent to the bottom edge | clock at 8.5M, rate 0.874, turns 315 deg |
| Band 5 | 13 to 15.82 M, tangent to the left edge | clock at 14.41M, rate 0.928, turns 334 deg |
| Hour marks | 1.3 mm radial gaps | each clock's own twelve hours, 30 sqrt(1 - 2M/r) degrees apart |
| White wedge | left, under the rule | lost time, 26 deg far out and 199 deg next to the hole |

Exact: rate = sqrt(1 - 2M/r) for a clock at rest, evaluated at each band's middle radius. Radii are the coordinate r, to scale.
Chosen by hand: hole position, band widths (tangencies to the sheet), start direction, hour-mark width.
A band's width is only the marker's thickness: the whole band runs at its middle radius's rate.

## Pens
Black: the clocks. Red: the horizon and the start line.

## Cuts
Bands end on ruled radial cuts or on the sheet edge, which is ruled where it crops them. No open ends.
Hatch pitch is about 0.55 mm, inside a ruled outline.

## Gate
PASS: pens 2, strokes 256, ink_m 42.1, travel_m 3.0, on_page True, page_used 0.61, crowded_mm 0, crowded_share 0.0, hotspot_mm 50, hotspot_at [192.5, 17.5]

## Drafts
- v1: hole low (row 3); the outer bands' ends fell off the sheet and left scraps; gate failed on strokes and crowding.
- v2: hole raised to row 5 so all five ends show; one-stroke hatching left toothed edges.
- v3: ruled outlines with inset hatch; outer bands resized to remove scraps. Final only repairs a nick at the top tangency.

Known compromise: band 4 leaves two small triangles at the top edge where the sheet crops an hour block.
