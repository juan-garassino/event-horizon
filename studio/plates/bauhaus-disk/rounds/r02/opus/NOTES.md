# SEEN TWICE, CLOSED (bauhaus-disk, r02, opus)

Same poster as r01, finished: the shadow is now the darkest form and the disk closes in front of it.
1 M = 5 mm everywhere. Page mm from the sheet centre (x right, y up; frame +-133.5, +-90). Camera rolled 30 degrees.

| element | where | what it means |
|---|---|---|
| Shadow, solid black, radius 26.0 | centre C = (15, -5.1), pitch 0.55 | critical impact parameter 3 sqrt 3 M. Left of the axis it runs down to the disk's inner edge; right of it, to the bar. 1 mm joint |
| Bar, black arm, 26.0 thick | from x = 15 to the right frame, 30 degree diagonal | the near half of the disk where the gas recedes (its true near-side images lie within this band). Pitch 0.825 at the node line to 1.65 at the outer edge |
| White arm | left of x = 15 | the same near half where the gas approaches: bright, so paper. Flux at 10M is 17 times the right side's; two values only, not a scale |
| Three blue lines in the white arm | end on x = 15 | near side of 6M (inner edge), 20M (the body's orbit) and 30M (outer edge) |
| Blue hat, 25 rings | above the diagonal | direct image of the far half, 6M to 30M, geometric steps |
| Red bulb, 13 rings, and one thread round the shadow | below the bar | ghost image, every second radius; the thread is the 30M ghost |
| Blue dot r 5; red dot r 2.75 | (15, 55.5); (15, -51.0) | one body at 20M, direct (b = 12.12 M) and ghost (b = 9.18 M). Dot sizes are symbolic |
| Vertical rule | x = 15 | plane of both light paths seen edge-on; also the edge of the black arm |
| Diagonal rule | bottom frame to the 6M ring | node line of the disk plane |
| Big thin circle, radius 74.2 | centre C | b = 14.83 M, crown of the 30M ring |
| Small circle, radius 30, with sliced black disc, radius 10 | centre (103.5, -60) | 6M and 2M unbent, same scale, cut on the same diagonal. Touches the right frame, the bottom frame and the big circle |

No title. Quiet zones: upper left, and the white arm.

## The three mandates
1. Shadow darkest: done. Bar pitch graded 1.5x to 3x; the shadow is unchanged in pitch and larger (its visible part below the node line is filled).
2. Disk closed through the white half: done, on exact paths. One departure: the white arm's straight lower edge is
   removed, because the 30M ring ran along it within 0.5 mm and smeared; the ring is now the edge, and it cuts the ghosts and the big circle.
3. Right side: done. The frame edge is drawn up to y = 78.4, where the two widest rings leave. The dome's middle arc and
   baseline are gone. The 6M arc became a full circle, because a half arc without its baseline had two loose ends.

## Physics
The lens table is wrong by up to 1.5 degrees of swept angle on the near side at 6M where b < 3 sqrt 3 M (it showed as a
kink in v1; r01 never drew that part). Near-side points with b < 6 M are recomputed in `exact_b` by quadrature of the
photon orbit. Elsewhere, for direct 6M, 20M and 30M, table and quadrature agree to about 0.02 degrees. Ghost check: see r01 notes.
Simplifications: the black arm is a straight band that runs past 30M to the frame; its pitch grading is tone, not measured flux.
In the gap between shadow and 6M only one ghost thread is drawn.

Cuts: every line ends at the frame, the bar, the 6M or 30M edge, the shadow or a dot; ends are interpolated onto the edge.
The vertical rule stops 3 mm short of the shadow by choice.

Gate: pens 3, strokes 191, ink_m 13.1, travel_m 6.4, on_page True, page_used 0.52, crowded_mm 227, crowded_share 0.017, hotspot_mm 48, hotspot_at [247.5, 167.5], verdict PASS

Drafts: v1 (mandates taken literally: kinked inner ring, doubled lower edge), v2 (exact inner ring, 30M ring as the edge),
v3 (shadow continued below the node line with a white cut: fussy), final (one clean shadow, node line stops at 6M).
