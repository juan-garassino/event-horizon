# BAUHAUS LIGHT, r04, opus

**One glance:** one slab of light goes through a window. The red falls into the hole all round its rim; the blue is
bent and spread over a round screen. Solid black is where it lands, the small blue block is where it would have landed
without the hole.

M = 1, 10 mm per M, hole at the origin. Sheet x -17.7 to 9, y -9 to 9. Canon: BAUHAUS. No lettering.
Built on r03 (thumbs up): same light, critical band, hole and window screen with its rounded foot.

## Owner's notes
- **"what are the other bodies?"** Both small discs are gone, with the 6M circle, the quarter disc and its arc. The hole
  is the only disc on the sheet.
- **Fills and edges.** No hatch and no zigzag. The screens are exact inward offsets of their own outline. The straight
  lines on the left are the rays themselves. Every ray ends on the horizon, the round screen or the window screen; the
  only frame edge that cuts light is the left margin, where it comes in.
- There is no `marks.json` in rounds 1 to 3, so no boxed regions to answer.

## Elements (coordinates in M)
| Element | Where | What it means |
|---|---|---|
| Slab of light | x from -17.7, one ray per 3 sqrt 3 / 48 M (1.08 mm) | Parallel light from infinity. Red is below the capture limit, blue above |
| Window screen | x -10 to -8; upper block about y 7.7 to 9; lower block y -3.1 to -9, corner radius 2 | Opaque. The light that misses the window ends on its left edge |
| Red | rays k = -28 to 46 (b = k x 3 sqrt 3 / 48) | Captured light. The window's lower edge is chosen so the horizon's rim is lit exactly once: the two outer rays land 3.6 degrees apart and no red rays cross |
| Hole | (0, 0), r = 2, circles at 0.55 mm; 0.663 of the width | The horizon, the darkest form |
| Critical band | arrives at y = 3 sqrt 3, winds onto r = 3 | The ray b = 3 sqrt 3 M, between falling and escaping |
| Blue | k = 50 to 72 | Escaping light, spreading as it turns |
| Black arc | r 8 to 9, -122.4 to +15.8 degrees | The part of the round screen the blue reaches. Its two ends are the first and last ray |
| Blue block | r 8 to 9, 42.6 to 77.0 degrees | Where the same 23 rays would land in flat space (y = b): 34 degrees, against 138 with the hole |
| Thin circle | r = 8 | The rest of the round screen, tangent to the window screen's right edge |

**Proportions:** hole diameter 4, screen width 2, corner radius 2, arc 1; radii 2 : 3 : 8 : 9. The arc is tangent to the
right and bottom margins, and the foot stands on the same bottom margin.
**Balance:** the coloured slab at left against the hole and black arc at right; the foot answers the arc's lower end; the
upper block answers the blue block. White below the slab and inside the lower circle is the quiet zone.

## The critique's three mandates
1. **Blue ending: done.** No stub, no slanted edge. Every blue ray ends on the round screen.
2. **Bar weave: done, by another route.** The screen no longer thins either colour. All light in the window passes, so
   the hole does the capturing.
3. **Red around the ring: done in part.** Red now passes at full density and every ray ends on the disc. I kept red under
   the band all round, not over on one side: at this density each ray is easy to pick up again across the 3 mm band, and
   red drawn through the strands was r02's fault. The crossing pair right of the disc is gone.

## Declared liberties
- The critical band is five strokes 0.60 mm apart; only the centre one is the geodesic. It stops, with a rounded end, where
  its second turn has closed to one strand pitch from the first. The true ray winds forever.
- Rays k = 47 to 49 (either side of the critical ray) are not drawn; the band covers them on arrival.
- The window's edges, the round screen's radius and all thicknesses are chosen. The screens do not diffract.
- Rays stop at the horizon because it is drawn as a solid.

## Checks
- u'' + u = 3u^2, DOP853 at 1e-11. Closest approach of rays 50, 60, 72: 3.62229, 5.04662, 6.48095, matching the roots of
  r^3 - b^2 r + 2 b^2 = 0 to better than 1e-6.
- Landing angles on the horizon by separate quadrature: 97.31 degrees (k = 28) and 259.08 (k = 46); sum 356.4.
- **Gate PASS:** crowded_share 0.000 (limit 0.03), hotspot 47 mm (limit 55), 362 strokes, 3 pens, ink 31.9 m, travel 23.1 m.

## Drafts
v1: quarter disc and arc still there, colliding with the thin circle; screens faceted and too pale.
v2: exact offsets; flat-space block as an empty outline, which read as a handle.
v3: that block filled with straight ray ends, which read as a trimmed hatch and broke the circle.
Final: the block is solid blue, made like the black arc.

## Remaining weakness
One red ray reappears exactly at the band's rounded end and can look like a continuation of it. The blue block's meaning
is a second read, not a first.
