# THE CROWNED HOLE (deco-disk, r01, opus)

Canon: Art Deco. A black sun on a stage, a gold crown, a crimson globe on a stepped plinth, a stepped pediment with a
sunburst. No title. Scale 1 M = 4.1 mm everywhere. Coordinates in mm from the sheet centre (x right, y up, frame
+-133.5, +-90). The hole's centre is at (0, -20). Disk 6M to 30M, seen at 80 degrees.

| element | where | what it means |
|---|---|---|
| Black sun, solid, radius 21.3 | centre (0, -20), cut 1 mm above the disk's front edge | the shadow, 3 sqrt 3 M; its lower part is behind the disk |
| Gold crown, 8 rings, 4 bands | x +-127, y -41.4 to 40.8 | direct image. Ring radii in equal ratios: 6, 7.55, 9.50, 11.96, 15.05, 18.94, 23.84, 30 M |
| Solid left, open right (gold and crimson) | hard edge on x = 0 | approaching gas is bright and filled, receding gas is bare. The Doppler sign changes exactly there. At 10M the flux ratio is 17. Two values, not a tone scale |
| Crimson globe, 7 rings | below the crown, down to y = -63.7 | ghost image of the same radii, visible where the front rim no longer hides it |
| Crimson thread over the sun | 0.7 mm outside the shadow at the top | ghost image of the 30M rim, seen through the gap inside 6M |
| Gold bead, radius 3.3 | (34, 24), on the 23.84M ring | one orbiting body, direct image |
| Crimson bead, radius 1.65 | (-24, -51), on the ghost of the same ring | the same body, ghost image; both images lie on one line through the hole. Bead sizes are symbolic |
| Sunburst, 11 beams of 7 lines | from the crown to the pediment | spokes of equal disk azimuth: beams 2.5 degrees wide, 2.5 apart. Lensing keeps each ray in its plane, so spokes stay straight; the tilt crowds them towards the sides |
| Pediment, 3 close + 2 thin lines | walls at x = +-127.0, 81.7, 53.0, 34.8; tops at y = 24, 50, 72, 90 | each wall stands over the widest point of a gold ring (30, 18.94, 11.96, 7.55 M). Heights are composed by eye |
| Plinth, 4 solid steps | x = 0, y -64.7 to -90 | half widths 2M, 3M, 3 sqrt 3 M, 6M: horizon, photon sphere, shadow, inner disk edge |
| Ground lines | y -84.5 to -90, out to x = +-127 | architecture only: they join the plinth to the walls |

Balance: the outline is symmetric (the canon allows it); the one-sided fill and the two beads on a diagonal break it.
Quiet zones: the open right half, the upper corners and the two fields beside the globe.

Cuts: lines end on a ring, the pediment, the front rim (1 mm joint), a bead (1 mm; 0.7 mm for the ghost) or the x = 0
edge, interpolated onto the mask. Hatch keeps 0.3 to 0.47 mm from its outline so that ink does not stack; in the
narrow front of the innermost band no hatch line fits near x = 0.

Physics: `Lens(80, True)` nodes joined by a periodic cubic. The kit table uses a flat-space ellipse for direct rays
with b < 3 sqrt 3 M (the near side of the inner rings), up to 4 % low at 6M, which put a visible kink in that ring.
`ring_b` solves those nodes by quadrature of the photon orbit. Earlier plates that use the table have the same error.
Simplification: spokes are drawn past the 30M rim as a sunburst; no disk matter is there.

Gate: PASS, exit 0. pens 3, strokes 803, ink_m 17.8, travel_m 4.6, page_used 0.53, crowded_share 0.011, hotspot_mm 50.

Drafts: v1 (uneven beams, kinked 6M ring, clipped corners, small plinth), v2 (even beams, ground lines; gate fail,
crowded 0.062), v3 (globe on the plinth; gate fail, crowded 0.051). Final: hatch clearance and a clean front cut.
