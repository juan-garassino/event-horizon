# BAUHAUS LIGHT, r01, opus

**One glance:** an even beam of light enters from the left. A black shutter stops the bottom of it, the hole
swallows the red band, the blue swings round and gets away, and one heavy black line does neither: it winds
into a closed ring.

M = 1, 8 mm per M, hole at the origin. Sheet x -20 to 13.375, y -12.392 to 10.108.

| Element | Where (M) | What it means |
|---|---|---|
| Beam | rays every 3 sqrt 3 / 14 M (2.97 mm) at infinity | Uniform parallel light. The even pitch is the encoding; no ray was added or moved |
| Red band | impact parameter between -3 sqrt 3 and +3 sqrt 3 M | Captured light: 27 rays, as tall as the shadow is wide |
| Blue sweep | b from 15/14 of 3 sqrt 3 M up to the last ray that crosses the sheet | Light that escapes; the closer it passes, the more it turns |
| Heavy black band into a ring | enters at y = 5.196, ring at r = 3 | The critical ray, b = 3 sqrt 3 M, closed-form solution, approaching the photon sphere |
| Solid disc | centre (0, 0), r = 2 | The horizon |
| Shutter | x -15 to -13, y from the bottom edge up to -5.196 | Opaque screen. Its top edge is the capture limit, so everything it stops would have escaped |
| Half disc, two quarter arcs, rule | centre (-13, -10.392), radii 2, 3, 3 sqrt 3 | The hole's own scale: horizon, photon sphere, shadow. The largest arc tops out level with the shutter; the half disc rests on the bottom edge |
| Thin circle | centre (0, 0), r = 6 | Innermost stable circular orbit |
| Dot | r = 6 at -38 degrees, (4.73, -3.69), radius 1 | A body on that orbit; it hides the ray and the circle behind it. Its size is not to a physical scale |
| Quiet zone | between the shutter and the first blue ray | The shutter's shade, crossed by nothing |

**Pens:** red falls in, blue gets away, black is exact geometry and the critical ray. No lettering.

**Cuts:** rays end at the frame, the shutter, the dot, or the black band and ring (with a 0.45 mm clearance).
Cut points are bisected onto the edge. The red rays really continue from 3M to the horizon at 2M; the ring is a
declared mask over that stretch, because in v1 the continuation read as fragments.

**Declared liberties:** the critical ray is five parallel strokes at 0.55 mm, to give one ray weight; only the
centre stroke is the geodesic. Its ring is drawn as closed circles, where the true ray only approaches 3M.

**Physics:** u'' + u = 3u^2, u(0) = 0, u'(0) = 1/b, DOP853 at 1e-11. The closest approach of ray 15 is 3.86999 M,
matching the root of r^3 - b^2 r + 2 b^2 = 0. Rays 5 and 13 (inside the limit) reach r = 2.

**Drafts:** v1 red rays drawn through the ring, untidy ring joint. v2 ring as mask, scale key aligned to the
shutter, dot moved onto a ray. v3 cleaner strand ends. v4 shutter top set to exactly -3 sqrt 3.
Final: the beam continued upward until it fills the top right corner (it had stopped at ray 33).

**Gate:** PASS: crowded_share 0.003 (limit 0.03), hotspot 52 mm (limit 55), 191 strokes, 3 pens, ink 16.3 m, travel 11.2 m.
