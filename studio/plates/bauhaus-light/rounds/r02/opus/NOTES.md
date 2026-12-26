# BAUHAUS LIGHT, r02, opus

**One glance:** a finite beam of light passes behind an open black bar and splits at the hole. The red falls in,
the blue swings away as one wing, and the heavy black line between them winds round the hole.

M = 1, 10 mm per M (r01: 8), hole at the origin. Sheet x -16 to 10.7, y -9.196 to 8.804. Canon: BAUHAUS.

## Elements (coordinates in M)
| Element | Where | What it means |
|---|---|---|
| Solid disc | centre (0, 0), r = 2, circles at 0.55 mm | The horizon, 40 mm across and the darkest large form |
| Critical band | arrives at y = 3 sqrt 3, winds clockwise onto r = 3 | The ray b = 3 sqrt 3 M, closed form, approaching the photon sphere |
| Small dot | (2.865, 0.891), exactly r = 3; radius 0.5 | A body of light on the photon sphere. It covers the place where the band's second turn closes on the first |
| Red beam | b = k x 3 sqrt 3 / 16, k = -15 to 15 | Captured light: 31 rays, 3.25 mm apart, each drawn down to r = 2 |
| Blue wing | k = 17 to 24 (outermost b = 1.5 x 3 sqrt 3) | Escaping light: 8 rays, ending only at the frame or a mask |
| Open bar | x -9.5 to -7.5, from the top margin down to y -7.196, lines at 1.10 mm | An occluder in front of the beam, 2M wide, at half the hole's tone |
| Two solid quarter discs | pivot (-7.5, -7.196), r = 2, NE and SW | The horizon's radius as a scale. NE touches the capture limit y = -3 sqrt 3; SW ends the bar on the bottom margin |
| Thin quarter arc and rule | same pivot, r = 3 | The photon sphere's radius; it overlaps the lowest red rays |
| Thin circle | centre (0, 0), r = 6 | Innermost stable circular orbit |
| Large dot | (4.728, -3.694), r = 6 at -38 degrees; radius 1 | A body on that orbit, hiding the light and orbit behind it |
| White | upper right, lower left, and the pocket under the red | Unlit space: the beam is finite |

Pens: red falls in, blue gets away, black is geometry and the critical ray. No lettering.

## The critique's three mandates
1. **Red to the horizon: done.** Every captured ray runs from the frame to r = 2, interrupted only by the bar and,
   for a few, the small dot. Red crosses the ring unbroken; breaking the ring at each ray was not needed, since the
   colours separate them.
2. **Winding resolved: done.** The separate closed circles are gone. Five parallel strands make one continuous
   winding, and all five end behind the dot at r = 3.
3. **Bar into the field: done, with one change.** It rises to the top margin, cuts all three colours on both edges
   and has twice the hole's line pitch. At the bottom it ends in the solid quarter disc: in v1 the bar continued
   behind that disc and left a corner of short stubs.

Also changed: the field no longer fills the sheet. The blue strips at lower left and the upper-right rays were
removed by making the beam finite, so the escaping light is now a shaped wing with white around it.

## Declared liberties
- The band is five strokes 0.60 mm apart to give one ray weight; only the centre stroke is the geodesic.
- The true critical ray winds forever; here it is drawn for one full turn past the closing point.
- The beam's top and bottom edges are chosen. Dot sizes are not physical; their orbit radii are.
- Rays of this plane family stop at the horizon because the disc is an opaque solid. In nature they continue inside.

## Checks
- u'' + u = 3u^2, DOP853 at 1e-11. Closest approach of rays 17 and 24: 3.799442 and 6.480954 M, matching the root of
  r^3 - b^2 r + 2 b^2 = 0 to better than 1e-6. Ray 15 reaches r = 2.
- Cuts are bisected onto each mask's edge, with no clearance.
- **Gate PASS:** crowded_share 0.016 (limit 0.03), hotspot 52 mm (limit 55), 254 strokes, 3 pens, ink 16.6 m, travel 9.3 m.

## Drafts
v1: spiral fills failed the gate (0.034), the winding ended in the open, stubs beside the lower quarter disc.
v2: concentric fills, dot over the joint, bar ends in the quarter disc. v3 = final: smaller dot, no gaps at masks.

## Remaining weakness
Near the small dot the outermost red ray runs between two turns of the band, the busiest spot on the sheet.
