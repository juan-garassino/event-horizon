# BAUHAUS LIGHT, r05, opus: LAMP AND HOLE

**One glance:** a lamp in one corner, a hole across the sheet. The red light falls in, the blue light is thrown onto a
curved screen, and the thin black band between them ends up circling the hole.

M = 1, 10 mm per M, hole at the origin. Sheet x -17.7 to 9, y -9 to 9. Canon: BAUHAUS. No lettering.
Kept from r03 (thumbs up) and r04: hole, critical band as hinge between red and blue, round screen, thin circle.
New: the light has a source, so the parallel beam, the window bars and the straight left edge are gone.

## Owner's notes
- **"what are the other bodies?"** (r03) No loose discs are left. The only other body is the lamp, and all the light comes from it.
- **Parallel lines, zigzags, trims.** No hatch. The light is a fan. Rays start on the lamp's edge and end on the horizon
  or on the screen; no ray meets the frame. Lamp, shutters and screen are filled with their own nested outlines.
- **"horizon is too sharp a cut" / "what's inside?"** Red rays do not stop at r = 2M: the same curves go on in black
  to r = 0. The change of pen and density marks the horizon, with one thin circle.
- No `marks.json` exists in rounds 1 to 4, so there were no boxes to answer.

## Elements (coordinates in M)
| Element | Where | Meaning |
|---|---|---|
| Lamp | quarter disc, centre (-17.7, -9), the sheet's corner; radius 6, a third of the sheet height | The source. Rings are wide in the middle and tight at the rim (bright centre, dimmer limb) |
| Shutters | radii 6.25 to 7.25 round the lamp; their two inner ends border the fan | Let out only the drawn light |
| Red fan | 51 rays, one per 0.52 mm of lamp edge | Captured light |
| Hole | (0, 0), r = 2; 0.663 of the width, half the height | Inside: captured geodesics from r = 2M to 0 |
| Critical band | leaves the lamp 14.4 degrees above the line to the hole; thins 5, 3, 1 strokes, closes on r = 3 | b = 3 sqrt 3 M, light that goes round for ever |
| Blue fan | 12 rays, same spacing at the lamp | Escaping light |
| Screen | r 8 to 9, -30.5 to +60.4 degrees; touches the right margin | Where the blue lands; its ends are the first and last blue ray |
| Thin circle | r = 8 | The rest of the screen's circle |

**Proportions:** radii 2 : 3 : 6 : 8; shutters and screen both 1 thick.
**Balance:** the large pale lamp, low left, against the small dark hole and the screen, right. The shutters' thick arcs answer
the screen's. The empty top left and the inside of the circle's lower half are the quiet zones.

## The critique's three mandates
1. **Left beam: done.** It starts on a drawn lamp; the fan is tight at the source and opens towards the hole.
2. **Blue arc: removed.**
3. **Ring and hole: done.** The band has no cap: it closes tangentially on the 3M circle. That circle is now one line, so red
   crosses it unbroken, with no slivers. Red goes on inside as the hole's fill.

## Declared liberties
- Only the middle stroke of the band is the critical geodesic; the others are a drawn thickness that tapers.
- The lamp gives off light as if from its centre, and its size and limb tone are chosen. Its mass is ignored.
- The space between red rays is filled with more captured rays, inside the hole only. Fill strokes stop when they come within
  0.44 mm of a neighbour, and some start where neighbours have drawn apart: tone, not physics.
- Light from above and below would cross behind the centre. Rays from above stop at the lowest red ray, the pale S-shaped seam.
- r and phi are used as flat polar coordinates.

## Checks
- u'' + u = 3u^2 by DOP853 at 1e-11. Angle swept to the horizon matches a separate quadrature to 1e-11 (3 rays).
- Closest approach of two escaping rays, 4.70662 and 5.83926, matches the roots of r^3 - b^2 r + 2 b^2 = 0 to 5e-7.
- Inside the hole, angle swept from 2M to 0 for one ray: 2.4395 drawn, 2.4408 by quadrature (under 0.03 mm on paper).
- **Gate PASS:** crowded_share 0.028 (limit 0.03), hotspot 48 mm (limit 55), 281 strokes, 3 pens, ink 17.5 m, travel 13.9 m.

## Drafts
v1: five-line ring tangled with red; scattered ends in the hole. v2: single 3M line, regular but pale hole. v3: fill
crossed the seam. v4: dark but with visible scars where the fill changes pitch. Final: even fill, paler screens.

## Remaining weakness
At arm's length the hole is a textured disc, not a flat black. Crowding is close to the limit. Less ink than r04 (31.9 m).
