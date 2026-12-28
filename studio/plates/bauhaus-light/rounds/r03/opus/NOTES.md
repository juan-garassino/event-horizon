# BAUHAUS LIGHT, r03, opus

**One glance:** a solid slab of light meets a black screen with openings. Thin red rays fall into the hole; the blue
passes as one blade, bends round it and stops on its own wavefront, with the shadow of an orbiting body cut into it.

M = 1, 10 mm per M, hole at the origin. Sheet x -16.2 to 10.5, y -9.196 to 8.804. Canon: BAUHAUS. No lettering.

**The new idea:** the bar is now a screen that chooses which light goes on. Before it, light is a tone (every ray, 1.08 mm
apart). After it, light is drawing (15 red rays) and mass (the blue blade).

## Elements (coordinates in M)
| Element | Where | What it means |
|---|---|---|
| Slab of light | x -16.2 to -9.5; y about -5.1 to 8.8 | Parallel light, one ray per 3 sqrt 3 / 48 M. Red has impact parameter below the capture limit, blue above |
| Screen | x -9.5 to -7.5, top margin to y -7.196 | Opaque; light that misses an opening ends on its left edge. Its lines stop on the openings |
| Red slits | 15, every 3 sqrt 3 / 8 M, 1.5 mm high | Each lets one captured ray through |
| Blue window | from the critical band up to y about 8.2 | Lets 27 neighbouring escaping rays through, b = 50/48 to 76/48 of 3 sqrt 3 M |
| Foot and solid quarter | pivot (-7.5, -7.196), r = 2, SW and NE | Horizon radius as a scale. Each of the 18 arcs continues one vertical of the screen |
| Thin quarter arc and rule | same pivot, r = 3 | Radius of the photon sphere |
| Solid disc | (0, 0), r = 2, at 0.607 of the drawing width | The horizon, the largest dark form |
| Critical band | arrives at y = 3 sqrt 3, winds onto r = 3 | The ray b = 3 sqrt 3 M |
| Small dot | r = 3.15, 17.3 degrees, radius 0.5 | A body on the critical ray, centred on the ten strands where the second turn closes on the first |
| Large dot | (5.846, -1.350), r = 6 at -13 degrees, radius 1 | A body on the innermost stable orbit. Rays that hit it end there; the white gap behind is its true shadow |
| Blue end curve | about (10.4, 0.7) to (3.2, -2.9), open in the shadow | A wavefront: every point has equal coordinate time from the plane x = -300M. Light nearer the hole lags |
| Thin circle | (0, 0), r = 6 | Innermost stable circular orbit |

Disc radii step 2 : 1 : 0.5. **Balance:** the coloured slab and black foot, lower left, against the hole and blue blade, upper
right. The white below right is the quiet zone, held by the 6M circle.

## The critique's three mandates
1. **Collar: done.** The band masks red, with 0.3 mm of air. Red rays went from 31 to 15; only one from above and one from
   below (b = 7/8 of the limit) still swing behind the disc. Every red ray resumes inside the ring and ends at r = 2.
2. **Bar and foot: done.** 19 verticals (the rightmost is the pivot edge), 18 arcs, each bottom line and its arc one
   stroke. The outer arc closes on x = -7.5.
3. **Small disc and lone ray: done.** The dot is centred on the joined band and is half the large dot. The stray blue ray is
   gone: no blue ray runs to the frame, so the lower centre is one void.

Owner's notes: boundaries are the screen, the bodies, the horizon and the wavefront instead of frame crops. The slab's left
side is still cut by the margin.

## Declared liberties
- The critical band is five strokes 0.60 mm apart; only the centre stroke is the geodesic. The true ray winds forever.
- The small dot sits at r = 3.15, not 3: the light has not yet settled on the photon sphere there. r02 put it at 3 and it
  looked like a patch.
- The two dots' sizes, the openings and the beam's outer edges are chosen. Slits do not diffract here.
- Captured rays pass under the band by declared masking, and stop at the horizon because it is drawn as a solid.

## Checks
- u'' + u = 3u^2 and dt/dphi = r^2 / (b (1 - 2/r)), DOP853 at 1e-11. Rays start 300M away as flat straight lines.
- Closest approach of rays 50, 60, 76: 3.62230, 5.04663, 6.94159; roots of r^3 - b^2 r + 2 b^2 = 0 agree to about 2e-5.
- The wavefront point of ray 60 at t = 322 matches a separate quadrature: (6.6, -1.4). Rays 36 and 42 reach r = 2.
- **Gate PASS:** crowded_share 0.006 (limit 0.03), hotspot 50 mm (limit 55), 580 strokes, 3 pens, ink 23.8 m, travel 17.4 m.

## Drafts
v1: the frame cropped the blade; body at its edge, so no visible shadow; slits too wide.
v2: blade whole and shadow visible, but a row of stubs under the window, a thin inner tail, front curve misaligned.
v3 = final: window opens from the critical band, four rays pass inside the body, front exact.

## Remaining weakness
The two outer red rays still cross once, just right of the disc. The 6M circle runs nearly along the blue rays at upper right.
