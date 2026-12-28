# SWISS TIME, r02 / opus

Five clocks at rest around a black hole start together on the red line. While the far-away clock makes one full
turn, each of them gets only as far as its red hand. Every tick is the same 30 degrees, so the ticks can be
counted: about 11 far out, 5 next to the hole. The open white wedge is the lost time.

**Canon: Swiss.** Two pens on white, no type, no ornament, one huge cropped form on a module grid.
Sheet 267 x 180 mm, origin bottom left; 12 x 8 modules of 22.25 x 22.5 mm; 1M = 11.25 mm (half a module).
True factor used throughout: rate(r) = sqrt(1 - 2M/r) for a static clock, taken at each band's middle radius.

## Answer to the r01 critique
1. **Equal ticks: done.** All ticks are 30 degrees, joints line up as spokes through the hole, and the last tick is cut at
   the true end. This also removed the scrap triangles at the top edge that r01 listed as a compromise.
2. **Clean arc screens: done.** No inset outlines, no hairpins. Each arc is computed to end on the edge of its tick.
   Where the sheet crops a tick, the arcs run exactly to a ruled edge.
3. **Red disc: done as far as the gate allows.** Pitch 0.55 -> 0.50 mm in 45 even rings. Pitches of 0.489 and 0.479 were tried and
   failed the hotspot limit (56 and 58 mm, limit 55). It now also stands out because the ticks beside it are the lightest.
   The start bar stops 0.6 mm off the rim. The faint trace the critic saw inside the disc was the ring seams lying in a row; they are now scattered.

## New in this round
- **Tone is the redshift.** Line pitch in a band = 0.5 mm / rate, the wavelength of that clock's light as received far
  away. The rings thin from dark outside to open beside the hole. Same factor as the sweep, no free choice.
- **Hands.** A red bar closes each band. Its leading edge lies on the exact angle, so the end reads as "now", not as a crop.

## Elements
| Element | Where (mm) | Meaning |
|---|---|---|
| Red disc | centre (178, 112.5), radius 22.5 | horizon, r = 2M, to scale |
| Red start bar | upper edge y = 112.5, x = 0 to 154.9, 1.5 deep | common start, and the far clock after one turn |
| Band 1 | 2.25 to 2.75M, 6 lines, pitch 1.116 | clock at 2.50M, rate 0.448, 161.2 deg, 5.37 ticks |
| Band 2 | 2.98 to 4.00M, 16 lines, pitch 0.765 | clock at 3.49M, rate 0.653, 235.2 deg, 7.84 ticks |
| Band 3 | 4.47 to 6.00M, 28 lines, pitch 0.636, tangent to top edge | clock at 5.24M, rate 0.786, 283.0 deg, 9.43 ticks |
| Band 4 | 7.00 to 10.00M, 60 lines, pitch 0.572, tangent to bottom edge | clock at 8.50M, rate 0.874, 314.8 deg, 10.49 ticks |
| Band 5 | 13.04 to 15.82M, 59 lines, pitch 0.539, tangent to left edge | clock at 14.43M, rate 0.928, 334.1 deg, 11.14 ticks |
| Five hands | on each band's end angle, 1.5 wide | where each clock has got to |
| White wedge | left, below the start bar | lost time: 26 deg far out, 199 deg beside the hole |

Chosen by hand: hole position, band radii (tangent to the sheet), start direction, 1.3 mm spokes.
A band's width is only the marker's thickness; all of it turns at the middle radius's rate.

## Pens and cuts
Black: the clocks. Red: horizon, start line, hands. Lines end on a tick's edge or on the sheet edge.

## Gate (final render)
PASS: pens 2, strokes 1187, ink_m 40.4, travel_m 4.4, on_page True, page_used 0.61, crowded_mm 319, crowded_share 0.008, hotspot_mm 54, hotspot_at [192.5, 82.5]

## Drafts
- v1: 30 degree ticks, spiral disc, three-line hands with open corners; the spiral crowded its rim (hotspot 59, FAIL).
- v2: even rings, closed four-line bars; hotspot 58, FAIL.
- v3: 45 rings, start bar held off the rim; PASS, but ring seams made a dotted line across the disc.
- final: seams scattered.
