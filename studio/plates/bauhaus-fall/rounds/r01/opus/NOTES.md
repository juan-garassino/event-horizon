# BAUHAUS FALL, r01 / opus

One body falls from the upper left into the hole. Its light cone, the same quarter-disc sector three times, tips over
until at 2M the outward edge lies flat and the whole cone points into the dark.

**The drawing's frame.** Painleve-Gullstrand coordinates, M = 1: the body's own time runs right, radius runs up, both at
14 mm per M. Positions below are mm on the 267 x 180 mm drawing area, origin bottom left.

## Elements
| Element | Where | Meaning |
|---|---|---|
| Solid black disc | centre (212, 44), radius 28 | The hole, radius 2M. Its centre is r = 0 at the moment the body arrives |
| Thin circle | same centre, radius 42 | Photon sphere, 3M |
| Large cropped arc | same centre, radius 84 | Innermost stable orbit, 6M; drawn only below the fall; passes behind the slab |
| Open black slab | y 44 to 72, from the left frame to the 3M circle | r = 0 to 2M at all earlier times. 1.4 mm pitch, so it stays lighter than the hole |
| Heavy black curve | top frame (about x 11) to (212, 44) | The worldline from rest at infinity, r^(3/2) = (3/sqrt2)(-T); three pen lines 0.5 mm apart |
| Three small discs | (62.7, 156), (149, 107), (193.3, 72) | The one body at 8M, 4.5M, 2M, where it falls at 1/2, 2/3 and 1 times c. Disc size is not to scale |
| Three sectors | apex on each small disc, radius 33.7 | Its true future light cone. Edges are integrated rays, dr/dT = -v +/- 1, v = sqrt(2/r); the worldline divides it |
| Blue wing | from the worldline to top and right frame | Outward signals, one every M/3 of the body's time from 8M to 2M (28 equal steps) |
| Blue horizontal | y = 72, to the right frame | The signal sent exactly at 2M: it never climbs. It extends the slab's top edge and touches the top of the disc |

- 33.7 mm is the distance from the horizon crossing to the end of the fall, so the last cone reaches the singularity.
- Arc pitch in the cones is 0.56 mm / v: 1.12, 0.84, 0.56 mm. Tone darkens with fall speed.
- Pens: black = hole and body, blue = light sent outward, red = light sent inward (the scarce accent). No text.
- Quiet zones: the white band between the fall and the slab, and the lower left.

## Declared licence
The disc and the 3M and 6M circles are a picture in space, laid at the same scale on a time-radius diagram. They share
the point r = 0 and the level r = 2M (disc top on the horizon line), but the horizontal direction means time for the
curves and space for the circles.

## Cuts
Lines end at the frame, at r = 0, on the 3M circle (slab), or at a cone, body or worldline in front, with about 1 mm of
paper. Inside the hole the disc opens around the last cone.

## Checks
Worldline agrees with `the-fall/data/physics.py::tau`; rays agree with the closed form
T = r + 2 sqrt(2r) + 4 ln|sqrt(r/2) - 1| (outward) and its inward counterpart.

## Gate
PASS: 3 pens, 394 strokes, 13.6 m ink, 9.3 m travel, crowded_share 0.015, hotspot 50 mm.

## Drafts
- v1: four stations, small cones; the innermost was cramped and ran into the body.
- v2: three cones with radius proportional to 1/v; the far ones were too big and one overlapped the slab.
- v3: equal cones, signals only from the first station on.
- Final: heavier worldline, 6M arc removed from the blue wing.
