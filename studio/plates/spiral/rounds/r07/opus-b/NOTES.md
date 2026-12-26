# Spiral, round 7, line B: "One thread, two skies"

**Concept.** One thread of gas arrives from far behind the hole, is wound up, goes dark at 6M and falls through the horizon.
Light carries it to us twice: over the hole (black) and under it (red). The plate is those two images of the same thread, each drawn as ONE pen stroke. Black comes in at the top left, red at the bottom right: the same piece of gas, on opposite sides of the hole.

**New.** (1) The camera is rolled 30 degrees, so the disk is a diagonal sweep and not a level saucer. (2) The thread comes in from infinity
instead of starting on a disk, so both images reach the page frame honestly. (3) The turns are ellipses stretched away from us that round
off on the way in, which keeps the whole winding on the sheet: no turn is cropped.

**Settings.** 77 degrees, 6.8 mm per M, hole at (178.5, 114) mm. 4.75 turns to 6M, then 1.3 turns of free fall. Wave 1.05 mm.

## Owner notes, one by one
- r06/opus, "the red and black should be always visible, not the black covering the red?": nothing is hidden. The red crosses the black front lanes and is drawn last, on top.
- r06/opus, "why it cuts? ... more continuous like one line drawing": the plate is 2 strokes, one black and one red. No crop, no lift.
- r06/fable, "the red is cut": red runs from the frame at (261, 195), round the lobe and over the arch 6 times, to its own image of the horizon.
- r06/fable, "the black is not super continuous when it gets to the horizon": the trembling dies away smoothly near 6M, the line slides through one open turn onto the horizon, traces it once and closes. Same stroke.
- r05/opus, "the lines start too much out of nowhere, is not fluid": each colour has one start, on the page frame, as a plain line whose trembling grows from zero.
- r01, "red and black are not both visible; ... too many lines ... exporter": lanes are wide enough that the exporter's lifting is not used.
- r03, "its missing the bottom part": the ghost lobe below the shadow is whole, about 6 passes (x 143 to 238, y to 178 mm).
- General, "cut the lines with intention": see below. "Mass, depth": 25.5 m of ink; bands swell on the near-left side and squeeze where the disk passes in front. No text.

## Cut policy
A line starts at the page frame (black (24, 15), red (261, 195) mm) and ends where it closes on the horizon's image. There is no other end.

## What is true, and what is chosen
- Every point is placed by the exact photon orbit (`data/physics.py`), first image and second image of the same r(phi). Bending inside 6M is real free fall.
- Swing = share of the free lane, rising with the observed flux F: (F/Fmax)^0.2 x F/(F + 0.003 Fmax). One rule for both colours. It is a strongly compressed tone scale: compare shares of a lane, not mm. The outermost band is tall because its lane is wide, not because it is bright.
- F is the flux of a standard thin disk on circular orbits at that place; the thread's ellipses are not used for the Doppler shift.
- Outside 6M the winding is chosen for the pen. It is not a gas orbit, and real orbits would also precess.
- In the first turn the lane opens from zero at the frame. That taper is drawing, not light.
- The disk is treated as transparent, as the owner asked. An opaque disk would hide part of the red.
- Light travel time is ignored: the thread is a fixed pattern, as the brief allows.
- Wavelength is constant and means nothing. At the tips the strands fan out, so waves there are longer.

## Gate: PASS
2 pens, 2 strokes, 25.5 m of ink, travel 0.1 m, crowded share 0.029 (limit 0.03), hotspot 48 mm at (192.5, 22.5) (limit 55).
Black alone has no crowding. Nearly all of it is the red arch, where the ghosts of all turns really do merge within about 1 mm.
The margin is thin, and the pen passes there about 6 times: use sturdy paper, or let that arch dry.

## Drafts
v0_trial: swing bug, bands overlap. v1: complete picture, gate FAIL (0.032), trembling stopped too abruptly near 6M. v2_final = render.png.
Between these, parameter sweeps were made in a scratch folder and are not kept.

## Self-score
Hierarchy 9, grid 7.5, tension 9, negative space 8.5, pen craft 8.5, legibility 8, depth 8.5, completeness 9.5, mass and surprise 9.
Science: truth 8.5, encoding 8, insight 8.
**Weakest points.** The compressed tone scale mutes the left-right brightness contrast. The petals at the lower-left tips are open and loud. The front lanes look slightly stepped close up (the renderer samples every 0.5 mm).
