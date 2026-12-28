# Spiral, round 8, line opus-a: "The ribbon and its ghost"

**Concept.** Two pen strokes. Black is a thread wound on the disk, seen by light that comes over the hole. Red is a looser thread on the same disk, seen by light that went round the hole. Each enters at the frame as a still line, winds in, trembles with the light that reaches us, goes still at 6M, falls, and closes on its own image of the horizon.

It joins the two thumbs-up plates: the tilted, heavy ribbon of r07/opus-b, and the separate red winding of r07/opus-a that keeps the red strands apart over the hole.

**New idea: the trembling happens in the disk, before the lens.** Until now the swing was a share of the free lane on the paper, so wide outer lanes looked loudest. Here the thread swings by a distance in M, +-1.68M x (F/Fmax)^0.5, in the disk plane, with one scale for every turn and both colours. The black hole's lens then draws it. The band is a real ribbon lying on the disk: wide on the left, foreshortened in front. On the left it now widens toward the hole, where the light is.

**Settings.** 77 degrees, camera rolled 30, 7.6 mm per M, hole at (166.5, 112.5) mm. Black: 4 turns to 6M. Red: 2.2 turns to 6M.

## Owner notes, one by one
- **r07/opus-a, "this direction but much better".** Still one black and one red stroke. Now 16.4 m of ink instead of 8.0, a diagonal composition, wide bands on the left (x 28-105, y 60-188), and no wave cut off at the frame.
- **r07/opus-b, "this is getteig really somewhere".** The ribbon silhouette, the roll and the entry at top left are kept. The red bar over the hole is gone: four separate strands at (165, 72), about 0.5 to 0.8 mm centre to centre.
- **r06/opus, "the red and black should be always visible, not the black covering the red? why it cuts?"** Neither line is cut where they cross, at (135, 150) and (215, 100). Red is drawn last, on top.
- **r06/opus, "both should be more continuous like one line drawing".** stats.json: 2 strokes, no lifts.
- **r06/fable, "the red is cut".** Red runs unbroken from (267, 195) to its horizon image, ending at (200, 94).
- **r06/fable, "the black is not super continuous when it gets to the horizon".** The last turn eases into the horizon curve along the lower left, about (135, 118) to (144, 123), and follows it round once. No wedge.
- **r05/opus, "the lines start too much out of nowhere, is not fluid".** Two starts, both on the frame, both still: black (28, 15), red (267, 195). Black's trembling grows slowly down the left side.
- **r01, "red and black are not both visible ... too many lines ... exporter".** Few turns; the exporter's lifting is not used.
- **r03, "its missing the bottom part".** The red lobe is whole: two trembling loops (lowest at y 173) and two still ones (y 147 and 151).
- **General: "cut the lines with intention", mass, depth, almost no text.** See the cut policy. The ribbon foreshortens in front and widens on the near left. No text.

## Cut policy
A line starts at the page frame (15 mm margin) and ends where it closes on its own image of r = 2. Checked on render.svg: no self-crossing in either stroke; the ends lie 0.02 mm (black) and 0.07 mm (red) from the line they join.

## What is true, and what is chosen
- Every point uses the exact photon orbits in `data/physics.py`; inside 6M both threads are free-fall paths.
- F is observed flux for a standard thin disk on circular orbits. The root is chosen because a wave's amplitude goes as the root of its flux. Swings below F = 0.008 Fmax fade out softly.
- Because the swing is in the disk, its size on paper also carries the lens's magnification. Bands at the lower-left tips are longest partly for that reason. Equal mm do not mean equal light there.
- Wavelength is constant and means nothing (black 1.02 mm, red 1.36 mm), except that it lengthens where the swing is thin and at the tips.
- Black and red are two threads, not one thread seen twice. One shared winding would stack the red over the hole.
- Outside 6M the winding is chosen for the pen; it is not a gas orbit. The outer red stretch is the image of very large r (about 300 to 400M), standing for "from far away".
- The disk is treated as transparent, because the owner wants both lines visible. An opaque disk would hide part of the red.
- The bend onto the horizon is rounded over 0.3M. This is a drawing choice and lifts the last fall slightly off the exact path.

## Gate: PASS
2 pens, 2 strokes, 16.4 m of ink, travel 0.1 m, crowded share 0.020 (limit 0.03), hotspot 54 mm at (137.5, 152.5) (limit 55).
The hotspot margin is thin: it is where the red loop crosses the black front bands. The innermost two black bands almost touch near (102, 148), with about 0.1 mm of estimated clearance between the centre lines of their crests, so the pen may join them there.

## Drafts
This folder was an interrupted draft. v1 to v10 come from that earlier session (v10 passed). This session made three more revisions to give the red lobe more weight: v11 (red wave 1.02 mm, hotspot 60, FAIL), v12 (1.24 mm, 56, FAIL), and render.png (1.36 mm, 54, PASS). In all that is well over the three asked for.

## Self-score
Hierarchy 9, grid 7.5, tension 8.5, negative space 8.5, pen craft 8, legibility 8.5, depth 8.5, completeness 9.5, mass and surprise 8.5. Science: truth 8.5, encoding 8, insight 8.5.

**Weakest points.** The petals at the lower-left tips are open. The red is still much lighter than the black (1.7 m against 14.7 m). The silhouette is close to r07/opus-b: this is a refinement, not a new picture. Both entries stop at the 15 mm margin with white paper beyond, as the gate requires.
