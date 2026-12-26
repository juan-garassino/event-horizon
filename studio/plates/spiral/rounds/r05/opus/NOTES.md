# Spiral, round 5, opus line: "one wire, both images" (Direction A, 80 degrees)

**Concept.** One thread is wound over the disk plane and seen through the bent light of the hole. It shakes in proportion to the light that reaches us: a dense flare on the left, where the gas comes at us, almost nothing on the right. At 6M the light goes out, the thread runs smooth, swoops over the hole and lands on the flank of the horizon curve. The red ghost is now a whole ring: over the hole, down both sides, and round underneath, seen between the turns of the thread.

**Settings.** 6.4 mm per M, hole at (200, 104) mm. Lane width = 1.93M / ((Fe/Fe_max)^(1/3) + 3/r) per turn: 1.45M at its tightest (8.6M), 3.86M at 6M. The page reaches 80M. The thread is computed from 130M instead of 395M to save time; no turn beyond that comes near the page.

## Cut policy
Lines end only:
1. at the page frame, 15 mm from the edge;
2. on the horizon curve: the thread, once, at (176, 100) mm.

The ghost ring and the horizon curve are closed and have no ends. Nothing is hidden, so there is no third kind of end. No automatic pen lifting. `to_page` drops frame slivers shorter than 15 mm. Scale, winding and hole position were scanned together so that no turn leaves through the bottom edge; the lowest line runs the full width.

## Owner's feedback
- **r03: "its missing the bottom part! we literally removed it".** I read this as the ghost below the hole, which r02 had and r03 lost. Round 4 did not answer it. It is back as one closed ring.
  - This departs from the brief, which hides the ghost behind the disk. Here the disk is a wire, not an opaque sheet, so light that passed under the hole is seen between the turns. The ring's position is exact: the second image of the circle r = 9.55M, where the emitted flux peaks. A real, optically thick disk this large would hide the lower half.
- **r02: "respect too much the boundaries of the disk", "cut the lines with intention".** No rim at 6M or outside; all outer turns leave through the frame.

## Critic mandates (r04 opus)
1. **Make the fall visible.** The winding is turned so the thread lands on the open left flank, coming down from the arch, not under the lower-right corner. Measured on the SVG, its distance to the horizon curve shrinks steadily: 7.1 mm at 100 mm before the end, 4.2 at 60, 3.6 at 30, 2.4 at 8, 1.5 at 4, then contact at about 22 degrees. The wide lane at 6M also shortens the fall to 0.99 turn, so there is one loop fewer round the hole.
2. **Kill the stair-step.** The swing leans further towards the thread's normal (0.7, was 0.3), and there are fewer strong waves on the shoulder. Nothing was dimmed by hand. A small sawtooth remains on the faintest waves.
3. **Comb to mass.** Crests are shorter (8.0 mm, was 11.8) and more numerous because lanes are narrow where the gas is hot. Tall waves are drawn as rounded meanders with near-parallel strands instead of sines with needle tips. The wave's phase is nudged so every frame crossing is at mid swing. Paper kept between turns is 1.1 mm, not the 1.5 mm asked: 1.5 made the flare too pale (draft v2).

## New ideas
- **Winding law tied to the glow:** lane width follows 1 / (emitted flux)^(1/3). Turns gather where the gas is hottest, open outward in proportion to distance, and open again towards the dark edge at 6M.
- **The complete ghost ring** through an open wire disk.
- **Meander waves**, and phase locked to the frame.

## Kept
- r04 opus: swing curves, linear flux scale, hole right of centre, full bleed to the frame.
- r04 fable: scanning crop and winding together so that no turn grazes the frame.
- r02 curator: the ghost under the disk, as one curve instead of a crescent.

## Encoding
- Share of the free half lane that is filled = F/Fmax, linear. Heights in mm compare only within one lane width.
- Free half lane = half the gap minus 0.55 mm, or minus 20% of the gap where lanes are narrow.
- Swings under 0.3 mm are drawn straight, with a transition up to 0.7 mm: the faintest light looks quieter than the linear rule says.
- Wavelength 1.6 mm, constant, no meaning (below the brief's advised 1.8 mm, for a denser flare).

## Gate: PASS
2 pens, 31 strokes, 10.5 m of ink, crowded share 0.002, hotspot 30 mm at (127.5, 97.5), page used 0.87. Smallest gap between turns outside 6M: 1.63 mm. A segment check on the SVG found 0 crossings among black lines.

## Drafts
v1: lanes too even, field too dense, landing under the hole. v2: better lanes, pale flare, stub at lower left. v3: denser flare, but the falling thread ran along the red ring. render.png is the third revision. Each draft has its `_piece.py`.

## Self-score
Hierarchy 8, grid 8, tension 8, negative space 8, pen craft 8.5, legibility 8, depth 8, completeness 9. Science: truth 8, encoding 8, insight 8.

**Weakest points.** The last loop still runs close to the horizon curve over the top, so at first glance it can look like a double outline. The waves fan out at the left tips. The full ring may be marked down by a critic who expects an opaque disk; the owner's note outranks that.
