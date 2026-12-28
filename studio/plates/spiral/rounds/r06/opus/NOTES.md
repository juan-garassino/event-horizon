# Spiral, round 6, opus line: "one line, seen twice" (Direction A, 80 degrees)

**Concept.** One thread is wound over an opaque disk that is larger than the page on the left, the top and the right. It shakes with the light that reaches us: hardest left of the hole, where the gas comes at us. At 6M the light goes out, the thread runs smooth and falls onto the horizon curve. The disk's near edge crosses the lower part of the sheet, and below it hangs the same thread a second time, in red: its image by light that went under and round the hole. The red thread shakes too, on its left side, by the same law.

**Settings.** 7.6 mm per M, hole at (201, 101.6) mm. Lane = 1.5M / ((Fe/Fe_max)^(1/3) + 3/r) per turn: 1.13M at its tightest, 3.0M at 6M. The thread starts off the page, on the right, at r = 35M.

## Cut policy
Lines end only:
1. at the page frame, 15 mm from the edge;
2. on the horizon curve: the thread, once, at (230, 94) mm;
3. behind the disk: the red bowl's arcs end on the disk's nearest turn, and the red arch's feet end on its innermost turn outside 6M.

The thread's outer start is off the page. The near edge is the thread's own outermost turn, running frame to frame, not a rim drawn round the disk. No automatic pen lifting; `to_page` drops frame slivers under 15 mm.

## New ideas
- **The complete second image, under an opaque disk.** Rounds 4 to 6 so far had either no lower ghost or a ring drawn through the disk. Giving the disk a near edge on the page makes the lower ghost visible honestly, and it is the thread itself, not one circle.
- **The wave's length is the light's own (Wien's law).** The gas glows as a black body, so observed flux goes as observed temperature to the 4th, and wavelength as F^(-1/4). On the page: 1.4 mm at F = Fmax, 2.2 at 0.17, 3.0 at 0.05, 3.7 at 0.02. Bright light is tall and short-waved, faint light low and long-waved. In r05 the length carried no meaning.

## Kept
- r05 opus: winding tied to the glow, rounded meanders, wave phase set to mid swing at the frame, the lower ghost the owner asked for.
- r04 opus: swing curves, now exactly along the thread's normal.
- r04 and r05 fable: the quiet, open centre and the ghost cut on the drawn thread.
- r02 curator: the red bowl under the disk, without the saucer's side tips.

## Owner's feedback
- r05 opus, "here we are getting there": same viewpoint, same thread, same flare; the changes are the lower ghost, the wave and the ending.
- r03, "its missing the bottom part": I read this as the ghost below the hole. It is now whole: 18 arcs.
- r02, "respect too much the boundaries of the disk", "cut the lines with intention": three sides bleed off the page. The near edge is the one boundary shown, and it is there because it reveals the bottom part. This is the choice to veto if the owner wants lines to the bottom frame as well; the lower ghost would then have to go, or be seen through the disk.

## Critic mandates (r05 opus)
1. **Cut the ghost at the disk.** Done: no red line crosses the disk outside 6M. The arch ends on the innermost turn at (155, 107) and (246, 105) mm. I did not drop the bowl, because the owner asked for it; it is now outside the disk instead of across it. The arch does cross the falling part of the thread, which is transparent gas (allowed by the brief).
2. **Flare to tone, continuous fade, no stair-step.** Ink in the worst 5 mm cell rose from 30 to 38 mm (limit 45): tighter lanes, shorter waves at the peak, 0.8 mm paper between turns (was 1.1). The fade is continuous: swings are drawn down to 0.08 to 0.28 mm (was 0.3 to 0.7), and faint waves are longer. The shoulders still show small steps close up: the renderer samples lines every 0.5 mm, and a low wave on a diagonal looks stepped.
3. **Weak line ends.** The highest full arch now has its top at y = 17.4 mm and the next one leaves through the frame; I kept that spacing (3.9 mm between turns there), so the 10 mm of clearance was not met. The thread now lands on the open right flank of the horizon at 27 degrees. Its distance to the curve is 2.6 mm or more until the last 5 mm, then it closes. Seam ticks are gone: the horizon's seam sits under the landing, and the red ring no longer exists.

## Encoding
- Share of the free half lane that is filled = F/Fmax, linear, same scale for both images. Heights in mm compare only within one lane width, so the red wave is low (0.5 mm at most) because its lanes are about 2 mm wide.
- Free half lane = half the gap minus 0.4 mm, or minus 17% of the gap where lanes are narrow.
- Over the hole all second images from 6M to 35M fall within 0.73 mm, so one red curve (r = 9.55M) stands for them, drawn still.
- The disk's outer radius (about 32M in front) is a choice, as in Luminet's picture.
- Wavelength 1.4 mm at the peak is below the brief's advised 1.8 mm.

## Gate: PASS
2 pens, 44 strokes, 11.5 m of ink, crowded share 0.0, hotspot 38 mm at (122.5, 97.5), page used 0.72. Smallest gap between turns outside 6M 1.49 mm; tallest swing 7.6 mm. A segment check on the SVG found 0 crossings among black lines and 0 among red lines.

## Drafts
v1: first version, thread landing on the left flank, looser winding. v2: larger, tighter, landing lower right (its settings: hole (201, 94), LAND 460, wavelength 1.5). v3: the final picture except for a seam tick at the bottom of the horizon curve. Two further trials went to a scratch folder: one is v2, the other is not kept.

## Self-score
Hierarchy 8, grid 8, tension 8.5, negative space 8.5, pen craft 8.5, legibility 8, depth 8.5, completeness 8.5, mass and surprise 8. Science: truth 9, encoding 8.5, insight 8.

**Weakest points.** The landing is a hook at the right end of the horizon, so the fall needs a second look. The red bowl competes with the flare for first place at 3 m. The flare is mid grey, not black.
