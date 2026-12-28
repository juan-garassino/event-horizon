# LIGHT STANDS STILL: "The Bell" (fable, round 1, Direction B)

## Concept
Two flashes of light, both aimed outward, start a hair inside and a hair outside r = 2. Their wavefronts
(true circles, because a slice of constant Painleve-Gullstrand time is flat) are stacked upward in time.
The outer flash opens into an endless bowl. The inner flash, although it points outward, narrows and shuts
into a dome at r = 0. A red bar rises from the top of the dome: the singularity, all that is left there
afterwards. The horizon is not drawn; it is the thin slot at the foot where the two surfaces almost touch.

## Style canon
ART DECO: one monumental stepped form, exact constant ring spacing, one scarce red accent, no type.

## Cut policy
A ring ends only at the page frame, on the dome's own outline (its far side is hidden by itself), behind
the dome, or on the bowl's cut edge, which is drawn as one continuous outgoing ray. The red bar starts
where the dome closes and ends at the top frame. Nothing ends at r = 2. `finish` spacing is 0: no pen
lifting, no dashes. Occlusion is exact (formula in `physics.bell`), not a depth buffer.

## The bold move
Scale and crop. The brief's seed has a 156 mm dome standing free at x = 95. Here the dome is 200 mm wide
at the foot (kx 50), its axis is at x = 74, so the left frame slices through it and it fills the lower
left 55 percent of the sheet as one dark mass. The time scale is stretched (sheet height 16.5 M, not 22)
so the dome is 117 mm tall. The bowl is drawn every third tick, not every second, so trapped light is
three times as dark as escaping light. The lower right third of the sheet is left bare under the bowl's
edge. r = 0 is drawn as three red lines 0.6 mm apart, so it reads as a bar at 3 m.

Parameters: elevation 8 deg, kx 50 mm/M, sheet height 16.5 M, eps 0.045, tick 0.60 mm, axis 74 mm, bowl every 3rd.

## Mandates and owner notes
- "Not breaking the wall", "polite", "too thin": 38.9 m of ink in 346 strokes; the dome is a solid tone.
- "The hole is too small and too central": the form is 200 mm wide, off axis, cut by the frame.
- "Make it more 3d": the dome hides the bowl behind it and its own far side; rings compress at the outline.
- "Full representations, cut with intention": see cut policy; every end is frame, outline or occlusion.
- "Not far from the science": only wavefront circles and two outgoing rays are drawn; linear r, linear T.
- "Not much text": none.
- Forbidden list: no axes, no line at r = 2, no radial wireframe, no front half of the bowl, dome off centre.

## Drafts
- v1: the brief's seed (31.6 m). Correct, but the dome is a medium object in the middle and close to the bowl in tone.
- v2: kx 48, axis 80, bowl every 2nd (41 m). Monumental, but dome and bowl still too close in tone.
- v3: kx 52, tick 0.58, bowl every 3rd (42.3 m, hotspot 55). Strong contrast; dome slightly oversized.
- final: as above.
- Tested and rejected: tick 0.56 (hotspot 56, FAIL).

## Gate
PASS. ink 38.9 m, strokes 346, pens 2, crowded_share 0.003 (limit 0.03), hotspot 55 mm (limit 55: it
sits exactly on the limit, at the dome's right outline near the foot; tick 0.62 would give margin),
page_used 0.75.

## Honest self-score
1. Hierarchy 8: dome, then bowl, then red bar. The bar is still slight at 3 m.
2. Grid and alignment 7: one vertical axis; nothing else to align.
3. Tension and asymmetry 8: axis at 28 percent of the width, dome cut by the frame.
4. Negative space 8: the bare lower right is shaped by a true ray.
5. Craft for pen 8: long unbroken rings, constant spacing, no lifts beyond ring ends.
6. Concept legibility 7: "one closes, one opens" lands; that both are light aimed outward needs the title.
7. Depth 8: occlusion and compression at the outline; the dome's body is an even tone with no modelling.
8. Completeness 8: the short ring ends along the bottom and top frame are frame crops, but may read as dashes.
9. Mass and surprise 8: heavy; not a textbook picture. A second critic may find the dome body monotonous.
Science: truth 9, encoding 9, insight 7.

## Known weaknesses for round 2
- The slot between dome and bowl at the foot (the horizon) is only about 4 mm and easy to miss.
- The outer two lines of the red bar are pen weight, 0.6 mm off r = 0.
- Truth 4 of the brief (falling things cross with no mark) is not shown in this direction.
