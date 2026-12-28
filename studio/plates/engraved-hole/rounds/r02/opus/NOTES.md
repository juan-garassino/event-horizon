# PORTRAIT OF A HOLE, r02 / opus

The lensed disk as an engraved solid, now 7.2 mm per M (was 6.5), 80 degrees, rolled 16 degrees, disk 6M to 15M.
**Rule: ink is missing light.** The line system was rebuilt; only the lens and flux code comes from r01.

## Owner's words
No marked boxes and no earlier owner review on this poster.

| Quote | What I did |
|---|---|
| "lets try with some" (of the new styles) | Every line on the disk follows its surface and swells: passes 0.56 mm apart grow out of a line and sink back into it. The swelling now runs all round the disk, not only on the right limb |
| "missed balance" | Dark hole near the centre, pale left limb low, dark right limb high; the blue arcs circle all three. Quiet corners upper right and lower left, empty strip along the foot |
| "but also proportions" | Figure 11% larger. Shadow 3√3 M and disk 6M to 15M on one scale |
| "meaningful details, and not just lines" | Photon ring, ghost image below, lensed star arcs, wound cross-contours; each is computed |
| "boundaries need to be created natively", "why they trimmed?" | Added lines grow out of a neighbour ring and rejoin it. Shadow lines run rim to rim or stop at the disk in front. Star arcs are whole |
| "the parallel lines", "zig zags", "45 degree" | The blue diagonal field is deleted. No serpentine |
| "this is offsets?" | Passes run beside their own line only where the light fades; the shadow's rings are no longer offsets of its rim |
| "Too tangent" | Arcs stay at least 4.5 mm from the disk and ghost; a white sliver parts the disk from what it covers |
| "the one-line things" | Both loose threads are gone (see photon ring) |
| "what are the other bodies?" | None. The arcs are background light bent round the hole |
| "more more more" | More rings on the left limb and arch, and a second layer: the lensed sky |

## Critic's technical fixes
1. **"Make the swelling lines truly swell ... Converge each pass onto its parent over 8-15 mm and stagger the ends"**: done. Passes converge
   over 8.8 mm and meet the parent. Ends are staggered line by line; on the right shoulder and the right turn they still follow a loose diagonal, as the light does.
2. **"Remove the blue field's free outer ends ... deleting the hatch is best"**: deleted.
3. **"Make the shadow clearly the darkest form"**: pitch 0.482 mm; 0.47 and below failed the hotspot limit in every position tried. The gain
   comes from opening the rest. Ink measured on the render (8 mm squares): shadow 0.43, right limb 0.30 (0.35 under cross-contours),
   ghost 0.32, arch 0.29, crossing band 0.25, left limb 0.12. No bullseye: the rings centre on a point behind the disk's near side.
4. **"Rebuild the cross-contours"**: 14 curved lines, only on the dark shoulder. They are rows of gas from one radius, wound by orbital
   speed. Lengths differ, each ends on a ring, and the patch thins at both ends. A single pen line cannot itself get thinner.

## Critic's artistic fixes
1. **"Replace the blue 45-degree hatch ... with a true lensed background of whole star arcs"**: 12 arcs, all whole.
2. **"Give the left limb volume"**: closer lines that double at the turn. Still the brightest side.
3. **"Grade one continuous tone ... remove the zebra banding"**: near-even ring spacing on the arch and right shoulder, one smooth tone curve. At the far
   right turn three-line bundles are still visible up close; the gate forbids passes tight enough to fuse.
4. **"One deliberate photon ring with real weight, and enlarge or shift the figure"**: a clean white ring round the shadow, held by a bold three-pass line. Figure enlarged and raised slightly.

## True, and chosen
- True: ring shapes (direct and ghost), flux with Doppler and gravitational shift, positions and lengths of the arcs (exact bending, sky plane 32M behind; its Einstein ring is at 13.3M).
- Chosen: the tone curve; which arcs are kept (random sources, those too near anything dropped); **arc width is not to scale** (true arcs would be fatter).
- The bold ring is the ghost image's outer edge. Inside the opening the ghost's other lines are left out, being squeezed to about 0.5 mm over the top.
- The shadow's ink stops 0.25 mm inside 3√3 M. White inside 6M is paper, though no gas shines there.

## Gate
PASS, exit 0: 2 pens, 340 strokes, 23.3 m ink, crowded_share 0.023 (limit 0.03), hotspot 55 mm (limit 55, **no margin left**).

## Drafts
More than the three revisions asked for: v1 to v7 with code, v8_final = the delivered render. Crops, `crowd.py` (crowded runs in red) and `phase.py` (pitch search) are there too.

## Doubts
- The arcs are the only part that is not engraving-dense; if they distract, delete the "stars" layer and nothing else changes.
- Where many lines merge at the right turn, the paper will take the most ink after the shadow. Test that corner first.
