# SWISS TIME, r04 / opus

One red figure, five rings of black hour blocks, one white bay. All clocks start on the straight red line. While a far
clock makes a full turn, each nearer clock gets only as far as the bent red hand. The white bay between is the lost time.

**Canon: Swiss.** Two pens, no type, no ornament. Sheet 267 x 180 mm, origin bottom left, 1M = 12 mm.

## Which round this builds on
r02 (owner: up). r01 and r03 are down, so r03's whole dial, second clock, hairline arcs and ticks are gone.
Kept from r02: off-centre red disc, left-pointing start line, separate rings of equal 30 degree hours, open lower-left void.
Taken from r03: only the exact curve of clocks, now crossing r02's composition as its main gesture.

## Owner notes
- r01 feedback, "zig zags": there is no serpentine and no parallel-line hatch. Every block is closed loops nested inside its own outline.
- "Boundaries native, not trims": no curve is computed and then masked. Each block is one region bounded by two radii, two
  hour lines, the curve of clocks and, for five blocks, the sheet edge; its lines are level curves of the distance to that outline.
- "Not just lines": the plate is made of solids. The red disc has the tightest pitch on the sheet.
- "What are the other bodies?": there are none.
- No marks.json exists on any round, and r02 and r03 have a vote but no written note.

## r02 critique
1. **Show the lost time.** Argued against the thin arcs: r03 drew them and got a thumbs down. The bay itself is now the
   lost time, enclosed on both sides by red (start above, hand below) and kept empty.
2. **Bend the hands to the true curve.** Done. The five end bars are one continuous hand.
3. **Frame cuts and tone.** Partly. The hole moved so that ring 4 is whole at right and bottom; only its two shoulders meet
   the top edge. The loose closing rules are gone: at the sheet edge the nested loops turn with the block. Pitch opens
   in five steps towards the hole, but the outer three steps are close.

r03 critique: hand and disc are now one shape (ring k of the disc runs on as line k of the hand and of the start line);
black keeps 1.3 mm from red throughout; no diagram in the void.

## Elements
| Element | Where (mm) | Meaning |
|---|---|---|
| Red disc | centre (159, 108), radius 24, pitch 0.505 | horizon, r = 2M |
| Red start line | upper edge y = 108, x = 0 to the disc, 3.5 wide | common start, and the far clock after one turn |
| Red hand | leaves the disc at the top, turns under it, reaches x = 0 with its lower edge at y = 32.8; 3.5 wide | outer edge is exactly r = 2M / (1 - (angle/360)^2) |
| Ring 1 | 2.25 to 2.88M, pitch 1.07 | hand crosses it at 120 to 199 deg |
| Ring 2 | 3.12 to 4M, pitch 0.76 | 216 to 255 deg |
| Ring 3 | 4.5 to 6M, pitch 0.64, touches the top edge | 268 to 294 deg; outer edge is the last stable orbit |
| Ring 4 | 7 to 9M, pitch 0.58, touches the right and bottom edges | 304 to 317 deg |
| Ring 5 | 11 to 13.25M, pitch 0.55, touches the left edge | 326 to 332 deg; the bottom right corner block is this ring passing the corner |
| White joint, rings 1 and 2 | centred on 3M | photon sphere |
| White bay | left, y = 33 to 104 | lost time |

True detail: far from the hole the lost arc length tends to 2 pi M (75.4 mm here), so the hand flattens out parallel to the
start line. Pitch = 0.5 mm / sqrt(1 - 2M/r) at each ring's middle radius: that clock's light, stretched on arrival.

## Proportions and balance
6M + 9M fills the height, which puts the hole at 3/5 of the height and 0.596 of the width. White rings between the outer
bands grow 0.5, 1, 2M. The black mass at right and below is answered by the white bay at left; the red disc sits at the
bay's inner end and its two arms carry the weight back to the left edge.

## Pens and cuts
Black: clocks. Red: horizon, start line, hand. Every stroke is a closed curve. Straight sheet-edge sides occur on five blocks.
Left out by hand rule as crumbs: ring 5's corner beyond 30 deg at the top edge, ring 5 beyond 330 deg, ring 2 beyond
240 deg, ring 1 beyond 180 deg. There the last block stops at an hour line, slightly before the hand.
Pen note: straight sides may hold a back-step under 0.25 mm along the same line, so corners survive the kit's 0.5 mm sampling.

## Gate (final render)
PASS: pens 2, strokes 519, ink_m 41.7, travel_m 2.9, on_page True, page_used 0.67, crowded_mm 18, crowded_share 0.0,
hotspot_mm 53, hotspot_at [167.5, 77.5]

## Drafts
- v1: nested blocks on r02's layout; disc rings wobbled, hand clipped at the right, thin trimmed blocks on the right edge.
- v2: new scale and hole position, true corners; crumb at the top edge, tangle where the start line meets the disc.
- v3: both repaired.
- final: red pitch tightened from 0.55 to 0.505 mm so the disc is the densest form.

Weak points: blocks still meet the sheet edge at top, bottom left and bottom right. The disc's upper right shows small white
slits where the hand's lines peel away from the rings.
