# PORTRAIT OF A HOLE, r01 / opus

The lensed disk as an engraved solid. Scale 6.5 mm per M, seen from 80 degrees, rolled 16 degrees, disk from 6M to 15M.
**One rule for the disk and its ghost: ink is missing light.** Bright gas is bare paper; faint gas swells to near-solid black.

## Owner's request and standing notes (no earlier rounds, no marked boxes)
| Quote | What I did |
|---|---|
| "lets try with some" (of the new styles) | Engraving: every line on the disk follows its surface and swells. A line gains up to four extra passes on each side, 0.50 mm apart; each pass starts touching its line and swings out. Cross-contours appear only in the deepest shade |
| "missed balance" | The solid shadow and the dark right limb are answered by the blue night behind the bright left limb. Light limb on dark ground, dark limb on bare paper. The foot, the upper right and the left edge stay empty |
| "but also proportions" | The hole sits at 0.6 of the plate's width. Shadow 3√3 M and inner edge 6M are true to one scale |
| "meaningful details, and not just lines" | Full tonal range: about 5% ink on the brightest gas, 57% on the dark limb, 62% in the shadow (measured at 0.3 mm pen) |
| "boundaries need to be created natively" / "the trims" | Disk lines are whole rings. Finer rings branch off a coarse ring and rejoin it. Ghost, shadow and sky stop only where the disk covers them. The sky fades out in staggered free ends, not at a frame |
| "the parallel lines", "zig zags" | No serpentine, no straight hatch block. The sky lines are nearly parallel far from the hole; they are there to be bent by it (see doubts) |
| "this is offsets?" | Extra passes are offsets of their own line by nature, but they open and close with the light, so no outline is nested |
| "Too tangent" | The sky keeps about 0.55 mm clear of the disk's edge; the shadow keeps 0.45 mm clear of the disk in front |
| "Lone thin lines" | One is left on purpose: the thin arch over the shadow is the ghost image squeezed to about 1 mm |
| "what are the other bodies?" | There are none |
| "more more more" | Second layer of physics: the ghost below, the bent sky, the radii in the shade |

## What is true
- **Rings:** direct image and ghost, by quadrature of the photon orbit, no table.
- **Tone:** observed flux with Doppler and gravitational shift (package formula), then a square root so it reads as print tone.
- **Cross-contours:** radii of the disk. The lens keeps a point's bearing, so they stay straight and aim at the shadow's centre.
- **Sky:** straight rulings on a plane 15M behind the hole, bent by the exact deflection angle.

## What is a choice, not a measurement
- The sky's darkness is only a ground for the bright limb. It is left out below the disk and behind the dark limb.
- Inside the Einstein ring the sky's second image is not drawn.
- The two white bands beside the shadow (inside 6M, and between shadow and ghost) carry no disk light. By the ink rule they
  should be dark; they are left as paper so the shadow keeps its edge.
- The disk ends at 15M; a real one need not.

## Found on the way: an error in the shared table
`studio/tables/i80.npz` (`b0`) is off by up to 0.22M near bearings 68-83 and 277-292 degrees at small radii. It shows as a dent in
the disk's inner edge. Elsewhere it agrees with my quadrature (median difference 0.0001M), and the ghost table agrees everywhere
(0.0004M). Check: `drafts/check_lens.py`. I did not touch the kit. Other plates that use this table may have the dent; not checked.

## Gate
PASS, exit 0: 2 pens, 325 strokes, 24.0 m ink, crowded_share 0.015 (limit 0.03), hotspot 55 mm (limit 55, so **no margin left**).

## Drafts (in drafts/)
More than the three revisions asked for: v1 to v10 are kept, with their code. v1 to v3: passes with kinks, sky cut by the page edge.
v4: sheared threads as cross-contours, muddy, gate failed. v5: straight radii, dent in the inner edge found. v6: exact lens.
v7 to v10: sky ends, joins, hotspot. `crowd.png` marks the crowded runs in red.

## Remaining doubts
- The sky's free ends are the loosest part. If they read as "lines that just stop", make the sky smaller before removing it.
- At 30 cm some passes in the dark limb start or stop abruptly beside a neighbour.
- The lower half of the shadow meets the disk's front edge at a flat angle, so a few rings end as thin slivers there.
