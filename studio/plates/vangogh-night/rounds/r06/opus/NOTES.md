# vangogh-night r06/opus

**Concept.** One calm painted night runs across the sheet. A river of gold light arrives level, splits at the hole, squeezes
along a ring round it and closes again behind. Only the hole bends the sky.

Render: exit 0, gate PASS. 3452 strokes, 32.6 m of ink, 6 pens, crowded share 0.0, hotspot 47 mm, 31 crash ends of 6898.
Positions below are mm from the top-left corner. Hole centre (180, 115), shadow radius 22, ring of light (Einstein ring) radius 51.

## Owner's notes

There is no `marks.json` for this poster, so there are no boxes to answer. The only written note is on r02.

| Owner's words | What I did |
|---|---|
| "single traes but is amazing! and is not blakchgole because is not deforming the space" (r02, thumbs up) | **Single traces:** every mark is one open line drawn once. **Deforming the space:** the far sky is now almost level with one long wave, so the bend can only come from the hole. The river splits near (129, 125), passes above and below the shadow, and closes near (229, 104). Inside the ring lies the small mirrored copy of the same sky. Two stars close behind the hole are drawn out into pairs of opposite gold arcs: (149, 55) with its small partner (199, 151), and (206, 168) with its small partner (161, 75). |
| "the Van Gogh ones need to be single traces, not the recreation of the thicker one" | No capsules, hairpins or doubled passes. Tone comes only from how close and how long the strokes are. |
| "the Van Goghs need a bit more variety of colours and maybe more spacing" (on r04) | Six pens: ochre 16.5 %, orange 16.5, light blue 11, blue-green 6.5, deep blue 19, dark 30.5 (share of ink). Median gap in the far sky 1.38 mm (r04 1.17, r05 1.39), about 0.9 mm along the ring, about 0.55 mm in the hole. |
| "going in the right direction but the colours need to be a bit more mixed" | Pens are chosen in clusters of 1 to 4 neighbouring strokes. Each cluster takes the pen that its neighbourhood lacks most, against six shares that change smoothly across the currents. In a 20 mm patch the leading pen has a median of 45 % of the ink, the second 28 %, and the smaller of warm and cool 16 %. Ochre and orange run through the blue night, light and deep blue through the gold. Blurred, the sky is still blue and the river warm. |
| Ranking: r04 first, then r03, r01, r02 | From r04 I kept the gold river, the dark sweeps beside it, the bright ring round the shadow and the dark hole. |

Standing notes in STUDIO.md: "too crashing", "the cut! instead of tangency merges", "what's inside?" the hole.
No stroke is cut at a boundary. A stroke that would run into a crossing one is lifted earlier. The currents stop at their own ragged
distance from the margin. The hole holds dark curved strokes on a stated spacing law (below).

## What the strokes follow

- **The true part.** One function over the whole sheet: the height across the currents of the unbent sky, read through the exact
  Schwarzschild lens for an observer at r = 25 M. I checked the lens against a separate integration of the ray equation
  (`drafts/check_lens.py`): largest error 0.00008 rad, the ring agrees, and the shadow's rim has impact parameter 3 sqrt 3.
- **Chosen by hand.** The sky itself: the 9 degree tilt, the wave, the colour bands, the places and sizes of the stars. The sky behind the
  viewer, painted as a whirl; its image is the gold ring round the shadow. The mix of pens and up to a few degrees of hand slant.
- **The hole.** No light, so no lens. Circles at the rim turn into ovals round a short slit lying low and left of the centre.
  Spacing grows from 0.47 mm at the rim to 0.51 mm in the middle.

## Critic's fixes on r05

| Fix | Result |
|---|---|
| White tears beside the shadow | Nearly closed. Strokes shorten to 2-4 mm as they converge at (157, 119) and (204, 112). A pocket of about 2 mm is left at each. |
| Hole fill: coverage 0.50, staggered lifts, focus nearer the centre | Lifts are staggered and the focus is 0.24 of the radius off centre. Coverage is 0.47 (r05 0.40, r04 0.51), so it **misses the 0.50 asked for**. Spacing opens less than the critic's 0.70 mm, because that would make it paler still. |
| Taper the lensed arcs | They narrow row by row to one or two strokes. |
| Kinked, stray and lone strokes | A stroke may bow only one way. A few short dashes remain at the right junction, (204-212, 108-120). |
| Only the hole bends the sky | Seven far stars in three sizes instead of thirteen. The current runs straight again one row beyond each. They are still small broken rings, not strokes in the flow: with strokes in the flow they stopped reading as stars. |
| Rows of gold round the shadow | Three to four rows, opening from about 0.55 mm. |
| Dark masses, uneven stroke length | Two dark sweeps hold the river, above and below. Strokes are 2-6 mm at hard turns and up to 14 mm in the calm sky. |
| "One hue family" per current, "at most four warm sparks" | **Followed only as the leading colour.** The owner asked for more mixing, and that comes first. |
| A full blue-green current | At the bottom left (20-125, 178-195), and again at the top (90-130, 17-30). |

## Where instructions disagreed

- The task text says at most 3 colours. The owner's newer note allows up to six pens, so I used six.
- STUDIO.md suggests about 2000 to 3200 strokes. This has 3452: under the style's limit of 4500, and more open than r04.

## Crash ends: 31, more than r05's 18

18 lie in the innermost 3 mm of the hole and 13 in the small star rings. There are none anywhere else, including the junctions. In both
places lines turn so tightly that a tip prolonged straight for 1.5 mm must meet the next ring. I tried three ways to lower the
count. Two (v17: 24, v18: 20) left a white eye in the hole. The third (v16: 27) looked like a paper clip. I kept the evenly filled one.

## Balance

The hole sits near the golden section of the width. Its dark disc, right of centre, is answered by the long river and the big star
at the top left. The shadow is 22 mm against 51 mm for the ring, and stars are 6 to 16 mm, so nothing competes with the hole.

## Weak points

- Mixing makes the gold and the black softer from afar than in r04.
- The two pairs of lensed arcs read close up. From afar the two large arcs show, but the small partner at (199, 151) is only two or three gold strokes and easy to miss.
- The hole is slightly paler than r04's.

Earlier renders and their code: `drafts/v01` to `drafts/v18`. The final render is v15.
