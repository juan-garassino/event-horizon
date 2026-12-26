# THE BLACK SUN, round 7 (opus)

Kept from round 6: composition, flow function, spacing, six pens, single traces. New: how every stroke gets its pen, the hole, and a rule for where a
stroke may end. The flow function PSI and the way strokes grow beside each other are carried over on purpose, because the owner asked for a bit more
mixing, not a new poster. The strokes themselves fall in slightly different places. Positions are mm from the sheet's top-left corner.

## Owner's words
There are no marked boxes (`marks.json`) and no `feedback.md` for this poster.
- **"Going in the right direction but needs to be a bit more mixed, the colours".** Each place has a recipe of six shares that changes smoothly.
  Strokes take pens in clusters of 2 to 5 neighbours, each time the pen most lacking within about a centimetre (class `Palette`).
  Light blue and red now sit in the ochre, ochre and orange in the night, and orange, ochre and light blue in the red stream.
- **"A bit more variety of colours and maybe more spacing".** Strokes by pen: 562 ochre, 509 orange, 199 red, 821 light blue, 870 deep blue,
  260 near-black. Median gap outside the hole 1.37 mm (round 6: 1.38); left of the hole 0.84, right 1.27.
- **Every mark one single pen trace.** All 3221 marks are one open line drawn once. Half are under 6.0 mm, 95% under 10.5, longest about 14.

## Shares per 20 mm patch
By ink length, hole left out (`drafts/shares.py render.svg -v` lists all 85 patches). "Contrast" is a warm pen in a blue-led patch, or the reverse.

| | round 6 | round 7 |
|---|---|---|
| leading pen, median (10th to 90th percentile) | 57% (41 to 80) | 50% (34 to 64) |
| related pens, median | 30% | 34% |
| contrast pens, median | 2% | 12% |
| patches with one pen over 70% / over 80% | 19 / 9 | 1 / 0 |

- Inside the ochre (x 110 to 150, y 70 to 110): ochre 53 to 68%, orange 20 to 27, red 0 to 7, blues 7 to 18. On target.
- The median leading share is under the canon's 55 to 65%, because many patches straddle two zones: gas and night, ochre and orange, or the two
  blues, which are nearly equal along the bottom. The one patch over 70% is deep blue at (90, 30), 75%.
- Physics as average hue: approaching side ochre 53, orange 24, red 4; receding side ochre 16, orange 48, red 18 (round 6: 84/11/1 and 3/68/20).

## The hole (second fix)
No closed rings except its outline. Strokes leave the outline almost along it (4 degrees), turn up to 34 degrees inward on the way down and 22 at the
depth, near (170, 104), about 6 mm up and to the right of the shadow's middle. They sink in the sense the gas turns. Gap 0.61 mm (round 6: 0.67), so it
is still the darkest form. About a fifth of its strokes are deep blue, mostly near the outline, so it darkens towards the depth.

## Which function the lines are level lines of
- **Gas and night:** PSI. Near the hole it is r, the radius of the gas seen there through the bent light; further out r is stretched smoothly into the
  stream and the eddies are added. Each stroke leans at most 5 degrees from it.
- **Hole:** not level lines. The strokes are pieces of spirals that cross the level lines of a smooth function U (class `Well`) at the angles above.

## True and by hand
- True: r at each point (light paths solved from u'' = 3u^2 - u), the hole's size, the inner rim, the arcs above the hole, what hides what.
- The gas recipe follows observed temperature (flux^1/4). A single stroke's colour is not a measurement; only the average is.
- By hand: the recipes, stream path, eddies, outer edge, night colours, the hole's inner strokes, the last millimetres of the arcs, and spacing.

## Balance
The dense ochre left of the hole is held by the dark blue current at upper right; the large lower-left eddy by the small upper-right one. The white
crescent over the hole is the quiet place.

## Crash ends: 15 of 6442 open ends (round 6: 10)
All 15 are within about 4 mm of the hole's depth, where the spirals run together and a stroke's end points at the next one. Draft 3 had 0, but only by
leaving white holes in the middle of the hole, so I went back. The rest of the sheet has 0 (round 6: 6 outside the hole): a stroke that would
point into a neighbour is not placed, and another is tried there.

## Gate
Exit 0, PASS: 6 pens, 3221 strokes, 21.6 m of ink, crowded_share 0.0, hotspot 38 mm.

## Drafts
v1: too mixed, the sun fell apart and blue circled the hole. v2: recipes calmed. v3: no crash ends, but white holes in the hole. v4: final (three
revisions). Between v3 and v4 the hole alone was tried in 18 small variants, not kept.

## Weak points
- A few small white pockets remain where strokes did not fit, the largest near (101, 114).
- One light-blue arc sits against the hole's lower right corner.
- The outermost strokes still end as free tips pointing outward.
- Pen travel is 90 m (round 6: 65), because each pen now visits the whole sheet. Not plotted.
