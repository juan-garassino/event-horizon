# SWISS TIME, r07 / opus

One clock falls into the hole and is struck, like a strobe photograph, at equal ticks of OUR time. The strikes pile up outside
the rim, the hand turns less and less and stalls just short of twelve, and the clock's light thins out. Along the top, its own
half-hourly flashes reach us further and further apart.

**Canon: Swiss.** Two pens on white, no type, one huge disc, one diagonal, one row. Sheet 267 x 180 mm, 1M = 30 mm.

## Owner notes
- **"this needs to be rethink"** (r05), and only r02 liked: the r06 idea stays, because the critic judged it a real rethink. There is
  no ring of tiles and no dial of segments. Taken from r02: line pitch that opens as light is stretched, and solid bars as hands.
- **"zig zags"** (r01): no joined hatch. Discs are rings; bars are an outline plus lines along their length.
- r03, r04 (rejected, no comment): nothing kept. **Boxes:** there is no marks.json on any round of this poster.

## Critic, technical fixes
1. *"Pile-up: remove the one- or two-stroke sliver; each crescent at least 3 mm wide with 4+ strokes"*: done. Drawing stops when the
   next strike would be nearer than a hand's width (3 mm). The narrowest crescent is 4.5 mm wide at its middle, with 4 strokes
   and its closing edge. Ring pieces that only graze an edge are not drawn.
2. *"Fifth and fourth hand are sliced"*: done. All eight hands lie on top of all the clocks, whole from foot to tip.
3. *"Remove stray red hub arcs; one clean hub radius"*: done. Every clock's rings start at 3.0 mm, clear of the hand's foot.
   Where a neighbour or a hand covers part of a hub, the rest of its rings still shows as arcs.
4. *"Hole's hand: outline doubles with ring strokes"*: gone with the hand. Rings now stop 0.4 mm short of any drawn edge.

## Critic, artistic fixes
1. *"Make the freeze the climax: at least two more whole hands"*: done. Three whole hands follow the fifth. The hand now starts at
   seven, so its steps shrink visibly: 34, 32, 28, 23, 17, 9, 4 degrees.
2. *"Settle what the black disc is"*: its red hand is removed. It is only the hole.
3. *"Hole darkest; open the frozen clock's pitch"*: hole pitch 0.60 mm at the centre to 0.495 at the rim (0.49 measured hotspot 55,
   exactly the limit). The clocks open from 0.56 to 2.17 mm.
4. *"One second true layer: light signals arriving ever further apart"*: done, ten red bars at top right. Lower left stays empty.

## Standing rules
- **Balance.** The black disc at lower right answers the dense red clocks at upper left. The row of bars fills the upper right
  lightly; the lower left is the quiet zone.
- **Proportions.** Hole 120 mm = 2/3 of the height; clock 45 mm = 1/4. Bars are 22.5 mm tall, so they stand level with the first
  clock's centre. The row starts on the left third and ends flush with the hole's right side.
- **Native boundaries.** Nothing meets the frame. A clock ends on its own rim or on the rim of the next strike.
- **Too tangent.** Strikes overlap clearly. The last clock bites into the hole.
- **Every body explained.** One clock seen eight times, one hole, and the clock's flashes in the clock's red.
- **Lone thin lines.** None. The last clock is thin on purpose, as a family of ten rings.

## What is exact
Fall from rest at infinity: dr/dt = -(1 - 2M/r) sqrt(2M/r); own time dtau/dt = 1 - 2M/r; flash spacing du/dtau = 1/(1 - sqrt(2M/r)).

| Strike | r (centre) | step to next | its own hand | sqrt(1 - 2M/r) | ring pitch |
|---|---|---|---|---|---|
| 0 | 6.96M | 28.1 mm | 7.00 | 0.844 | 0.56 mm |
| 1 | 6.02M | 28.1 | 8.15 | 0.817 | 0.57 |
| 2 | 5.09M | 27.2 | 9.22 | 0.779 | 0.61 |
| 3 | 4.18M | 24.8 | 10.16 | 0.722 | 0.65 |
| 4 | 3.35M | 19.7 | 10.94 | 0.635 | 0.75 |
| 5 | 2.69M | 12.3 | 11.49 | 0.507 | 0.93 |
| 6 | 2.28M | 5.6 | 11.80 | 0.352 | 1.30 |
| 7 | 2.10M | (2.0, not drawn) | 11.93 | 0.215 | 2.17 |

- **Flashes.** One for each half hour the clock itself counts, 7:00 to 11:30, placed by arrival time. Gaps grow from 13.7 to
  35.3 mm. The flash at its twelve, sent from the horizon, never arrives.

## Honest limits
- Clock size is a symbol; only its centre is at the true r. That is why the last clock overlaps the hole.
- Ring pitch uses the gravity part of the redshift only, 0.47 mm / sqrt(1 - 2M/r), rounded to whole rings. The clock's speed away
  from us would stretch its light more.
- Strikes are at equal Schwarzschild time t; light travel time is left out there. The flashes do include it.
- The row of flashes has its own time scale and does not line up with the clocks below it.

## Gate (final render)
PASS: pens 2, strokes 550, ink_m 32.7, travel_m 10.0, crowded_share 0.0, hotspot_mm 52, on_page True.

## Drafts
- v1: hand from six, six hourly flashes. The first hand cut its neighbour's rim; the row was thin; ragged ends at the hole.
- v2: hand from seven, ten flashes, denser first clocks, closed edge at the hole. Crescent tips open, grazing slivers left.
- v3: tips closed, slivers gone, but a band of rings missing beside the first hand. The final render restores it.
