# Spiral, round 10, line opus-a: "Two threads, one hole"

Finishes r09/opus-a. Positions are mm from the top left of the sheet.

**Concept.** Two pen strokes. Black draws the edge of the picture, leaves it as a trembling thread, winds round the hole, goes still, falls, and is wound up on the hole itself. Red rises from the bottom edge, grows a body, passes in front of the black, falls, and slides into the rim of the hole.

## Kept from the anchor
The tilted sling, seen from 74 degrees; the black entry at the top left, the wide left flank, three front lanes and one still turn; the red lobe under the hole and the red entry at the bottom right; one tremor scale for both pens; exactly two strokes.

## What is inside the hole, and why it is true
**The horizon itself.** The dark oval is where our lines of sight reach the horizon before they cross the plane of the disk. Its edge is the horizon's equator. Inside it is the half of the horizon that faces us, up to its pole at (154, 92).
- The black line lands on that equator near (172, 77), follows it for most of a turn, then climbs one turn for every 4.5 degrees of latitude. Every point is where that line of sight lands.
- Bent light packs the turns at the far rim (0.5 mm apart at the upper left, 1.2 mm below). That is why it looks like a dome. No shading was added.
- Seen from outside, nothing is ever seen to cross the horizon: what falls in fades and freezes there. So the thread piles up on the hole and does not stop at an outline.

**Why red ends on the same rim.** Red is light that crossed the disk plane once on its way. On the hole, that light shows only the underside of the horizon, and the underside ends exactly at the oval. Red lands on the far image of the equator, runs over the underside (latitude -88 to 0 degrees) and comes out at the oval.

**Checks** (`horizon.py`): landing angles agree with direct integration of the light path to 2e-10 rad; the "crossed once" rule holds in 36 directions.

## Owner notes, one by one
- **"siii! this BUT BEEEETTER and we are at 90%"** (r08/opus-b, r09/opus-a, r09/opus-b): same picture. The work went into the red line, the crossings, the hole and the entries.
- **"the red and balck shoudl be always visible not the black coversin the red? why it cuts?"** Neither line is ever cut or hidden. At the left crossings, (127, 140), (133, 149) and (145, 157), red passes in front as a full band. The black goes thin there and runs between two red strands.
- **"both shouydl be more continues like one line drawing"**: 2 strokes on the sheet, one per pen. Neither crosses itself. The frame belongs to the black stroke.
- **"the red is cut"**: red is one line from (217, 195) to (157, 116).
- **"the black is not super continues we it gets to the horizon"**: there is no join any more. It lands along the top of the rim and keeps going as the winding of the hole.
- **"the lines start to much out of nowhere is not fluid"**: black peels off the drawn top edge at (33.5, 15), already trembling 2.5 mm. Red leaves the bottom edge at (217, 195), trembling 0.5 mm, and grows.
- **"its missing the bottom partt!"**: the lobe is whole, from (120, 105) down to y 165 and up to (209, 111), and now has a body up its left side.
- **Red never clotting over the hole**: two passes, not three. They are 2.1 mm apart at the closest place, near (173, 70), and open to 5.5 mm on the left.
- **"cut the lines with intention"**: see the cut policy.
- **"whats inside"** (written on other plates): see above.
- **Mass, depth, no text**: 21.5 m of ink instead of 15.1; bands up to 16 mm wide; one band passes over another; no text.
- **"dont go far from the science neither"**: tremor height is now the amplitude of the light, the square root of its brightness.

## Critic mandates
**r09/opus-a**
1. *"stop cutting the red wave where it meets the black. Let its height follow the light up the left foot"*: done. Red grows without a step from 2 mm over the hole to 10.4 mm at (136, 152). The anchor's rule that the disk hides red's tremor is gone.
2. *"cut the three bunched red turns to two, at least 3 mm apart, and end red in one long visible tangent merge at the hole's edge"*: two turns, and the merge runs from about (129, 95) to (157, 116). **3 mm is reached only from (144, 75) leftwards.** Over the top it is 2.1 to 2.5 mm, because the lens squeezes everything from 6M outwards into about 1 mm there.
3. *"part the black wave by about 1 mm each side of the red ... without lifting the pen"*: done, 0.95 mm on each side. The black strands beside the gap turn to lie along the red.

**r09/opus-b**
1. *"open the three strands ... or cut to two passes, by changing the winding and not by faking positions"*: done with the winding. Red now falls as if from rest far away, so it lands before it reaches the top.
2. *"move the merge off the black ribbon to clear paper"*: done. The merge lies on bare paper left of and below the rim.
3. *"Bring the black in at a steep angle with its wobble already alive at the frame, and give the red entry the same treatment"*: done. Red is faint there because its light is faint.

## Pens
- **Black**: light that reaches us without having crossed the disk plane earlier. One exception: the same stroke also draws the frame, the edge of the picture.
- **Red**: light that crossed the plane once, going round the hole.

## Cut policy
A line begins at the frame. It ends on the horizon: black at the pole, where its spiral closes, and red on the equator, 0.17 mm from the black line. There is no other end. The black thins to a bare line beside the red, but it is never lifted.

## True, and chosen
- **True:** every position outside the hole follows exact light paths, and both threads fall freely inside 6M. The tremor is 16.5 mm x sqrt(F / Fmax), with F the observed light.
- **The windings outside 6M** are chosen for the pen; they are not gas orbits. Black and red are two threads, not one seen twice.
- **The lines on the hole** (black's winding, red's path over the underside) are lines drawn on the horizon's surface and seen correctly. They are not paths that matter follows.
- **Red in front of black** is a drawing convention. An opaque disk would hide the red there; here the disk is transparent, because the owner wants both lines visible. Within about 1 mm of the red, black's height is not light.
- **Landings** are rounded over 0.1M. Red leaves the plane at r = 2.08, not exactly 2.
- **Strand direction and wavelength** carry no meaning.

## Gate: PASS
2 pens, 2 strokes, 21.5 m of ink, travel 0.1 m, crowded share 0.001 (limit 0.03), hotspot 52 mm at (87.5, 157.5) (limit 55). Least paper between trembling turns: 1.75 mm. The black ribbon stays about 7 mm inside the frame on all four sides.

## Drafts
v1 (first weave, tremor starts still), v2 (cleaner weave, front lanes touch), v3 (new winding, no frame), v4 (frame; the dome's kink fixed), v5 = render.png. That is one re-render more than asked. `drafts/noframe/` is the final sheet without the drawn frame, in case the owner prefers it. Full-size crops are `drafts/crop_*.png`.

## Self-score
Hierarchy 9, grid 8.5, tension 8.5, negative space 8, pen craft 9, legibility 8.5, depth 9, completeness 9.5, mass and surprise 9. Science: truth 9, encoding 8.5, insight 8.5.

**Weakest points**
- The lower right corner is quiet, and the red entry sits 35 mm further left than in the anchor. That is the price of a red that still trembles at the frame.
- The square root softens the left-right contrast: right-hand tips are about 4 mm against 16 mm on the left.
- Red and black strands open slightly like petals after the lowest crossing, near (155, 160).
- Very close up, the faint red tremor on the right looks like small steps, because the renderer samples every 0.5 mm.
