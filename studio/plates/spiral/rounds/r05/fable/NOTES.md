# ONE LINE, Direction B "the signal" — r05, line fable

## Concept
One thread enters at the top of the sheet, winds three and a half times round the hole and falls in. The disk is seen at
60 degrees through the bent light of the hole. The winding is self-similar: every turn is exp(0.45) = 1.57 times wider
than the one inside it, so the lanes are tight at the hole and open towards the frame, and the figure reads as one spiral,
not as rings. The thread shakes as a signal: crest height is linear in the light that reaches us (10.5 mm at F = Fmax),
and the wavelength is 6.4 mm x (1+z) measured along the thread, so the waves are tall and short on the left, where the
gas comes at us, and low and long on the right. Crests are round loops (straight flanks, circular caps), not needles.
At 6M the light goes out, the thread is still, makes its free-fall turn and ends on the horizon curve. One red curve, the
ghost, arches over the hole and stops where the disk hides it.

## Cut policy (as applied)
- **Page frame.** The thread is three strokes, cut only by the frame: (99,15) -> (282,171), (282,49) -> (282,126),
  (282,96) -> horizon. All five frame crossings are steep; at each the wave is within 0.6 mm of its mean line (the phase
  of the wave was chosen for that), so there are no sliced crests or hooks. No turn grazes the frame: on-page ink away
  from the crossings stays about 5.7 mm or more inside it. No sliver was dropped: the next turn out misses the bottom-left
  corner by about 3 mm, so there is no corner arc at all.
- **Horizon curve.** The thread ends on it once, at page (215.2, 110.6) mm, 0.04 mm from the drawn curve, on the right
  flank of the oval. The horizon curve is closed.
- **Behind the disk.** The ghost is walked from the top of its arch down each side and ends where it touches the DRAWN
  thread's innermost turn with r >= 6: page (161.9, 125.3) and (224.2, 139.8) mm. It never ends on bare paper.
- No other end: none at 6M, none at an outer radius, no spacing lifts (no fourth tuple item). The thread is computed out
  to where it has left the page for good (r = 29.9 M at the top frame) and keeps going beyond it.

## Kept from earlier candidates
- r04 fable: 60 degrees, linear crest scale, Doppler wavelength, hole right of centre and the loud left flank the critic
  praised; the ghost cut on the drawn wave (`ghost()`).
- r04 opus: the idea that the wave should not swing along rays from the hole but along a family of curves that never
  meet (its "swing curves"), and its depth from lanes that open with distance. I use a different, closed-form family.
- r03 curator and the owner's notes: lines leave through the frame; the front of the disk below the hole is on the page
  (r03 feedback "its missing the bottom part": three turns pass below the hole here, none is removed).

## New ideas (none tried before on this plate)
1. **Self-similar spacing law.** dr/dturn = 0.45 r (in `P.thread` terms pitch 2.7, growth 0.45). Earlier candidates had
   near-even lanes (r04 fable: pitch 2.8, growth 0.2). Level with the hole on the left the turns sit at r = 27.6, 17.6, 11.2 and 7.2 M, so the lanes run 10.0, 6.4
   and 4.1 M, then the still turn, then the horizon: the eye is carried inward and the disk recedes.
2. **Round-capped wave.** `wave()` draws each crest as two straight flanks closed by a circular cap of radius
   0.23 x wavelength (1.2 mm or more), so tips are true curves at the renderer's 0.5 mm step. A sine of the same height has
   a tip radius of about 0.06 mm, which is what printed as flat two-cornered facets in r04. Height is still exactly
   AMP x F/Fmax; low waves (under about one cap radius) stay plain sines.
3. **Analytic swing curves.** The wave is moved along curves dy/dx = p y/x about the hole (p = 1, a ray, level with the
   hole; p rising to 2.0 above and 4.5 below). Curves of this family never meet, so crests cannot cross, and they stand
   close to upright on the turn: crest-weighted lean 7 degrees above the hole and 11 below (a trial with plain rays above and p = 1.7 below gave 8 and 21).
4. **Wavelength along the thread, and the phase tuned to the frame.** Wavelength is measured on the thread's own mean
   line, and the one free phase is set so every frame crossing falls near a mean-line crossing.

## Critic mandates (r04 fable) and owner feedback
1. *Make the fall read.* phi6 = 0.90 moves the landing from the lower-right tangency to the right flank of the horizon
   oval, where the thread arrives from outside round the end of the oval at 33 degrees. I scanned all phi6: the largest
   angle the free-fall path can make with the horizon curve at 60 degrees is 36 degrees (in the disk plane it is fixed at
   29 degrees by the geodesic), so a steeper landing would be a lie. The narrowing is now visible: lanes 10.0, 6.4, 4.1 M,
   then the still turn closing on the horizon.
2. *Fix the left corners.* Recomposed so that turn is absent: no corner arcs, no orphans, three thread strokes of 526,
   897 and 1749 mm. Frame cuts cross within 0.6 mm of the mean line (crests there are 0.6 to 0.9 mm).
3. *Round the crests and build depth.* Round caps (new idea 2) and the self-similar lanes (new idea 1).
- From the r04 opus critique: the stair-step on the shoulders is answered by new idea 3; "comb into a mass" by round,
  full-bodied crests. I did not pack crests to grey: Direction B must stay a wave readable crest by crest.
- Owner: "cut ... respect too much the boundaries of the disk ... full representations ... cut the lines with intention":
  no rim anywhere; every end is the frame, the horizon or the disk in front, each listed above. "Missing the bottom part":
  the front of the disk is fully drawn.

## Numbers
- Gate: **PASS**. 2 pens, 5 strokes, crowded_share 0.0 (0 mm), hotspot 15 mm at (147.5, 112.5), on page, 3.4 m of ink, 0.2 m of travel,
  page_used 0.34.
- Set-up: 60 degrees, 6.0 mm per M, G 0.45, phi6 0.90, hole at (196, 114) mm, AMP 10.5 mm, WAVE 6.4 mm, phase 3.80.
- Smallest distance between two drawn turns on the page 6.37 mm (asserted >= 0.9 in `piece()`). Highest crest 9.19 mm
  (tone 0.875: with this winding no turn passes exactly through the flux peak on the left; nothing is clipped).
  1+z on the page 0.82 to 1.82. Largest r on the page 29.9 M.
- Scale check against the brief's table at 10M, 60 degrees: left 0.958 -> 10.06 mm, front/back 0.230 -> 2.42 mm,
  right 0.081 -> 0.85 mm.
- Drafts: `drafts/v1.png` (phi6 0.60, landing at the oval's lower right, stronger lean below the hole, inner crest tips
  pinched), with its `v1_piece.py`. render.png is the second official render. Before v1, seven low-resolution trials
  were rendered to a scratch folder to choose the winding and placement; they are not kept here.

## Honest self-score
Art
1. Hierarchy 8.5: the flare of loops dominates; the still centre with the red arc is second; the wavelength change is third.
2. Grid and alignment 7.5: frame exact; crest tips of the three loud turns line up on the level of the hole.
3. Tension and asymmetry 8.5: hole at two thirds, weight left, the line enters at the top and leaves three times at the right.
4. Negative space 8: the empty top-left corner is shaped by the entering arm; the bottom strip is plain leftover.
5. Craft for pen 9: 5 strokes, no crowding, round tips, hotspot 15 mm.
6. Concept legibility 8: one spiral, loud left, silent centre, a hooked fall. No labels.
7. Depth 7.5: lanes open outward and wave height decays with them; occlusion only at the ghost's feet.
8. Completeness and cuts 9.

Science: truth 9; encoding fidelity 8.5 (linear height, Doppler wavelength; loops lean up to about 30 degrees on the
lower-left shoulder, which makes heights slightly harder to compare there); insight legibility 8.

Known weaknesses
- The landing angle is 33 degrees, not a plunge: the still turn still runs under the horizon before it hooks in.
- In the fan below and left of the hole the inner caps are pinched and some loops lean.
- page_used is 0.34: an airy sheet; the bottom 25 mm and the far right carry little.
- The highest crest is 9.19 mm, not 10.5: a viewer cannot see the scale's top anywhere on the sheet.
