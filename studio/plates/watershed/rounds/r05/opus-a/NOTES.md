# watershed r05 / opus-a: light stands still

Finishing round on r04/opus-b, `drafts/v1.png`. Positions are mm from the top left of the A4 sheet. Numbers come from `check.py`.

## The picture in three sentences
Two flashes go off 0.057 M apart, one just outside the horizon (r = 2.035), one just inside (r = 1.978). They start side by side
at the black lip, at about (182, 163). The black light tears away to the frame, the red light folds over and ends at r = 0, and the
bare paper that opens between them is the horizon.

## Kept from the anchor
- Composition of v1: red body low and left of centre, black sheet sweeping round it, big white void open to the top left, fold and
  small opening at the right, everything cropped by the frame. Same scale (38.3 mm per M), same view (elevation 63, azimuth 20),
  same place of r = 0 across the sheet.
- The physics files `cone.py` and `ripples.py`, unchanged.
- Black on red, two pens, no text.

## Changed
- The flashes moved closer to r = 2 (v1: about 2.12 and 1.93), so both start behind the lip and leave it side by side.
- Red is drawn as light rays, no longer as wavefront rings. Every line on the sheet is now the same kind of thing: a ray.
- New rays branch off a neighbour. In v1 they started in mid-air.

## What is inside the hole, and why it is true
- The red body is all the light of the inner flash. 301 directions were integrated with a separate tight-tolerance solver: every one
  ends at r = 0 and none ever gets above r = 1.978.
- The rays gather at one point, (110, 111). That is r = 0 at the arrival of the last light, T = 14.845 M (closed form 14.845).
- The upright crease from that point down to the lip is where the near half of the red sheet turns under. The darker strip left of it
  is the far half, seen past the crease.
- The white is not a disc and has no outline of its own. Its edges are the two last black rays that still escape (L/E = 3 sqrt 3;
  0.1 % inside that angle escapes, 0.1 % outside falls in) and the red body.
- Light aimed straight out from r = 2 would stay there for ever: on the sheet, the upright line x = 181.7. It is not drawn. It runs in
  the bare crack from the lip up to about y = 128. Above that, black rays that went round the far side pass across it.

| height y | red ends | black starts | bare paper |
|---|---|---|---|
| 162 | 181.6 | 182.9 | 1.3 mm |
| 150 | 180.2 | 182.7 | 2.6 mm |
| 130 | 175.1 | 181.9 | 6.8 mm |
| 110 | 164.7 | 179.8 | 15.1 mm |
| 95 | 146.9 | 176.9 | 29.9 mm |

## Pens
- Black: light that leaves (rays of the outer flash that escape).
- Red: light that does not (rays of the inner flash, all ending at r = 0), plus the outline and crease of that same sheet.

## Owner notes
- "siii! this BUT BEEEETTER and we are at 90%": same composition, not redrawn. Better means the crack at (182, 163), whole lines, and a
  body with volume.
- "this is better, but can get better" (r03/fable): the red body inside the black sheet stays the subject.
- "full representations please and cut the lines with intention": each family is complete within its view, and all 1104 line ends were
  measured. 385 are on the frame, 719 on another line, 0 loose.
- Mass, depth, 3D, poster-like: 39.7 m of ink. The red darkens where the sheet turns away, at the right limb (165-181, 105-160) and in
  the strip left of the crease (98-109, 105-165). The lip passes in front of the red.
- "dont go far from the science neither! is about time space curvature and singularity": the page plane is space, height is time. The
  curvature is the bending of the rays, the singularity is the point where the red ends.

## Critic's mandates
1. "Left flank: remove the row of sharp corners, so every black line and the void's contour pass through as one smooth curve." Done.
   The left contour is a single ray from the lip to the frame at (15, 92).
2. "Remove all stubs and dashes; each line runs to the frame or ends exactly on one clean drawn outline." Done. The red limb and crease
   are drawn first, and rays run into them. Red ends at the lip stop at the black line in front, about 0.3 mm centre to centre.
3. "Bring red and black fronts into one thin, even, parallel gap ... then let them peel apart upward; simplify the needle and double rim
   ... to one fold." Mostly. They leave the lip 1.3 mm apart and peel apart as in the table, so the gap is thin but not even: it
   already doubles in the first 12 mm. The needle and double rim are now one fold round one opening at (194, 150).

## Cut policy
A line ends at the frame, at r = 0, on the black lip that hides it, or on the line it branches from.

## What is drawing convention, not physics
- The last 3 to 4 mm of a branching ray are bent to meet its neighbour. The true ray would run on beside it, too close to draw.
- The scalloped bands in the black, for example (180-235, 65-150), are where the next set of rays starts. Each set doubles the number of
  lines, so a band marks a doubling of the spacing. At the horizon that takes 4 ln 2 = 2.77 M (measured rate 0.2500 per M). On this
  sheet it varies from 1.0 M near the flash to 4.4 M at r = 4.3, so the bands are not a clock.

## Gate
PASS: 2 pens, 552 strokes, 39.7 m ink, 38.4 m travel, crowded share 0.017 (limit 0.03), hotspot 52 mm at (202.5, 132.5) (limit 55).

## Files
`drafts/v1.png` and `v1.py`: first official render. The final differs only in the red far half, now laid down to 0.47 mm (was 0.55),
which evens the crown and darkens the strip. `drafts/v*_crop_*.png`: full-resolution crops. `check.py`: all checks.

## Honest self-score
Art about 8, science about 8. What is still weak:
- The body can still read as an egg or a thumb before it reads as light folding over.
- The small white opening at (194, 150) still competes with the crack for second place.
- The branches on the lower lip (100-170, 168-188) show as small steps at arm's length. Longer merges fail the gate (0.047).
- Red spacing is not perfectly even: the strip still changes step near (105, 158).
