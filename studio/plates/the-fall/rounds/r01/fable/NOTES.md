# The Fall, r01, line fable (Direction A, "The Drop")

## Concept
The faller's whole circle of sight, drawn in the faller's own time. Across: signed view angle psi, linear,
-98.5 to +180 deg over the 267 mm frame (0.9587 mm per degree; the hole's direction is the unmarked vertical
94.4 mm from the left frame). Down: proper time left, linear, top frame = 10M, bottom frame = 0.6M. One whole
line per star, stars at equal 10 deg steps of true sky (sigma = 0, 10 ... 170 on both sides; sigma = 0 is the
ring, so it appears on both sides). Black is the first image, red the second image drawn on the opposite side
(sigma = 180, which rides the lip, and sigma = 45). The shadow is never drawn: it is the bare bell the lines
leave, 33 mm wide at the top and 116 mm (43 percent of the frame) at the bottom, opening without a break
through 3M and 2M. All angles come from `data/physics.py` (`Fall.track`), nothing else.

## Cut policy applied
- Every line ends only at the page frame. 32 black + 4 red strokes, one per star image, no pen lift inside
  any line, `finish` spacing 0, no masking, no thinning.
- Top frame = chosen first radius 10M, bottom frame = chosen last radius 0.6M; every line touches the bottom
  frame. The rear stars of the far side (sigma 120 and 130) start beyond the left frame and enter through it
  as they are dragged forward; that is the declared left crop.
- Nothing ends at the lip: the red sigma = 180 line and all the others ride it to the bottom frame.
- sigma = 180 first image (a dead vertical on the right frame edge) is dropped, as the brief allows.

## Kept, and from where
New plate, no earlier rounds. Kept from the brief's bare prototype A: the 10 deg law, r0 = 10M, the two red
tracks (180 and 45), linear angle and linear proper time.

## The new idea
The left crop is set by the stars, not by a round number. With the brief's -100 deg window the far-side star
sigma = 140 clipped the bottom-left corner as a 1 mm stub (draft v1), exactly the kind of accidental cut the
owner objects to. I moved the left frame to -98.5 deg: sigma = 140 ends at 98.73 deg at the last radius, so it
stays wholly off the sheet, and the last star to enter (sigma = 130) does so 10.8 mm above the bottom frame as
a 14 mm arc; sigma = 120 enters at mid height. The left edge now reads as rear sky being swept onto the sheet.
Second lever, used as the brief orders (r_end first): the last radius is 0.6M instead of 0.5M, which takes the
lip knot from hotspot 44-46 (at or over the limit, depending on where the 5 mm cells fall) to 42 and crowding
from 2.6 to 2.1 percent, at the cost of 4 mm of mouth width.

## Mandates and owner's feedback
- No critic mandates yet (round 1).
- Owner, "some of them are cut": no line is cut; 36 strokes for 36 star images.
- Owner, "respect too much the boundaries": there is no rim; every track runs frame to frame, and the lip is
  not a stopping place.
- Owner, "cut the lines with intention": the only cuts are the four frame edges, each a stated choice (first
  radius, last radius, far-side crop tuned to the star lattice, straight-back at the right).
- Paper: crowding is confined to the two lip knots at the bottom frame and is inside the gate.

## Drafts
- v1: brief's prototype exactly (-100 deg, r_end 0.5): PASS 2.6 percent / hotspot 44, corner stub bottom-left.
- v2: left crop -96, r_end 0.6: PASS 2.1 / 40, but sigma = 130 became a short corner arc.
- final (render.png): left crop -98.5, r_end 0.6.

## Gate (stats.json)
PASS. pens 2, strokes 36, ink 6.4 m, travel 0.5 m, crowded_share 0.021 (limit 0.03), hotspot 42 mm (limit 45)
at page (167.5, 192.5) mm = the right lip at the bottom frame, page_used 0.56.

## Honest self-score
Art: hierarchy 8 (the bell dominates, the two knots second, the red lip pair third); grid 8; tension and
asymmetry 8 (mouth at 36 percent, far side cropped, airy right third); negative space 9; craft 7 (knots are
within the gate but tight, hotspot 42 of 45); concept legibility 8; depth 6 (flat by declaration, density only);
completeness and cuts 8 (the 14 mm entering arc bottom-left may still read short to a cold critic).
Science: truth 9; encoding fidelity 9 (both scales linear, unmarked, nothing bent); insight legibility 7
(the opening and the squeeze land; that the red lines are second images does not without a caption).
Weakest point: it is close to the brief's prototype; the plate is sparse (6.4 m of ink) and the top two thirds
are calm near-verticals.
