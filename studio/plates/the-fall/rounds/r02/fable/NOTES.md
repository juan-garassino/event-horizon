# The Fall, r02, line fable: "The Drop, as a fan"

## Concept
The faller's whole circle of sight, drawn as a polar chart whose pole is off the sheet, 46 mm above the top
frame and 104 mm from the left frame (39 percent across). The fall line runs straight down from the pole.
A star seen at view angle psi is drawn in the direction psi/2 from the fall line, left or right by its side,
so the full 360 degrees of sight fold into the half-turn below the pole (sideways is the 45 degree diagonal,
straight back is the horizontal through the pole). Distance from the pole is depth, uniform in log r:
70 mm per e-fold of r, r = 30M at the pole. The top frame centre is at 15.5M, the bottom frame centre at
1.19M and the far bottom-right corner at 0.56M. One whole line per star, stars at equal 5 degree steps of true
sky angle on both sides (sigma = 0, 5 ... 180; sigma = 0 is the ring, so it appears on both sides). Black is
the first image. Red is the second image, drawn on the opposite side, for sigma = 180 (it rides the lip) and
sigma = 20. The shadow is never drawn: it is the bare bell the lines leave, a 10 mm slit at the top frame that
opens without a break through 3M and 2M and ends holding 228 of the 267 mm of the bottom frame. All angles come
from `data/physics.py` (`Fall.track`), nothing else; no disk, no tables.

## Cut policy applied
- Every line ends only at the page frame. `piece.py` clips each track to the frame itself and puts both ends
  exactly on it (largest end-to-frame distance: 0.0 mm). `finish` spacing is 0: no lifting, no masking.
- No line ends at the lip or at any radius. The chart is computed out to 0.56M, which lies only at the far
  corner, so there is no last-radius rim anywhere on the sheet: each frame edge crops the chart at a different
  depth, and the notes above say which.
- 60 black strokes and 4 red, one stroke per star image.
- Declared omission: three rear-sky tracks would cross only a top corner as chords of 23, 10 and 17 mm
  (sigma 140 and 145 on the left, 160 on the right). They are stubs by the owner's rule and are left off
  (`MIN_LEN = 25`). They are the outermost stars on their side, so this is the frame crop moved outward by one
  or two lines, not thinning inside the lattice. The shortest drawn stroke is 35 mm (top-left corner).

## Kept from earlier candidates
- From r01 fable: vertical fall, the whole circle of sight with the fall line off centre, equal steps of sigma,
  the red sigma = 180 lip track, linear view-angle scale.
- From r01 opus: log r for the fall, so the opening takes the whole sheet and not the last 25 mm; a mouth
  bounded by lines on both sides; lines that enter through side frames by design. From the opus critique:
  second red moved from sigma 45 to sigma 20, so the red pair is never a double strike (2.8 mm apart at the top
  frame, where it is tightest, and 6 to 7 mm at the exits).

## The new idea
The polar chart with an off-sheet pole. No earlier candidate used it; both were rectangular charts. It does
three things at once:
1. The pitch between neighbouring lines grows with distance from the pole, so the sheet makes room exactly
   where the sky is squeezed hardest, without bending either scale. This paid for twice as many stars as r01
   (5 degree steps, not 10) at a lower hotspot (35 mm, was 42).
2. The lips flare, so the gathered band of lines runs alongside the lip for 100 mm or more before the frame
   takes it, instead of being sliced mid-turn.
3. The radial fan gives a vanishing point above the sheet, a depth cue the rectangular charts did not have.

## Critic mandates (r01 fable)
1. Stub and mid-air start at the left: answered. There is no lower-left stub and no line starts in mid-air.
   Lines on the left enter at the top frame or at the left frame and run to a frame. I did not make every left
   line enter at the top frame: in a fan, entry through the side frame is the natural crop, and those strokes
   are 35 mm or longer.
2. Deliberate bottom ending: answered by changing the declared fall scale openly from linear proper time to
   log r (equal distances are equal ratios of r, and of time left, since tau goes as r^1.5). The sweep now
   takes the whole sheet. The lines gather into the lip band and leave at the left frame (left lip, 16 mm above
   the corner, r = 1.05M) and the bottom frame (right lip, 39 mm from the corner, r = 0.75M). Hotspot 35 mm.
3. Dark as a mass: answered. 37 stars per side at one uniform step give a tone on both sides of the bell, and
   the tone runs to the right frame and into the top-right corner. The straight-back star itself is not on the
   sheet: it is the horizontal through the pole, 46 mm above the top frame. The right curtain shows views out
   to about 150 degrees. No ink was added at the lips beyond the uniform law.

## Owner's feedback
"Full representations, cut with intention": every line runs frame to frame, nothing stops at a radius or a
lip, no dashes. The one judgement call is the three corner chords left off, declared above.

## Gate
PASS. 2 pens, 64 strokes, 10.7 m ink, 0.4 m travel, crowded_share 0.018 (limit 0.03), hotspot 35 mm at page
(252.5, 192.5) mm (limit 45), page_used 0.65.

## Drafts
- v1.png: pole 34 mm above the frame, 66 mm per e-fold. Gate FAIL, crowded 3.4 percent (lines too tight where
  they cross the top frame).
- v2.png: pole 46 mm, 70 mm per e-fold. PASS. This is the final render (render.png is identical);
  v2_piece.py and v2_stats.json are beside it.
- v3.png: 4 degree steps, 72 mm per e-fold. Gate FAIL, crowded 5.0 percent, so I went back to v2.

## Checks
`Fall.track` reproduces the brief's table for sigma 0, 45 (both orders), 90, 120 and 150 at all eight radii.
The sigma = 180 order-1 track reads 4.18, 7.60, 17.66, 24.57, 35.61, 42.40, 53.46, 62.90 degrees, 0.1 to 0.4
outside the true edge, as the brief says.

## Weaknesses a critic may raise
- The encoding is new and not one of the brief's two directions. A critic measuring angles must know that the
  sheet angle is half the view angle; without that the bell looks narrower than the true shadow.
- The mouth is 31 percent of the circle of sight where the lips leave the sheet (about 53 and 58 degrees
  half-angle), not the 62.8 degrees of 0.5M: the lips exit before the deepest radius.
- It may read as a curtain or a tent before it reads as a sky. The bell is close to symmetric about its own
  axis; the asymmetry comes from the off-centre pole and the two different exits.
- Line density is sky squeeze only across the fan (along an arc round the pole), because pitch also grows with
  distance from the pole.
- The top-right corner is sparse (rear sky is stretched about 2 times).
- I did not try a tilted fall line or the equal-area star law.

## Self-score
Hierarchy 8, grid 8, tension 8, negative space 9, pen craft 8, concept legibility 8, depth 7, completeness 9
(average 8.1). Truth 9, encoding fidelity 8, insight legibility 8.
