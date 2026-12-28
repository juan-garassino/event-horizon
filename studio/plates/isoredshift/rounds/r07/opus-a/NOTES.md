# r07 / opus-a: both images on one skin

**Concept.** The disk is treated as thin, see-through gas. Most lines of sight then cross it twice: once in front (direct image) and
once behind the hole (ghost image). One rule decides what is drawn at each point of the sheet: **the crossing nearer the hole**. Above, that
is the direct image; below the shadow it is the ghost, which hangs there as a deep bowl.

**New idea.** Where the two crossings have the same r they have the same shift, because eq. 19 depends only on r and x and both images
share x. So the contours pass from direct image to ghost and back **without a break**. The change of direction is the
seam where the light changes from passing in front to coming from behind. The seam itself is not drawn: the kinks show it.

**Base.** No isoredshift candidate has a thumbs up, so I built on the two least disliked, r04/opus ("good") and r05/opus ("+/-"): exact
contours, whole lines, TiltLens. The page-filling mass follows lensed-sky r06, which has a thumbs up.

## Owner notes, one by one
- *"is missing the bottom part"* (r05, r06 fable): the ghost image now fills the area below the shadow, about 85 to 160 mm from the left
  and down to about 183 mm from the top, with its own black inner edge, blue lobe and red bowl.
- *"and also the other"*: read as the ghost and the front of the disk. The near side of the disk crosses in front of the hole and
  carries its own lines, from the shadow's flat base to the ghost's inner edge.
- *"cutting too much the boundaries ... lines start and finish nowhere"*: every open end is on the page frame or on a black rim. Measured on render.svg:
  largest miss 0.26 mm, the export step.
- *"needs lines between the lines, but also not saturation"* (r03): 46 colour levels, against 31 in r05/opus. Crowding stays under the gate.
  The far right is still open, 7 to 11 mm between lines: every level also has to land on the rim, and more would fuse there.
- *"respect too much the boundaries of the disk"* (r02): no outer rim. The r = 160 rim is asserted off the page.
- *"full representations", "mass, depth"*: 16 m of ink against 5.5 m in r06/opus; the dark is hatched; the bowl and the front strip overlap in depth. No text.

## Cut policy
1. Page frame. 2. Direct inner edge r = 6. 3. Ghost inner edge r = 6: a contour of the front strip ends there because the rule switches to the
ghost. This is a declared edge of the drawing rule, on a drawn line, but not a place where the gas itself stops.
Red levels that never get 3 mm away from a rim are dropped whole. No mask, smoothing or pen lifting.

## What is encoded
View 76 degrees from the disk axis, 7.03 mm per M, hole at 41 % / 51 %. Levels ln(1+z) = +-0.0055 sinh(0.13 k) / 0.13, one law for both pens.
Blue: 1+z < 1. Red: 1+z > 1. Black: 1+z = 1, the two inner edges, and the dark. The dark is ruled with lines of constant x (constant
Doppler coordinate) over the sky where no ray meets gas. It is the critical disc b < 5.196 plus a thin border up to the ghost edge.

## Simplifications to know about
- The see-through gas is an assumption; an opaque disk of this size would hide the bowl. Real thin gas would add both images; here only one is
  drawn per point. "Nearer the hole" is a drawing rule, not a brightness calculation.
- In the white crescent the ghost of r > 6 is a band only about 0.1 M (0.8 mm) wide at the top, too thin for contours: one black line stands for it. Higher images (n = 2 and up) are left out.
- The brief excluded ghost contours and a filled centre. The owner's note asks for the ghost and allows black for the shadow, so I followed the owner.

## Checks
Level error on random points of the drawn lines, r solved again from the image point: 2e-5. Lens map against independent
solutions: direct 3e-5 M, ghost 3e-5 M (15 and 18 points).

## Gate
PASS: crowded 2.3 % (368 mm, limit 3 %), hotspot 54 mm at (87.5, 107.5) (limit 55), 274 strokes, 3 pens, 16.3 m ink, 8.6 m travel, page used 0.83.

**Drafts.** v1: 80 degrees, 4.6 mm per M, 11.4 m of ink. v2: 76 degrees, 7 mm per M, a stub line in the top right corner, shadow lines ending short
of the rim. v3: both fixed, but one red loop skimmed the right flank of the rim. Final: that loop dropped.

**Self-score.** Hierarchy 9, alignment 8, tension 7.5, negative space 7.5, craft 8, legibility 8, depth 9, completeness 9, mass and surprise 8.5 (average 8.3).
Science: truth 8.5, encoding 9, insight 8.
**Weak points.** The kinks may first read as an error. Left corner of the shadow (87, 108 mm) is dense and close to the hotspot limit. The hole is near the
vertical middle. Far right is still airy.
