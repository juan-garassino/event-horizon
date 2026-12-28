# Night with a hole in it: round 2

Composition kept, surface repainted. Positions are mm from the sheet's top-left.

**What a mark is now.** One pen stroke: a closed body, round where the brush lands, tapered where it lifts, wound inwards
at 0.465 mm pitch. Marks are 3 to 8 passes wide (about 1 to 3.3 mm).

**Direction, new and truer.** Round 1 followed lensed streamlines, which tie themselves in knots near the Einstein ring.
Now each mark is the lensed image of a dab of paint: a dab up to 4 times longer than wide lies along the sky's current, and the
mark follows the long axis of its image under the exact Schwarzschild map (Jacobian J, long axis of J C J^T). Near the ring
(62 mm) everything is drawn out along the ring. Dabs are taken rounder (1.8 : 1) close to the hole; that is a painter's choice.

## Owner's words
- "i would like something more like van gogh like": loaded, closed brush marks in streams, blue against orange with a dark
  third, whorled stars. No copied composition.
- "Painted, energetic and rich, not like a vector-field plot with short arrows" (coordinator's wording): solid bodies, several
  brush sizes, long marks in the currents and small dabs at the stars, and dark currents that hold together.
- "Balance": the hole, right of centre, is answered by the large star top left and the gold river entering from the left;
  black masses sit top left, bottom left and right of the hole, blue between them.
- "Proportions": the hole stays on the golden section of the width, shadow radius 25 mm. The ring at 62 mm follows from the physics.
- "Meaningful details": one star appears twice (below). The gold courses at the shadow stand for the light of the whole far sky.
- "Not just lines": every mark is a filled body; three tones.
- "Boundaries need to be created natively", "why they trimmed?": each stream now stops at its own distance from the margin and
  the corners stay open. Marks end whole; none is cut.
- "Zig zags", "45 degree", "this is offsets?": no U-turn hatch. The hole is filled with arcs that arch like the river above it.
- "Too tangent": 1.8 mm of paper between the hole and the gold courses.
- "One-line things": no single-line marks remain.
- "Every body explained": the whorls are stars. Boxes: none exist for this poster.

## Critic, technical
1. *Painted body*: done. Asked for 0.4-0.45 mm; used 0.465, because the gate counts anything closer than 0.45 as stacked ink.
2. *Dissolve the rectangle*: done, see above. The plotter margin rules out running to the sheet edge.
3. *Disc the darkest form, no bullseye*: whole arcs at 0.47 mm, no centre, no gaps, two closing circles on the true edge. This is
   the hotspot limit (55 mm in a 5 mm cell), so it cannot be packed closer.
4. *Torn knots*: gone at all three places, through the dab rule and by painting full-length marks first up to the seams.
   No stream had to be laid over another: neighbours now run side by side.

## Critic, artistic
1. *Lensing as the event*: one star sits 17 mm from the point straight behind the hole. It is seen as a long gold arc, from about
   (245,95) round to (190,185), and again as a smaller counter-arc on the opposite side, inside the ring, from about
   (122,130) up to (165,62). Both come from the same star in the code; a dark halo separates them from the river.
2. *Three tones*: black marks lie 0.56 mm apart, blue and river 0.66, star dabs 0.72 and their surrounds 0.8.
3. *Vary the brush*: river marks 6-8 passes and mostly 9-15 mm, star dabs 4-5 passes and mostly 3.5-7 mm. The left rows are broken by a new
   eddy near (45,75); the lower right by the end of the star's arc.
4. *Ring blazes*: two courses of six-pass marks in steady rhythm, at radius 28 and 31.5 mm, no gaps beyond the mark spacing.

## Gate
1511 strokes (round 1: 4452), crowded share 2.0%, hotspot 55 (at the limit), 3 pens, on page. `stats.json` prints
"FAIL: strokes" for being 11 over the general 1500 limit, which the Van Gogh-like canon lifts to about 4500.

## Known weak points
- `render.png` draws lines about 0.22 mm wide, so marks still show their inner passes and can look like wire up close.
  `drafts/nib045.png` simulates a 0.45 mm nib, where the bodies close. **Plot with a 0.4-0.5 mm nib**, not a fineliner.
- The hole is the densest form, but in `render.png` it is still dark grey, for the same reason.
- A few small open patches remain at seams, near (252,65), (108,158) and (275,125).
- Some small touches at the outer edge stand alone.

Drafts: `drafts/v1.png` to `v4.png` with their pieces (v4 is the final), plus crops.
