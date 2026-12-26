# Watershed, round 1, opus: "The Breaker"

**Concept.** Light aimed outward from just inside and just outside r = 2, flash after flash. The outer light rises as a
tall wing and leaves the sheet. The inner light, also aimed outward, folds over like a breaking wave and lands on r = 0.
From that landing edge a red wall rises: the singularity, the only thing left at that place from then on.

**Canon.** SWISS: three plain masses, two pens, no type, large shaped voids. The red wall takes one third of the width
(88 of 267 mm). The last outer ray leaves exactly at the top right corner.

**Bold move (away from the flat Blade of the brief).** Direction A drew one flat r-T sheet. Here the same two rays are repeated
in depth, so they become two solid surfaces with real occlusion. It is not Direction B: no circles, no dome, no bowl.

**Encoding.**
- Inside one flash: x = 46 mm per M of r, y = 18 mm per M of Painleve-Gullstrand time T, both linear. Rays use the
  closed form `G_out` from `data/physics.py`. Its `check()` passes, and the front rays read back off the page fit
  `G_out` with slope 1.000000.
- Flash k is the same pair moved by k V, with V = 1.12 mm at 25 degrees: 88 flashes, the same step everywhere. This is a
  launch-order axis drawn obliquely. It is not a third direction of space.
- Tone is geometry only: line spacing = |V| sin(angle between ray and V). It closes where the inner light goes flat at r = 0
  and where the outer light leans away. Darkness does not measure brightness.
- Front pair at the bottom frame: r = 1.68 and 2.46. The top left of the wing is r = 4.60.
- Red: the plane r = 0, ruled twice per flash. Every second red line starts at the end point of a black ray.

**Cut policy.** Nothing fades, is dashed or is lifted automatically. An inner ray ends on r = 0, at the bottom frame, or exactly
on the front outer ray, whose surface hides it. An outer ray runs frame to frame. A red line runs from the arrival of the
light to the top frame. Side edges of the surfaces are whole rays: the first and last flash.

**Brief and owner notes.**
- "Not breaking the wall", "too thin": three masses, 41.1 m of ink, tone down to about 0.47 mm spacing.
- "Make it more 3D": two curved surfaces and a wall, with the wing hiding part of the wave.
- "Full representations, cut with intention": see the cut policy.
- "Not far from the science": only exact outgoing light and r = 0. The horizon is not drawn or labelled.
- "Not much text": none.
- Changed from the brief: red is r = 0 (its meaning in B) instead of a falling worldline. A single red rain line was
  tried in prototypes and dropped: it looked like a scratch on the masses.
- Below the brief's figure: 176 outgoing rays, where it calls fewer than 200 timid. The mass comes from the surfaces.

**Gate (stats.json).** PASS. crowded_share 0.000, hotspot 54 mm (limit 55, so little margin), 351 strokes, 41.1 m ink,
0.5 m travel, page_used 0.62, 2 pens.

**Drafts.** v1: red ruled once per flash, too pale; wing top crowded (13 percent), FAIL. v2: PASS, but red wall too wide and wing
too upright. v3: PASS, wing sweeps to the corner, with a clumsy clip there. Final: 88 flashes, corner exact.

**Self-score.** Hierarchy 8, grid 9, tension 9, negative space 9, craft 9, concept legibility 7.5, depth 9,
completeness 9, mass and surprise 8.5 (average 8.7). Truth 9, encoding fidelity 8, insight legibility 7.5: below the pass mark of 8.

**Weak points for round 2.**
- At the bottom frame the pair is already 36 mm apart, so "together, then torn" is implied rather than seen. A slower
  time scale would show it, but the outer rays then lean more and crowd at the top.
- The red wall competes with the wing for first place.
- The lower wing is mid-grey, not dark.
- Without a caption a viewer sees a wave and a wall before light and time.
