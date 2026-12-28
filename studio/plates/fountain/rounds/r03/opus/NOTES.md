# Fountain, round 3, opus (rays, seen from below, camera rolled)

**Concept.** The same lamp at r = 2.1 M and the same Flamm surface. The horizon is now one huge tilted void running out of the left and
bottom frame. The lamp sits high on the left; the light that cannot leave sweeps over the hole in one long black crescent and closes
on its rim; the red share leaves and pales to the right.

**Canon.** ART DECO: exact ray fan, scallops, two pens, no type.

**Bold moves (not in any earlier candidate)**
1. *Rolled camera.* Elevation -67 deg, then the camera is turned 36 deg about its line of sight. The near-symmetric "hill with two
   scrolls" becomes one diagonal sweep, and one of the two cusps leaves the sheet. Turning the camera changes no physics.
   52 mm per M, horizon centre at page (92, 176) mm, lamp azimuth -58 deg, lamp at about (78, 58) mm.
2. *Tone from one finite fan.* 3072 rays in equal steps of angle, never topped up. r02 used 4096 rays, so the red stayed nearly as
   heavy as the black. Here the red opens from about 0.5 mm to 4 mm by itself, because light spreads out: far field recedes truthfully.
3. *Whole rays or none.* No ray is trimmed at its far end by the pen rule any more (r02 trimmed them: the frayed cusps).

**Cut policy.** A line ENDS only at the frame, on the horizon oval, or where the surface or horizon disc hides it (`physics.visible`).
Red passing behind the disc stops 1.3 mm short of its edge, the usual sliver for "behind". A line STARTS at the lamp, or where it is
0.52 mm from its two neighbours in the coarsest fan containing it. Left out whole, for the pen's sake: a ray that would run over 16 mm
at under 0.40 mm from those neighbours; a late starter whose start is over 14 mm from the next start of its octave; pieces under 10 mm.
Rays are followed to the line opposite the lamp ("first light", as r02): 100 of 3072 reach it, and none is visible there (checked).
So rays that wind round the hole are not shown to do so.

**Critic's mandates (r02 opus)**
1. Cusps: the right one is rebuilt; every black ray kept there runs unbroken to the oval, and the inner arch of cut ends is gone. The
   left one is off the sheet. Rays packing there now make the darkest place on the plate, which is where the light goes.
2. Right scroll and under the lamp: the stragglers along the black/red border and the red seam are removed by the "late starter" rule.
   Partly met: on the long crescent the scallop edges run almost along the rays, so they are still fine stair-steps, not a drawn curve.
3. Red against the horizon: an even white sliver now separates them.

**From the fable line:** oval cropped by the frame, no loose hairline under it; whole rays dropped instead of trimmed; monumental form.
Its critic also asked for no rings round the lamp. Not done: the scallops are the Deco motif of r01, which the owner voted up.
**Owner:** both r01 votes "up" (fan, scallops, void) kept and built on. "More 3d": the crescent turns over the neck. "Cut with
intention": see cut policy. No text.

**Gate.** PASS. ink 30.3 m (11.7 black, 18.4 red), strokes 451, pens 2, crowded_share 0.012, hotspot 54 mm (limit 55, at (182, 122) mm,
the cusp), page_used 0.64, travel 29.4 m, 0 mm lifted.

**Known weak points**
- Scallop steps are the pen's limit, not light, and may still be read as wave bands. I tried starting rays on true equal-time wavefronts
  to make them honest (drafts/v1.png); it was visibly more ragged, so it was dropped.
- Two dark-to-pale steps meet the oval, near (82, 78) and (120, 78) mm.
- The steeper view shows a little less of the funnel wall than r02. The hotspot leaves no room for more ink at the cusp.

**Drafts.** v1: elevation -62, 2048 rays, wavefront starts, no drop rule (gate FAIL, hotspot 80). v2: -67, 3072 rays, gap 0.50; one stray
pair with white slivers in the crescent. render.png: v3. `explore.py/png`: rolled viewpoints. `scan.py`: settings contact sheet.

**Self-score.** Hierarchy 9, grid 8, tension 9, negative space 9, pen craft 8, concept 8, depth 8, completeness 8, mass and surprise 8
(average 8.3). Science: truth 9, encoding 8, insight 8.
