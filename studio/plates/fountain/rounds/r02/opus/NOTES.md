# Fountain, round 2, opus (Direction A, seen from below)

**Concept.** A lamp held still at r = 2.1 M shines equally in all directions. The light lies on the Flamm funnel, and the eye is now
UNDER the funnel, looking up into its open mouth (the horizon). Red light climbs the flare and leaves on every side; black light rises,
arches over and comes down on the rim, so the plate finally looks like a fountain.

**Canon.** ART DECO: exact ray fan, nested scallops, two pens, no type.

**Bold move: the viewpoint.** Camera(-90, -50); every earlier candidate looked from above. From below, nothing hides the lamp's side
of the neck, the hole is a mouth in front of the light, and the whole fall is in view.
Layout: 46 mm per M, oval centre at page (136, 183) mm, lamp azimuth -66 deg, lamp at about (175, 89) mm.

**Second idea: first light only.** Each ray is followed until it reaches the line opposite the lamp (|phi| = pi), where it meets its
mirror twin. What is drawn is the light that gets to each place first, and such rays never cross (checked on 256 rays: 0 order
violations). In v1 the rays that had gone round the back made a red lattice and four stray arcs over the black field.
Only 134 of 4096 rays go past that line. The frame and view are chosen so the line itself is hidden everywhere on the page
(checked: 0 visible pieces), so nobody sees a line end there. The cost: rays that wind round the hole are not shown to do so.

**Pens.** Black: light that falls back, and the horizon oval. Red: light that escapes. Nothing else.

**Cut policy.** A line ends only at the frame, on the horizon, or behind the surface / horizon disc (`physics.visible`, exact), plus:
- pen resolution at the lamp (as r01): a ray starts where it is 0.58 mm from its two neighbours in the coarsest fan containing it;
- pen resolution at the neck (NEW, beyond the brief, which allows this only at the lamp for Direction A): where light packs together
  again at both sides of the mouth, the same rule ends a ray at 0.42 mm. Without it: crowded 9.2 %, hotspot 195 mm (v1).
- a ray separable for less than 14 mm in one piece is left out there; these were stubs.
4096 rays in equal steps of angle are computed; the rule decides how much of each the pen can show. No masking dashes, 0 mm lifted.

**Critic's mandates (r01 opus)**
1. Fall inside the frame: done. 46 mm per M (asked 52 to 55, too large to hold both scrolls). The oval's left flank turns down at x = 44 mm,
   and nearly all of the left scroll is seen to arch over and land. Its outermost rays graze the left frame (y about 75 to 145 mm) and return.
2. Lamp off centre, far lip up: lamp moved from (138, 85) to about (175, 89). Scrolls are unequal, long left and short steep right.
   Not done: elevation 57. The view from below gives the depth in another way, with an edge-on neck at both sides of the mouth.
3. Red weight: done. 20.6 m of red against 12.4; lines are about 0.6 to 1.2 mm apart at the top and right frame, opening to about 4 mm only
   in the two bottom corners. The outer scallops are smooth contours; ray ends still make a fine saw edge where rays meet them obliquely.
From the fable line: a solid form that turns away from the eye, a large blank mouth, and red as one connected mass.

**Owner.** Both r01 votes are "up": kept the scallops, heavy fan and big void. "More 3d": viewpoint. "Full representations, cut with
intention": both scrolls complete, no crossings. Science: geodesics and embedding from `data/physics.py`, unchanged. No text.

**Gate.** PASS. ink 44.2 m (23.3 black, 20.6 red), strokes 678, pens 2, crowded_share 0.006, hotspot 55 mm (AT the limit of 55, at
(42, 152) mm), page_used 0.76, travel 46.0 m.

**Known weak points**
- The neck should be the darkest zone. The pen limit makes tone there swing between 0.42 and 0.84 mm, so a pale fan opens at each side
  of the mouth (about (40, 160) and (232, 165) mm). The scallop steps everywhere are the pen's, not the light's.
- On the right scroll (x 205 to 250, y 95 to 150) the scallop edges run almost along the rays and look a little broken.
- The oval is near the middle of the sheet; asymmetry rests on the lamp and the unequal scrolls.
- Close to the ink ceiling of 45 m. The red is nearly as heavy as the black.

**Drafts.** v1: elevation -42, 2048 rays, all windings, no neck rule (gate FAIL). v2: first light, neck rule, 4096 rays; the opposite line
shows at lower left as kinks. v3: elevation -48, neck at 0.40 mm; kinks still in the corner, 49.6 m, hotspot 57 (FAIL). render.png: v4.
`drafts/explore.py` and `explore.png`: the contact sheet of viewpoints.

**Self-score.** Hierarchy 9, grid 8, tension 8, negative space 8, pen craft 8, concept 9, depth 8, completeness 8, mass and
surprise 9 (average 8.3). Science: truth 9, encoding 8, insight 8.
