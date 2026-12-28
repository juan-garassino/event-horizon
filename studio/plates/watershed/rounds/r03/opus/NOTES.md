# Watershed, round 3, opus: "Landfall"

**Concept.** The sheet is turned on its side. Time runs left to right, radius runs up, and the bottom of the sheet is r = 0.
The horizon becomes a level seam, two fifths of the way up the left edge. Above it, light aimed outward climbs away (black). Below it,
light aimed outward too comes down on the singularity (red). The white wedge between them is opened only by time.

**Canon.** SWISS: two masses, one void, two pens, no type.

**Bold moves.**
- Time is horizontal: no earlier candidate did this. The seam gets the long side of the sheet, and the singularity is a floor, not a point or spike.
- Two ways of building tone meet: a flat wall of rays behind (the saw cut through the hole) and one solid in front, made of
  true wavefront circles at equal ticks of time. The solid's tone no longer dies towards the void.
- The scale is locked to the sheet: the time scale is chosen so the first escaping ray leaves exactly at the top right corner.

**Encoding.** Radius 40 mm per M (r = 2 at 80 mm). Time 15.24 page mm per M, left edge T = 0. Both linear. The solid is the flash that was at r = 1.925
at T = 0, seen orthographically with its time axis tipped 12 degrees towards us; the time scale already includes that. It reaches r = 0
at T = 10.0. Ring tick 0.70 mm. Black rays start 0.48 mm apart, measured across the lines, one law for all.
The floor bar is r = 0 from that instant on; its 3.6 mm thickness is graphic, not a size.

**Cut policy.** A black ray ends only at the frame. A ring ends at the frame, on the solid's own outline, or behind the floor bar.
The solid's lower half is below the frame. The bar runs from the landing point to the right frame. No line ends at r = 2. No dashes, no lifting.

**Critic mandates (opus r02).**
1. No hinge: done. The top face is gone; every black ray is one smooth curve that runs on to the top or right-hand corner.
2. Stubs: mostly done. The rays meet the top frame at about 45 degrees and the rings meet the floor square on. A few short
   strokes remain where a frame corner cuts the family: top left (black) and the seam end of the left edge (red).
3. Mass in the red crown: done by a different construction, rings instead of arches. Tick spacing stays even up to the last few rings.

**From fable.** The solid dome with true occlusion and an even dark (r01), and an authoritative r = 0 (its critics' request). The parting is now the
composition, not a slit.

**Owner.** Both round 1 plates were voted down; the r01 fable dome is reused only as a solid, in a different picture: turned, no bowl behind it, and
bare paper in the tear. "More 3d": a solid in front of a plane. "Full lines": see the cut policy. No text.

**Checks.** `physics.check()` passes. Every 9th ray against an ODE integration: worst error 0.0002 mm. Ring radii against
the same: 0.015 mm (limited by sampling the highest point).

**Gate.** PASS: 2 pens, 399 strokes, 32.1 m ink, 0.6 m travel, crowded_share 0.004, hotspot 54 (limit 55), page_used 0.61.

**Drafts.** v1: view 20 degrees, seam 4.4 mm; rounder nose, but FAIL (5.7 percent crowded, hotspot 82). v2: 12 degrees, seam 6 mm, thicker bar; PASS at the
limit. v3: tick 0.70, but the top left corner looked chamfered. Final: corner filled. Views of 13 to 18 degrees were scanned; all exceed the hotspot limit.

**Self-score.** Hierarchy 8.5, grid 8.5, tension 8.5, negative space 9, craft 8.5, concept legibility 8, depth 7.5, completeness 8.5, mass and
surprise 8 (average 8.3). Truth 9, encoding 8.5, insight 8.

**Weak points.**
- The last five or six black rays are 6 to 10 mm apart where they face the void. That thinning is the physics (e^(T/4)) but reads lighter than the red.
- Depth lives in the red solid only; the black is a plane by definition.
- The floor bar can look like a handle on the dome. The hotspot margin is thin.
