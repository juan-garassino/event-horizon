# Lensed sky, r05, fable: "Two eyes, twice"

**Concept.** Direction B, the porthole, rebuilt. You hang at 8 M with your back to the hole; the round window is the whole universe and the blank paper round it is the hole. The sky is ruled with ONE family of circles, 10 degrees apart, about an axis 60 degrees from the point behind the hole. Both poles of the family are inside the window, so the first sky (black) is two eyes of nested ovals pressed against each other. The second sky (red) wraps them: each eye appears again as a nest of crescents on the opposite side of the window, squeezed against the rim. One circle (55 degrees) is blue in both skies: an oval round the small left eye, and a large crescent in the right-hand nest. The camera is turned 16 degrees to the left of the straight-away direction, so the right-hand rim, with the big red nest, is seen larger than the left.

**Owner's note on this folder (feedback.md: "good").** It was written at 15:26, when render.png was my first version; the second version was rendered after 15:30. So the note is about the first version. I had moved on to a denser second version on my own judgment; after finding the note I went back. **The final render.png is the first version, byte for byte the same as drafts/v1.png.** The denser alternative is kept as drafts/v2.png for the owner to compare, not submitted.

**Cut policy.** No line is cut anywhere. All 28 strokes are closed curves (checked in render.svg: first point equals last point on every stroke): shadow edge, 17 black, 8 red, 2 blue. Nothing reaches the shadow edge (largest radius of any sky line 88.7 mm, edge at 89.5 mm). No masking, no spacing lifts, no fourth tuple item in any layer.

**Kept.**
- From r04 fable: the porthole view, the window at the left with the right third of the sheet empty, the 0.5 mm inset from the frame, every curve closed, a traced parallel chosen to be large in both skies.
- From r04 opus: one family of sky circles with no meridians (its critic called the field handsome and honestly cut), and the pole brought into view so the traced line is a whole closed shape twice.
- From the brief: the exact `Sky.image` map, pen meanings, a uniform subset for the second sky.

**New ideas (none tried by an earlier candidate).**
1. A turned camera. The page is the stereographic view about a direction 16 degrees off the straight-away direction (`turned()` in piece.py: a rotation of the observer's sky, written as a Moebius map of the stereographic plane; GAMMA = 0 gives the brief's `stereo_out` exactly). It is still a stereographic view of the observer's own sky, so unlensed sky circles are still true circles and the shadow edge is still an exact circle. What changes is that the ring gap and the two skies are no longer concentric with the window: the red band is about twice as wide on the right as on the left. That gives the second sky room on one side and a size gradient across the plate.
2. A single-family porthole with both poles in the window. The second sky becomes two facing nests of crescents, each the twin of one black eye, instead of loose rings round a wireframe globe.
3. Observer at 8 M, outside the brief's suggested 3.5 to 5 M, on purpose. Looking away from the hole, the band between the Einstein ring and the shadow edge grows with distance (about 24% of the window radius at 4 M, about 36% at 8 M). With it a uniform 20 degree second-image step (9 loops) passes the gate; r04 found that step failing at 3.5 to 5 M.

**Critic mandates (r04 fable).**
1. *Make the rim read as a second sky: coarser black, larger red band, at least six loops at a uniform step, continuous all round.* Red band enlarged (8 M and the turned camera). Nine second-image loops (8 red and the blue) at a uniform 20 degree step; three of them go right round the window, so the top right and the bottom are no longer empty. Black is not coarsened to 15 degrees: the meridians are gone instead, which cut the black ink much further (black sky lines 1.6 m, red 2.3 m, where r04 was mostly black).
2. *Blue twins as an unmistakable pair.* The traced circle is closed and uncrossed in both skies; with one family nothing can tangle with it. First image: an oval about 25 by 55 mm round the left eye. Second image: a crescent about 120 mm long on the right. They face each other across the large eye. They are not equal in size; the second image of this circle is truly longer.
3. *Break the wireframe solid; poles not two similar bullseyes; keep the right third empty and every curve closed; smooth red tips.* No meridians, so no wireframe. The eyes differ strongly: a large round one right of the window centre, a small squeezed one at the left. Right third empty, every curve closed. The crescents in the right-hand nest are drawn large and round-ended. The thin slivers at the far left rim are true features of the map (the deep image of the large eye) and still have sharp tips.

Also from the r04 opus critique: "two facing nests of crescents rather than one coil" is what this axis gives. Not taken: "the innermost closed ellipse must not be on the page"; in a porthole both poles are inside the window, and the eyes are the motif the viewer finds twice.

**Owner's standing feedback.** "Some of them are cut": nothing is cut; no dashes, no stubs. "Respect too much the boundaries": the only boundary is the shadow edge, which is physical, and the second sky runs up to it. "Cut with intention": the declared choice is zero cuts. r03 "can get better": new composition.

**Drafts.** v1 = the final. v2 (not submitted): 12 M, black every 5 degrees, red every 15 degrees (12 loops), axis at 50 degrees, camera turn only 6 degrees because the dense black field crowds under a larger turn; gate PASS, crowded_share 0.019, hotspot 36 mm, 49 strokes. It has more tonal mass and a richer red sky, but the turned-camera idea almost disappears.

**Departures and limits.**
- ro = 8 is outside the brief's "3.5 to 5" room for B; reason above.
- The plate is sparse: 28 strokes, 5.1 m of ink. A critic may find the black field thin and the moat between the two skies (upper half of the window) too empty. v2 is my answer to that if wanted.
- Tightest spot: two red lines 0.42 mm apart for a short stretch in the left-hand sliver nest at about (17, 110) mm, which is also the hotspot cell. Inside the gate, but real.
- "The blank paper is the hole" still needs a second look from a cold viewer; I did not solve that.
- In the turned view the Einstein ring gap is not concentric with the shadow edge on paper. Both are still exact circles on the sky; a science critic judging the PNG may ask about it.
- Trial renders went to the session scratchpad only; nothing in the repo outside this folder was touched.

**Gate.** PASS. crowded_share 0.017 (limit 0.03), hotspot 31 mm at (17.5, 112.5) (limit 45), 28 strokes, 3 pens, ink 5.1 m, travel 0.6 m, page_used 0.41.

**Self-score.** Hierarchy 8 (black double eye, then the blue pair, then the red nest). Grid and alignment 8. Tension and asymmetry 8.5. Negative space 8. Craft 8 (one 0.42 mm pinch). Concept legibility 7.5 (the twin relation still needs the blue to be found). Depth 7.5 (size gradient from the turned camera, density only otherwise). Completeness 9.5. Average about 8.1. Science: truth 9, encoding 8.5, insight 7.5.
