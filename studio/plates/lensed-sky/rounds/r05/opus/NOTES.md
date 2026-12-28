# Lensed sky, r05, opus: "The line that passes on both sides"

**Concept.** Direction A, facing the hole from 10 M. One family of sky circles, 2.2 degrees apart, runs down the sheet from frame to frame and bows round the hole. Inside the clear moat the same sky appears again as two facing nests of closed crescents, three on each side of the shadow. One circle (75 deg) is blue in both skies: it passes the hole on the left as a long frame-to-frame line, and passes it again on the right as the biggest crescent of that nest.

**Parameters.** ro = 10, axis tilt 87.1, page direction 166, shadow radius 57 mm at (189.6, 97) mm. First sky: 0.2, 2.4, ... 178.4 deg. Second sky: every fifteenth of those lines: 9, 42, 75, 108, 141, 174 deg.

**Cut policy.** Lines end only on the page frame, and only in the first sky: 45 open strokes, all 90 ends measured at 0.0 mm from the frame. The other 7 strokes are closed (shadow, 5 red, 1 blue). No masking, no spacing lifts, nothing touches the shadow (closest second-sky line 1.47 mm from its edge). `to_frame()` ends each open stroke exactly on the frame; in v2 the ends stopped up to 0.25 mm short and looked slightly ragged.

**Kept.** From r04/opus: one family, off-centre hole, field running off the page, pen meanings, `seam()`. From r04/fable: the traced line is chosen so its two images sit on opposite sides of the hole. From the brief: the exact `Sky.image` map.

**New idea.** The grid axis is turned almost square to the line of sight (tilt 87 instead of 57 to 70 in Direction A so far). The two poles' second images then sit on opposite sides of the shadow at nearly the same distance, so the second sky opens into two matching nests and the coil disappears. The blue pair becomes "same line, left and right of the hole". With the crowding gone, the first sky could also be ruled finer (2.2 deg instead of 3), so tone builds toward the hole on its left.

**Critic mandates (r04/opus).**
1. Open the red stack: done. Smallest gap between any two second-sky lines, anywhere, is 1.22 mm (was 0.50). Step is now 33 deg (was 24) and the shadow radius 57 mm (was 41.3).
2. Demote the bullseye: done. Both poles are off the sheet, there is no closed black curve except the shadow, and the blue line runs frame to frame.
3. Two nests, blue full size, clear corners: the first two parts are done. Corners are improved but not fully met: the shortest strokes are 9.2 mm and 17.6 mm (bottom right) and 14.5 mm (top right); all others are over 20 mm. Neighbouring lines crossing a corner differ in length by several mm, so in my position scans no layout got every one above 20 mm; the best with a 3 deg step was about 16 mm. I chose the finer tone over that. The brief's floor is 8 mm, and it forbids deleting single lines.

**Owner's feedback.** "Some of them are cut" and "lines want to go further": every second-sky loop is whole, every first-sky line reaches the frame. "Can get better" (r03): the ragged halo, centred hole and red knots are gone.

**Departures and limits.**
- The parallels nearest the tilt are 1.1 deg away (86.0 and 88.2); the brief asks for 2, which a 2.2 deg step cannot give. The trap it guards against, a chord across the shadow, does not occur. One parallel is 0.3 deg from 180 - tilt; that only affects its first image far off the page, and its second image is not drawn.
- The innermost loops (9 and 174 deg) are small, 40 mm and 27 mm of line. They are the circles near the two poles, kept so that the subset stays uniform.

**Drafts.** v1: 3 deg step, shadow 55 mm; right structure, pale field, one very small sliver. v2: 2.2 deg step, larger hole, better balanced inner loops. Final: exact frame ends.

**Gate.** PASS. crowded_share 0.0 (limit 0.03), hotspot 16 mm at (247.5, 97.5) (limit 45), 52 strokes, 3 pens, 6.9 m ink, page_used 0.58.

**Self-score.** Hierarchy 8.5, grid and alignment 9, tension 8, negative space 8.5, craft 9, concept legibility 8, depth 7.5 (density only; there is no occlusion in this plate), completeness 8.5 (one short corner line). Average 8.4. Science: truth 9, encoding 9, insight 8.
