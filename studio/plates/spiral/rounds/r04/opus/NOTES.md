# Spiral, round 4, opus line: "the trembling landscape" (Direction A)

**Concept.** One thread is wound over the whole disk plane and seen at 80 degrees through the bent light of the hole. It shakes in proportion to the light that reaches us, so it blazes in one place, left of the hole, where the gas comes toward us. Everywhere else it is nearly still. At 6M the light goes out: the thread runs smooth, falls freely for a little over one turn and ends on the horizon curve. The ghost is one red arc.

**Settings.** 6.4 mm per M, hole at (202.5, 108) mm, pitch 1.5M per turn, growth 0.15, thread crosses 6M at azimuth 5.50. The page reaches r = 77M; the thread is computed to 395M.

**Cut policy.** Lines end only:
1. at the page frame, 15 mm from the edge (every black stroke end but one);
2. on the horizon curve (the thread's inner end, at (226, 104) mm);
3. behind the disk (both feet of the ghost, touching the thread's innermost turn outside 6M).

The closed horizon curve has no end. No automatic pen lifting. `to_page` drops any piece under 15 mm at the frame, as the brief allows.

**Kept.**
- r03 curator: lines that fill the sheet and leave through the frame, the still far field.
- The brief's tested start (`drafts/v1.png`): its physics module, free-fall ending, single ghost, off-centre hole.

**New idea: swing curves.** In the tested start the wave swings along rays from the hole. On the shoulders the thread runs almost along those rays, so the wave turned into stairs. Swinging along the thread's normal (rounds 1 to 3) made crossing petals. Here the wave swings along one smooth family of curves that leans from the ray towards the normal (lean 0.3), and its height is a fraction of a turn. Curves of one family do not meet, so crests cannot cross each other or the next turn. A segment-intersection check on the final SVG found 0 crossings between thread strokes or within one.

**Encoding.**
- Share of the free half lane that is filled = F/Fmax, linear (power 1.0). Half the light fills half as much. The brief's 0.7 (`drafts/v4.png`) made the whole sheet tremble and the flare lose its lead.
- Crest heights in mm compare only within one lane width: a wide lane shows a taller crest for the same light. That is why the far right tip shows a small tremble.
- A swing under 0.3 mm (one pen width) is drawn straight, with a smooth transition up to 0.8 mm. Those faint parts are drawn quieter than the linear rule says.
- Wavelength is 1.6 mm between swing curves, constant, no meaning. This is below the brief's 1.8 mm: it makes the flare denser and the gate still passes. Strands draw together at the inner side of the left tips; that is where most of the crowding should be.

**Answers to the critic (r01).** Wobble below half the turn spacing: yes, by construction, with 0.75 mm of paper kept between turns. Ghost thinned: one curve. Ring as a single pass: one closed horizon curve.

**Answers to the owner.**
- "some of them are cut": no dashes or loose ends; every end is listed when `piece.py` runs.
- "respect too much the boundaries of the disk": no rim at 6M or outside; the thread leaves the page on all visible outer turns and falls through 6M.
- Higher resolution: 230 dpi, the studio default.
- r03 had no critique; its gate failures (crowding, hotspot, chopped ghost, loose inner end) are gone.

**Gate: PASS.** 21 strokes, 8.1 m of ink, crowded share 0.003, hotspot 32 mm at (132.5, 102.5), page used 0.69. Smallest gap between turns outside 6M: 2.05 mm. Tallest swing, crest to trough: 11.8 mm.

**Drafts.** v1 = the brief's start. v2 = swing curves. v3 = denser wave, calmer far field. v4 = larger scale, 0.7 power. v5 = tighter pitch (thread end smeared along the horizon). v6 = linear tone (a turn sliced at the right frame; fixed by moving the hole 3.5 mm left). Each has its `_piece.py`. That is more renders than the three revisions asked for: v4 to v6 were parameter trials.

**Self-score.** Hierarchy 8, grid 8, tension 8, negative space 8, craft 9, legibility 8, depth 8, completeness 9. Science: truth 9, encoding 8, insight 8.
**Weakest points.** The flare reads as mid grey, not black, from 3 m. The three nested smooth curves round the hole can look like rings until you follow the thread. The thread's landing on the horizon is a small hook that needs a close look.
