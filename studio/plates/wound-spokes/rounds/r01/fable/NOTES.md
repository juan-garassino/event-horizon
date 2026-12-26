# Wound Spokes, round 1, line fable (Direction B, "the breaking wave")

## Concept
Fourteen straight spokes painted on the gas, seen 60M of time later from 80 degrees and from close up (page 32M wide, 8.34 mm per M). The orbit has sheared every spoke into a trailing arm, and the near edge-on view turns the set into a profile: level lines come in from the left frame, dive under the hole, turn back at the right and arch over it as the far side of the disk, lifted by bent light. Each arm then falls through 6M without a mark and ends in its small hook on the horizon's image. One arm is red: in from the right frame, over the arch, down the left, under the eye, into its hook.

## Cut policy applied
- Every arm is computed from 160M to r = 2.05 and handed to `finish()` whole. Only the page frame and the horizon end a line.
- Measured on the SVG: 14 arms, each with one end on the frame and one on the horizon's image. One arm leaves through the right frame and returns, giving a 15th stroke of 153 mm with both ends on the frame (lower right). No piece is shorter than 150 mm and no corner is cut by a stub.
- No `covered()`, no mask, no layer spacing, nothing lifted (`lifted_mm` 0). Nothing ends, gaps or changes at 6M.

## Kept, and from where
There is no earlier round. Kept from the brief's B start: inclination 80, 14 arms, T = 60, red = arm 4, and the build-note code (physics loaded by path, arms from `ph.arm`).

## New idea
Tighter crop with the eye pushed further right and low, and a chosen phase.
- Width 36M to 32M: the eye grows to about 65 x 40 mm, the hooks get larger and the bundle under the hole opens (crowded share 1.7% to 0.4%, hotspot 30 to 25 mm).
- Eye at 194 mm from the left and 78 mm from the bottom (ex 0.67, ey 0.35), so the level lines from the left are longer and the arch leaves through the right frame instead of closing on the page.
- Phase 5/84 of a turn (of six phases tried, see below): it is the one where no arm cuts the lower right corner in a short piece and where the upper left quiet zone is bounded by a single line from the top frame.

## Critic mandates and owner feedback
No critique exists yet for this plate. Owner's standing feedback:
- "some of them are cut": no line is cut except by the frame or the horizon; checked stroke by stroke.
- "respect too much the boundaries of the disk": arms are computed to 160M, far past the 16M to 21M the page shows, so the disk has no edge on the sheet; ten arms leave through the left or right frame, one through the top, one through the bottom.
- "cut the lines with intention": phase and window were chosen by the frame crossings (no corner stubs, one return only).
- Paper: gate numbers below; no spacing trick was used.

## Drafts
- `drafts/v1.png`: the brief's B start unchanged (36M, eye at 0.64, 0.36, phase 0). PASS, crowded 1.7%, hotspot 30 mm.
- `drafts/v2.png` = `render.png`: 32M, eye at 0.67, 0.35, phase 5/84 turn. Final.
- Between them two low-resolution scans (not kept as drafts): 8 variants of arms, T, width and eye position, then 6 phases plus T = 52 and 13 arms at the final window. All passed the gate; the rejected ones had a short corner piece at the lower right or a smaller eye.

## Gate (stats.json)
PASS. 2 pens, 15 strokes, 4.7 m of ink, 1.8 m of travel, crowded share 0.4% (17 mm; limit 3%), hotspot 25 mm at (182.5, 137.5) mm (limit 45), page used 0.42, on page.

## Honest self-score
Art
1. Hierarchy 8: the arch and eye dominate; the red arm is second; the hooks reward a close look.
2. Grid and alignment 7: margins exact and the level lines give a horizon, but there are no shared axes beyond that.
3. Tension and asymmetry 9: eye right and low, mass leaving through the right frame.
4. Negative space 8: upper left quarter is quiet with one line bounding it; the bottom band is a second, less shaped quiet area.
5. Craft for pen 9: 15 strokes, nothing lifted, 0.4% crowded.
6. Concept legibility 7: reads as a wave or whirl at once; that the lines were once straight spokes does not land without the title.
7. Depth 8: density squeezed under the hole and open above it reads as a tilted plane.
8. Completeness and cuts 8: all ends on the frame or horizon. Risk: the hook tips along the lower edge of the eye can be misread as stubs, since nothing draws the horizon itself (a ring is forbidden).

Science
- Truth 9: unmodified output of the checked physics, one T and one drift for all arms, delay included.
- Encoding fidelity 9: one scale, equal weight for the red arm, no modulation.
- Insight legibility 7: shear and the lifted far side are visible; the light delay and the freezing hooks need the brief to be recognised.

## Weak points for the next round
- The upper half of the eye is outlined by only three arm ends, so the eye reads as open at the upper right.
- Hooks at 0.5 mm point spacing are slightly angular at 30 cm.
