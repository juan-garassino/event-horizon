# Wound Spokes, round 3, line fable: the ruled sheet

## Concept
The whole disk is ruled with straight parallel lines, 3.5M apart, like a sheet of lined paper, and left to orbit for T = 110. Seen from 60 degrees with the light's travel time, the ruling is still plainly a ruling at the edges of the page; towards the hole the same lines lean, fold into hairpins and wind into a dense coil round the bare eye. The red line is the one ruled line that passes through the hole: a diameter, so the only pair of true spokes on the sheet. It enters from the top frame and from the bottom frame and winds in from both sides to the horizon. Page 78M wide (3.42 mm per M), eye left of centre and a little low (about 104 mm from the left, 88 mm from the bottom).

## Cut policy applied
- A line ends only at the page frame or at the horizon. Every painted line is computed out to 380M (the tables hold to 400M), far beyond the page, and handed to `finish()` whole. No mask, no `covered()`, no layer spacing; `lifted_mm` is 0.
- Measured on the SVG: 34 strokes. 28 run frame to frame. 6 end at the horizon's image (r = 2.05, the brief's stopping radius): these are the three lines (red and its two neighbours) whose middle part was painted on gas that has since fallen in, so each gives two arms, 257 to 389 mm long.
- Nothing ends, gaps or changes at 6M or at any rim.
- Corner pieces: the lines that cross a corner are 16, 31 and 48 mm (top left) and 19 and 42 mm (bottom right). Draft v1 had a 1 mm nick in the bottom-right corner; the window was moved 2 mm to remove it.

## Kept, and from where
- r01 and r02 opus (the two renders the owner marked "yes"): the 60 degree storm with the eye left of centre and a dense oval coil. I built on that line's viewpoint, not on the fable line's 74 to 80 degree profile, which the owner called "okish" twice.
- r02 fable: finely sampled true curve instead of smoothing, and one rule for all lines with the frame and the horizon doing all the cutting.
- Critics' praise kept: the red line as the clear second read (both lines); a heavy wound mass against long straight lines (asked of opus in r01 and r02).
- r02 opus's critic asked for honest, equal spacing: every line here is painted at the same 3.5M pitch, none is left out.

## New idea
**A new spacing law: parallel ruled lines instead of radial spokes.** Every earlier candidate painted spokes from the centre, so the lines were already converging and curved everywhere on the page, and both critics said the "once straight" origin did not land. A ruling is recognisably straight and evenly spaced wherever shear is weak, so the far field itself shows the starting state and the coil shows what the hole did to it. It also gives a form no earlier round had: lines that pass the hole at a distance fold into hairpins, because their nearest point is carried ahead of both ends.

The physics is the brief's, unchanged. A painted point at (r0, phi_p) is found at r = `start_radius(r0, -t)` with azimuth phi_p + `wound(r, t)`, and the camera sees it at the t that solves t + `delay(phi, r)` = T (bisection per point). For a radial line this reproduces `physics.arm` to 1e-9 in azimuth and 1e-10 in radius (checked at T = 60 and 100). Same T and drift for every line; delay kept; trailing sense kept; no rim at 6M.

Departure for the curator: the brief says "spokes" and 14 to 16 arms. Only the red line is a spoke pair. I read the essence line ("paint straight lines across a disk of orbiting gas and wait") as allowing it; the curator should decide.

## Critic mandates (r02 fable)
1. **Kinks in the right-hand bend.** The bends are now sampled adaptively: the parameter along each painted line is refined until neighbouring points are under 0.12 mm apart on the page, so curves are true curve, not interpolation. The scale is also 3.42 mm per M instead of 9.21, so the curvature step where gas passes 6M (real in the model: drift becomes free fall) is too small to see. No smoothing applied.
2. **Hook tips as round turns.** Same refinement; the hooks at the eye are kept and draw as round turns at full size (checked on an enlarged crop). There are only six of them, since only three lines reach the horizon.
3. **Loose rim ends, orphan lower-right piece.** The composition is new, so the named spots no longer exist. Rim ends: six, spread round the eye. Lower right: crossed by the ruling itself, every piece visibly one of the family. Corner pieces are listed above.

## Owner's feedback
- "some of them are cut": no line is cut except by the frame or the horizon; checked stroke by stroke on the SVG.
- "respect too much the boundaries of the disk": the lines run to 380M and leave through all four frames; the page shows about 50M.
- "cut the lines with intention": the ruling is tilted 58 degrees in the disk plane so lines cross the frame at a clear angle, none runs along it; the 1 mm corner nick was removed.
- r01 and r02 fable feedback.md ("okish", "opkish"): no specific instruction; I took it as a reason to leave the profile view and build on the storm the owner approved.
- Paper: gate below, with no spacing trick.

## Gate (stats.json)
PASS. 2 pens, 34 strokes, 7.4 m of ink, 4.4 m of travel, crowded share 0.0%, hotspot 21 mm at (87.5, 132.5) mm, page used 0.80, on page. The kit's gate measures crowding at 0.45 mm; re-measured at the 0.7 mm named in the task it is 9 mm of ink, 0.1%.

## Drafts
- `drafts/v1.png`: eye at ex 0.31. A 1 mm nick in the bottom-right corner.
- `render.png` (v2): ex 0.318. Final. One revision used.
Low-resolution scans (other tilts, widths and T) are in /Users/engenious/.claude-tmp/claude-501/s/822905127120/scratchpad/ws_fable_r03/, outside the repo.

## Honest self-score
Art: hierarchy 8.5, grid and alignment 8, tension 8.5, negative space 7, pen craft 8.5, concept legibility 9, depth 7.5, completeness and cuts 8.5, mass and surprise 9 (average 8.3).
Science: truth 9, encoding fidelity 9, insight legibility 9.

Weak points:
- No generous quiet zone: the ruling covers the sheet (page used 0.80). The open places are the eye and the pockets inside the hairpins at the lower left and right of the coil.
- The eye is small (about 27 x 20 mm) and only six line ends mark its rim.
- Depth comes from tilt and the lifted far side only; it is easy to read the sheet as flat fluid marbling.
- The short corner pieces (16 and 19 mm) remain.
- It departs from the brief's radial spokes, as said above.
