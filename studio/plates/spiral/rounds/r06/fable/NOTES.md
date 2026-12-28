# ONE LINE, Direction B "the signal" — r06, line fable: the winding makes room for the light

## Concept
One thread is wound over the disk and seen at 60 degrees through the bent light of the hole. It shakes with the light
that reaches us: crest height is linear in observed flux (8 mm at F = Fmax), and the wavelength is 2.8 mm x (1+z)
along the thread, so blueshifted light on the left is hatched tall and tight and redshifted light on the right is low
and long. The winding itself is fitted to that light: each lane is exactly the room its two crests need on the bright
side, plus a margin of paper. So on the left the turns pack crest to crest into one dark flare, and everywhere else
the same lanes stand open. At 6M the light goes out. The thread is still, makes one free-fall turn and ends on the
horizon curve. One red curve, the ghost, arches over the hole and stops where the disk hides it.

## Cut policy (as applied)
- **Page frame.** The thread is 13 strokes, cut only by the frame. Scale, winding phase and hole position were chosen
  together so that the frame falls between turns: the nearest turn that stays on the page is 5.7 mm inside the top
  frame (at (200, 21) mm), 7.5 mm inside the bottom and 7.0 mm inside the right; on the left the nearest is about
  10 mm inside. Every stroke longer than 50 wavelengths has a crest top locked to the frame at both ends, shorter ones
  at the entry only; this changes the wavelength by at most 0.7%. `to_page` drops slivers under 15 mm (the brief's
  rule): these are only the last clipped crests beyond a stroke's first frame contact, never a whole arc.
- **Horizon curve.** The thread ends on it once, at page (223.8, 89.8) mm, 0.03 mm from the drawn curve, on the right
  flank. The horizon curve is closed.
- **Behind the disk.** The ghost is walked from the top of its arch down each side and ends where it touches the
  DRAWN thread at r >= 6: page (157.2, 114.5) and (241.4, 111.7) mm. It never ends on bare paper.
- No other end: none at 6M, none at an outer radius, no spacing lifts (no fourth tuple item). The thread is computed
  from 60M; the page reaches 31.7M.

## Kept from earlier candidates
- r04 and r05 fable: 60 degrees, one linear crest scale, Doppler wavelength measured along the thread, hole right of
  centre, the ghost cut on the drawn wave, swing along a family of curves that never meet.
- r05 fable: round caps on straight flanks (rebuilt here as a true 2-D path, see new idea 2).
- r04 and r05 opus: full bleed to the frame on all four sides, the flare as a dense mass, the phase locked at the
  frame, a wider lane at 6M. The owner wrote "here we are getting there" on r05 opus, so the sheet is now filled.
- Not kept from r05 opus: the full ghost ring. At 60 degrees the ghost passes under the hole at b = 6.64M, while the
  disk in front at 12M is already at b = 6.04M, so the lower ghost is truly hidden. See the owner section below.

## New ideas (none tried before on this plate)
1. **Flux-fitted winding (spacing law).** lane(r) = AMP (T(r) + T(r + lane)) / S + margin(r), where T is F/Fmax on
   the approaching side. The lane is solved self-consistently, so the paper left between crest tips on the bright
   axis is exactly margin(r): about 5 mm at the first loud turn, 7 mm at 14M, 12 mm at 18M and 28 mm at 30M. Turns cross the bright axis at
   r = 8.8, 11.3, 13.6, 15.8, 18.1, 20.5, 23.2, 26.2, 29.8M. Earlier laws were arithmetic (r04), self-similar
   (r05 fable) or tied to emitted flux (r05 opus); none was tied to the drawn wave.
2. **Meander wave as a path.** Each half period is built as a 2-D path: straight flank, elliptical cap (half-width
   0.23 wavelength, height at most 0.75 of the crest), straight flank. Flanks can be near vertical, which a function
   h(s) cannot draw, so tall crests become hatching strokes with round tips. Height is exactly AMP x F/Fmax at the
   crest's own centre.
3. **Swing along the normals of similar ellipses.** Crests swing along y = C |x|^p about a point 10 mm above the hole
   (the images of the turns are centred there, lifted by lensing), p = 2.0 above and 3.2 below. Crest-weighted lean
   from the thread's normal: 4.0 degrees above, 1.5 below; worst 10.1 where crests exceed 2 mm. r05 fable had 7 and
   11, worst about 30.
4. **A wide still lane at 6M.** The margin swells by 2.4M at the inner edge, so the pitch at 6M is 3.85M, the inward
   speed there is v = 0.059, and the fall takes 0.99 turn (1.17 in r05). The centre holds one still spiral arm.

## Critic mandates (r05 fable)
1. *Give the flare weight; one more tall turn left of the hole; fill the slack lane.* Seven wobbling turns now sit
   left of the hole (r05 had three), with 5 to 12 mm of paper between crest tips in the flare. Ink went from 3.4 m to
   11.4 m. One linear scale, nothing clipped: `piece()` asserts at least 0.9 mm between turns (smallest 1.90 mm).
2. *Make the end of the fall unmistakable; enlarge the silent centre.* The centre is larger (7.5 mm per M, was 6.0;
   the first loud turn is 3.85M outside 6M) and holds one still turn instead of 1.17. The thread lands on the right
   flank of the horizon at 26 degrees, measured over its last 2 mm. I did not get a steeper landing, and say why:
   in the disk plane the free-fall path meets r = 2 at 29 degrees whatever the winding, and a scan of all phi6 gave
   at most 36 degrees on the page. A plunge drawn steeper would be a lie. The distance to the horizon curve does
   narrow visibly: about 19 mm at 80 mm before the end, 7 mm at 40, 5 mm at 20, 4 mm at 10.
3. *Crop with conviction; finish the curves.* Turns now leave through all four sides and the frame sits between
   turns (numbers under Cut policy). Crest tips are arcs sampled every 0.06 mm before the renderer's 0.5 mm step; the
   lean that pinched the tips at lower left is gone (new idea 3).

Also from the opus critiques: ghost cut at the disk; flare as tone; no seam ticks; no stair-step (lean under 10
degrees). The wobble fades continuously with flux; it is drawn straight only under 0.15 mm in total.

## Owner's feedback
- *"some of them are cut ... respect too much the boundaries of the disk ... full representations ... cut the lines
  with intention"*: no rim anywhere; every end is the frame, the horizon or the disk in front, listed above.
- *r03: "its missing the bottom part"*: I read this as the ghost under the hole, which r02 showed below a finite
  disk. With the full disk the owner asked for, that part is behind the near side, so I did not draw it through the
  disk (the r05 opus critic scored that as untrue). What I could do truthfully: the wide lane at 6M uncovers more of
  the ghost's flanks, which now run down to 15 to 18 mm below the hole's centre. If the owner wants the lower ghost
  regardless, it is a one-line change in `ghost()`.
- *r04 fable: "good"; r05 opus: "here we are getting there"*: I kept the readable signal of the first and took the
  full, dense sheet of the second.

## Numbers
- Gate: **PASS**. 2 pens, 15 strokes, 11.4 m of ink, 1.8 m of travel, crowded_share 0.0 (0 mm), hotspot 26 mm at
  (117.5, 92.5), page_used 0.66, on page.
- Set-up: 60 degrees, 7.5 mm per M, hole at (199, 96.5) mm, phi6 2.15, AMP 8.0 mm, WAVE 2.8 mm,
  margin(r) = 0.40 + 0.19 (hypot(r - 6, 8) - 8) + 2.4 exp(-(r - 6)) M.
- Smallest distance between two drawn turns on the page 1.90 mm. Highest crest 7.63 mm (tone 0.954: no turn passes
  exactly through the flux peak; nothing is clipped). 1+z on the page 0.82 to 1.99.
- Scale check against the brief's table at 10M, 60 degrees: left 0.958 -> 7.66 mm, front/back 0.230 -> 1.84 mm,
  right 0.081 -> 0.65 mm.
- Drafts: `drafts/v1.png` (even margins 0.75M + 0.10 (r - 6): paler flare, 10.2 m) and `drafts/v2.png` (this
  render), each with its `_piece.py`. Two official renders. Six low-resolution previews went to the session scratch
  folder while choosing lean, winding and placement; they are not kept here.
- `OMP_NUM_THREADS=1 uv run python studio/plates/spiral/rounds/r06/fable/piece.py` prints all of the above.

## Honest self-score
Art
1. Hierarchy 8.5: the packed flare dominates at 3 m; the silent centre with the red arc is second; the change of
   wavelength left to right is third.
2. Grid and alignment 7.5: frame exact, crest tips of the loud turns line up level with the hole; the top turn
   stops 5.7 mm under the frame, which a critic may still call hovering.
3. Tension and asymmetry 8.5: hole at two thirds, all the weight on the left, real crops on four sides.
4. Negative space 8: the still centre is large and shaped; the lanes on the right are open; the bottom third is
   evenly ruled rather than quiet.
5. Craft for pen 8.5: 15 strokes, no crowding, round tips, hotspot 26 mm.
6. Concept legibility 8: loud left, silence, one hooked fall. No labels.
7. Depth 7.5: lanes open and crests shrink with distance; occlusion only at the ghost's feet.
8. Completeness and cuts 8.5.
9. Mass and surprise 8: hatched bands that are also a measurable signal.

Science: truth 9; encoding fidelity 8.5; insight legibility 8.

Known weaknesses
- The landing is 26 degrees, a hook and not a plunge. The still turn and the horizon curve are still two ovals.
- The flare can read as concentric bands before it reads as one spiral; the spiral shows in the changing band width
  and at the single still arm.
- Stroke ends at the top frame are short flank tails, because a tall meander is cut there.
- Two short corner arcs remain (32 mm bottom right, 41 mm top right).
- The wide lane at 6M is a pen choice, not physics; the brief allows the pitch to be chosen.
