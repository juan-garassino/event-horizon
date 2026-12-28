# The black-hole studio (adapted from PromptPlot's STUDIO.md)

Goal: new representations of the Schwarzschild black hole and its disk that are TRUE, complete on the
page, and safe to plot. The six existing modes stay as they are; the studio only adds.

## Roles
1. **Curator (main loop).** Owns the catalog and the backlog, writes the one-line brief, chains the
   agents, keeps the set coherent, and is the last check before the owner's vote. Never overrides a
   double fail silently.
2. **Field expert (general relativity).** Writes the dossier section of the brief: the true thing in at
   most 5 lines; equations exact enough to implement; which tested function in `eventHorizon/physics`
   supplies each quantity, and what new physics is needed (with a numeric check); allowed
   simplifications against distortions that would make it a lie; what people commonly get wrong.
3. **Visual translator.** Writes the encoding section: the one-glance statement; which quantity becomes
   position, length, density, angle, pen; composition on A4 landscape; what each pen means (at most 3);
   the CUT POLICY for this piece; two different directions A and B; the forbidden list.
4. **Designers, two lines (Fable and Opus).** Each builds `piece.py` in its own folder on the shared
   kit, renders SVG + high-resolution PNG + stats, looks at the render, revises up to 3 times (every
   draft kept), writes NOTES.md. Never touches another candidate's folder or the repo.
5. **Critic panel, cross-model.** Sees the PNG cold (no code, no notes): art critic on RUBRIC.md, science
   critic on the brief's "true thing". Exactly 3 concrete mandatory changes. Writes `critique.md`.
6. **Fabrication gate (no LLM).** `kit/gate.py`: on the page, at most 3 pens, pen lifts, ink and travel
   length, long side-by-side runs closer than 0.45 mm, ink per 5 mm cell. Automatic, not negotiable.
7. **Owner.** A `feedback.md` beside a render outranks both critics.

## The loop
brief (expert + translator) -> round 1: two designers, one per direction -> gate + critics (each line
judged by the other model) -> round 2 and 3: fresh designers read every earlier candidate, critique and
owner note, answer the mandates and try one new idea -> owner votes -> the winner is promoted into the
package as a real mode (handler, CLI mode, SVG/G-code export, test, docs).
Two fails on the same mandate: back to the translator. Encoding unworkable: back to the expert.

## House rules
- Exact math from the tested physics only. New physics lands with a test before it is drawn.
- CUT POLICY: a line ends only at the page frame, at the horizon or shadow, or where something in front
  hides it, and the brief says which. No dashes from masking, no stopping at an arbitrary disk rim.
- Lines only. Tone comes from line density: hatching down to 0.5 mm is welcome; ink stacked closer than 0.45 mm for long runs is not.
- Every round is kept in its own folder: `studio/plates/<slug>/rounds/rNN/<line>/`; the brief is `studio/plates/<slug>.md`.
- Previews at 230 dpi or more, so the owner can judge detail.

## Commands
- Render a candidate: `uv run python scripts/studio_render.py studio/plates/<slug>/rounds/rNN/<line>/piece.py`
  (writes render.svg, render.png, plate.gcode, stats.json beside it).
- Gate any plate SVG: `uv run python studio/kit/gate.py path/to/render.svg`.
- Review page with a feedback box per render: `uv run python scripts/studio_gallery.py` (http://127.0.0.1:8766).
- Lens tables live in `studio/tables/` (`i80.npz`: disk 6M-50M; `wide{30,60,80}_n{0,1}.npz`: disk 6M-160M).
  Build another with `uv run python studio/kit/build_table.py ORDER INCL_DEG OUT.npz` (several minutes).

## Wave 2: break the wall (owner, 2026-12-24)
Wave 1 produced tidy, sparse plots of one equation on a white sheet. The owner asked for all of the
following at once, "but don't go far from the science either: it is about time, space, curvature and
singularity".
- **Subject.** Spacetime itself: curvature, the flow of time, the horizon, the singularity. Not only the
  disk seen from far away.
- **Mass and texture.** Dense fields of thousands of lines, hatched darks against shaped voids, tone ramps.
  A plate with under 15 m of ink is probably too timid.
- **3D forms.** Hidden-line surfaces in perspective (`kit/forms.py`: Camera, HiddenLine), things lying on them.
- **Poster styles.** One declared canon per plate: BAUHAUS (geometry, big discs and bars, one scarce accent,
  asymmetric), ART DECO (ray fans, stepped borders, symmetry allowed, exact spacing), SWISS (strict grid, one
  huge element, radical white space, two pens), POP (bold repetition with meaningful variation). Think of each plate
  as a poster, but with very little text (owner): at most one short title of one to three words, or none;
  no captions, labels or legends. Lettering is `forms.text`; hatching is `forms.hatch`.
- **Chaos meets the hole.** Matter and light as orbits: precessing rosettes, zoom-whirl orbits, scattering,
  drawn as dense families like the attractor plates of the form-collapse project.
Every mark must still mean something true: a drawing that only decorates fails the science scores.

## Owner votes
The gallery has a thumbs up and a thumbs down under every render, saved as `vote.txt` (`up` or `down`) beside it;
written notes stay in `feedback.md`. Both outrank the critics.
- `up`: the direction is right. Keep what works and build on it; read `feedback.md` for what to push.
- `down`: the candidate needs a full review. Do not re-tune it: go back to the brief, find why it fails
  (concept, composition, readability), and start again from a different idea. `feedback.md` may say why.
- no vote: not reviewed yet.

## Finishing: the hole is not a blank sticker (owner, 2026-12-24, after rounds 8 and 9)
Nearly every recent candidate is thumbs up with "this BUT BETTER and we are at 90%". The directions are
found: rounds from here FINISH a plate (same idea, same composition, better drawn); they do not recompose.
Three notes the owner repeated across plates:
- **"horizon is too sharp of a cut"**: no white disc with one hard outline at which hundreds of lines are chopped.
- **"what's inside?"**: the inside of the hole must hold something true, not bare paper by default.
- **"what's outside?"**: the field reaches the frame on all four sides, or is cropped by it on purpose; never
  an arbitrary rim with blank paper beyond.

True answers (state the one used in NOTES.md):
- **Plates that draw paths in space or spacetime** (light rays, falling matter, light fronts): nothing stops at
  r = 2M. In horizon-penetrating coordinates every infalling path crosses the horizon smoothly and ends at r = 0;
  the orbit equations in (r, phi) are regular through 2M. Carry the lines inside to the singularity and mark the
  horizon by a change (pen, spacing, hatch direction, one thin circle), not by an edge where the ink stops.
- **Plates that draw what a distant camera sees**: the dark disc is the image of the horizon. Inside it, only
  real quantities: for example where each captured ray lands on the horizon (a ray of impact parameter b < 3 sqrt 3 M
  crosses r = 2M after turning through dphi(b) = integral from 0 to 1/2M of du / sqrt(1/b^2 - u^2 (1 - 2Mu)), zero
  at the centre and unbounded at the rim, so the horizon's own grid repeats toward the rim as the sky repeats
  outside it), or darkness built as tone with a stated spacing law. Never invented contours, never sky. Families
  outside tighten onto the rim with a density ramp; no chopped ends.
- A brief may make the void itself the content (LIGHT STANDS STILL: the horizon is the bare paper that opens
  between two families of light). Then the void must be shaped by the lines, never by an outline.

Every revision of a candidate is kept: before a re-render, copy `render.png` and `piece.py` to `drafts/vN.png`
and `drafts/vN.py`. The owner may vote on a draft.

Workflow scripts of the owner-driven rounds are kept in `studio/_runs/`.

## Owner's finishing notes (2026-12-26) — these outrank critics
On the style posters: "we are going in right directions, but they are missing ... the technical or the artistic
touches to make it better ... missed balance, but also proportions, meaningful details, and not just lines.
boundaries need to be created natively and naturally, not just with trims".
- **Balance.** Weigh the sheet: masses, voids and accents must counterweigh each other across the page. Check it
  by squinting at the render; say in NOTES.md what balances what.
- **Proportions.** Sizes and distances are chosen, not left over: use the physics' own ratios (2 : 3 : 3√3 : 6)
  and simple page ratios (thirds, golden section) for where elements sit and how big they are.
- **Meaningful details.** Add small secondary forms that each say something true (a body at a true orbit radius,
  a tick at the photon sphere, a broken arc where light winds), never ornament without meaning.
- **Not just lines.** Build solids, tones and textures: hatched masses of different pitch so the hole is the
  darkest form, graded tone, dots, filled discs, bold against fine.
- **Native boundaries, not trims.** Do not compute a field over the whole page and then clip it with a bar, a
  rectangle or the frame. Each form must be generated with its own natural edge: a family of curves that starts
  and ends on a real curve (the horizon, a caustic, an orbit, another form's outline), a shape whose outline is
  itself a true curve, a fill bounded by the curves it belongs to. A straight mask edge is allowed only when the
  mask is itself an element with a meaning.

## Owner's marked regions
In the review page the owner can drag boxes on a render where something makes no sense. They are saved beside
the render as `marks.json`: each mark has a note (may be empty) and `mm` = the box in millimetres from the
sheet's top-left corner (the render is the whole 297 x 210 sheet). A marked region outranks the critics: the
next designer must look at exactly that part of the render, work out what is wrong there, and fix or remove it,
and say in NOTES.md what was done for each mark.

## Owner's order of preference
On `/rank` the owner drags the versions of a piece into order. `studio/plates/<slug>/ranking.json` lists them best first.
When it exists, the first entry is the base for the next round, ahead of votes, critic scores and round number.

## Fills and edges (owner, 2026-12-26)
The owner rejected, again and again: "the parallel lines", "zig zags", "why we have this 45 degree zig zag",
"the trims", "why they trimmed?". So:
- **No serpentine hatch**: never join hatch lines with U-turns (the zigzag edge). No 45-degree diagonal hatch.
  No block of straight parallel lines used as a generic "solid".
- **Fill along the form**: with the physics' own curves, or with `field.soft_fill` / `field.graded_disc` (see "One
  continuous field"). `forms.flow_fill` only for closed rings: on open shapes its lines end against the far edge,
  which the owner reads as crashing.
- **No offset look**: the owner rejected nested offsets of an outline ("this is offsets?", "too much of an offset,
  like the ring"). `forms.contour_fill` is only for plain discs; on any other shape it leaves seams and mazes.
- **No trims**: see "Native boundaries" above. A curve family ends on a true curve, not at a cut.
- **Every body explained**: the owner asked "what are the other bodies?". A small disc, dot or satellite is
  allowed only if a viewer can tell what it is (an orbiting body on a drawn orbit, at a true radius); otherwise
  remove it.

## Owner's review of rounds 4 and 5 (2026-12-26)
- **"Too trimmed"** is still the main fault: forms sliced by a straight or arbitrary edge. A form should close,
  taper to a point, wrap behind something, or arrive at a real curve.
- **"Too tangent"**: two forms that only just touch look like an accident. Overlap them clearly or leave a clear gap.
  This is about whole bodies. Lines are the opposite: they should merge tangentially (next section).
- **Lone thin lines** ("I don't like the one-line things, unless really thought and meaningful"): remove single hairline
  circles, axes and connectors unless each one is needed to read the idea; give a needed one real weight.
- **"More more more", "missing something", "needs more thought"**: the liked posters want more depth and
  richness, meaning a second layer of true physics, not decoration.

## One continuous field (owner, 2026-12-26, review of rounds 6 and 7) - read this first
The owner's words: "can we create more smoother, continuous deformations"; "it is too crashing and topping, instead of
adapting and continuously creating the shaping"; "the cut! instead of tangency merges"; "more tangent!"; "not super
continuous, like one line style, not crashing and trimming"; "it's not a sticker, it's the piece all together"; "too
offset, parallel, and not with some kind of scaling but stable"; "it is not a black hole because it is not deforming the
space". Their favourite plate, `lensed-sky` r12 ("amazing"), is one field with no line stopping against another.
- **One field, not stacked pieces.** Do not lay forms over each other and cut what is behind. Build one smooth function
  that contains every form and draw its level lines (`studio/kit/field.py`: `grid`, `level_lines`), so lines swell,
  squeeze, part around a body and close behind it (`flow_around`). The lens map of a smooth far pattern does this exactly.
- **Space must visibly deform.** Far from the hole the pattern is calm and regular, so the eye sees what the hole does
  to it near by. If everything swirls, nothing is deformed.
- **Lines never crash.** A line may close on itself, merge tangentially into a neighbour (`field.merge`), run off the
  page with its whole field, or end as an intended free tip in white paper. It may not stop against another line at an
  angle. stats.json counts these as `crash_ends` with their places (`crash_at`, mm). Lensed Sky has 0; the plates the
  owner marked had 330 to 1148. Aim for 0; each remaining one needs a physical reason in NOTES.md.
- **One thing in front of another**: outline the visible part of the hidden form and give it its own closed lines
  (`field.soft_fill`), or let its lines bend and follow the edge. Never slice its fill.
- **Scaling, but stable.** Spacing changes smoothly and steadily (from about 0.5 mm to 1.2 mm or more), never one repeated
  offset and never jumps. Discs, the hole included: `field.graded_disc` with a shifted focus, darkest at the rim.
- **No sticker outlines**: no uniform border round a finished picture. The outer edge is where the lines themselves turn.

## Owner's review of the one-field rounds (2026-12-26, 16:00)
- The method works: thumbs up on bauhaus-disk, deco-rays, science-poster, opart-lens, engraved-hole and both Van Goghs.
- **No claws**: "the claws", "those look like claws... I don't like that part" (woodblock-wave r03, r04). No hooked fingers,
  talons or hand-like tips, anywhere.
- **Continuity must not cost weight or character**: pop-holes r08 up, r09 (paler) down; cubist-hole r02 up, r03 and r04 down
  (the planes and the two views were lost in a ruled field). Keep what made the liked version itself.

## More style canons (owner, 2026-12-26: "let's try with some, and something more like Van Gogh")
Use a movement's vocabulary; never copy or re-stage a specific existing artwork.
- **OP ART**: one strict regular pattern (dots, checks or rings) and one deformation. The pattern fills the sheet and the
  deformation is the true lensing or curvature, so the form appears only through size, spacing and contrast. Black, plus
  at most one colour. No outlines around the illusion, no extra furniture.
- **JAPANESE WOODBLOCK (ukiyo-e)**: bold outlines that swell and thin, large flat tones, graded tone (bokashi) built from line
  density, a high or cut viewpoint, strong empty space, one great curling form against one small still one.
- **ENGRAVING**: volume from swelling lines. Lines follow the form's surface; thickness is built from close parallel passes that
  open and close (about 0.45 mm apart); cross-contours only in the deepest shade. True light and shadow, full tonal range.
- **CONSTRUCTIVISM**: heavy diagonals, wedge against disc, red and black on white, extreme scale contrast, forms in
  collision, dynamic imbalance held by one counterweight. Edges are deliberate forms, not crops of a field.
- **VAN GOGH-LIKE (post-impressionist brushwork)**: the sheet is made of short directional strokes, each a SINGLE PEN
  TRACE, laid side by side in streams that swirl, collide and part. Direction, length and density carry the energy;
  complementary colours (deep blue against yellow-orange, a dark third) sit next to each other unmixed. Nothing is outlined or
  ruled; forms emerge from the change of stroke direction. A little irregularity in length and angle (seeded) keeps it
  handmade. EXCEPTION for this canon only: short separate strokes are the form itself, so the no-short-strokes rule and
  the 1500-stroke gate limit do not apply (up to about 4500 strokes; crowding, hotspot and pen limits still hold). Strokes
  are curved marks of about 3 to 14 mm that follow the flow.
  OWNER (2026-12-26): "the Van Gogh ones need to be single traces, not the recreation of the thicker one". One stroke = one
  open line, drawn once: no outlined capsules, hairpins, nested passes or loops imitating a thick brush. Weight and tone
  come only from how close, how long and how many the strokes are, as in a reed-pen drawing.
  OWNER (2026-12-26, on round 4): "the Van Goghs need a bit more variety of colours and maybe more spacing". Up to SIX pens
  here: for example deep blue, light blue, blue-green, yellow ochre, orange and a dark. Neighbouring strokes in a current
  vary between related hues (two or three blues; ochre with orange), whole strokes at a time, with a few strokes of the
  complementary colour as sparks; not confetti, the big colour masses must still read. More air: about 0.8 to 1.4 mm
  between neighbours, paper showing through, tighter only at the brightest places and in the hole. About 2000 to 3200
  strokes. OWNER, next round: "going in the right direction but the colours need to be a bit more mixed". Mix side by side,
  stroke by stroke, as the eye blends paint: in any patch about 55-65% the leading colour, 20-30% its neighbour hues, 10-15%
  a contrasting colour (light blue and red inside the ochre gas; ochre and orange inside the blue night). No large area in
  one pen, no hard colour border: one colour thins out while the next comes in over 20-40 mm. This replaces "a few sparks";
  seen from afar the sun must still be warm and the night still blue. `piece()` returns "pens": 6 and "strokes": 4500 so the gate uses this style's limits.
- **CUBIST (in the spirit of Picasso)**: one subject seen from several sides at once. Interlocking planes with bold contour,
  each plane its own viewpoint and its own tone; planes overlap, share edges and pass through each other; a restrained
  palette. The truth behind it: light bending really does show the top, the far side and the underside of the disk together.
  Every facet must be a true view at a stated angle. Planes meet on shared contours, never as a sliced field or a panel grid.
- **BIOMORPHIC SIGNS (in the spirit of Miro)**: a few free, living shapes and signs floating in open space: swelling black
  curves, flat solid blobs in primary colours, dots, a star, a crescent, one long wandering line that joins things. Colour
  changes where shapes overlap. Playful and exactly balanced. Each sign is a true thing (hole, photon ring, lensed star
  pair, a wandering orbit), simplified by hand, not a computed plot. The long line needs real, varying weight.
