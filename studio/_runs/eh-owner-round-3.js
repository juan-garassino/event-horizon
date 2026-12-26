export const meta = {
  name: 'event-horizon-studio-owner-round-3',
  description: 'Two finishing rounds on nine plates from the latest owner thumbs and notes; Opus designers and critics',
  phases: [{ title: 'Design', detail: 'two Opus designers per plate' }, { title: 'Critique', detail: 'cold critique of each render' }],
}
const REPO = '/Users/engenious/Desktop/event-horizon'
const LINES = ['opus-a', 'opus-b']
const NROUNDS = 2
const SAME = '"siii! this BUT BEEEETTER and we are at 90%"'
// round = first round this run writes; a / b = the candidate each line finishes in that round
const PLATES = [
  { slug: 'lensed-sky', round: 10, a: 'r09/opus-a', b: 'r09/opus-b', owner: `Thumbs UP on all four of r08/opus-a, r08/opus-b, r09/opus-a, r09/opus-b, each with ${SAME}. On r09/opus-a also: "but whats inside" (its shadow is a blank white disc). Repeated today on older candidates: "can get better, what about inside" (r03) and "good ... whats outside?" (r04 and r05, which stopped at a circular rim with blank paper beyond; the recent ones already run to the frame: keep that). r08/opus-a filled the shadow with a dense black hatch and got the same thumbs up. Still standing from before: "MORE" (mass, interior structure, drama), and the critics' point that higher-order skies must sit at their TRUE scale.
The direction is settled: a centred hole, the heavy black current of the lensed sky running to the frame on every side, red and blue for the second and higher skies between the ring and the shadow. Do not recompose. BETTER means: (1) the inside of the shadow is neither blank paper nor an invented stack of skies: fill it with something true (see STUDIO.md, last section: the landing grid of the horizon is the natural mirror of the repeating skies, or darkness built as tone); (2) the interior skies get real body: complete closed loops at one uniform step, and each colour means one thing everywhere; (3) line A (from r09/opus-a): keep its calm frontal view; line B (from r09/opus-b): keep the dramatic tilted well the owner liked, but every ring in it must be a true thing under ONE declared radial map applied to the whole sheet (a stated stretch toward the shadow edge is a true map; an unexplained inflation is not).` },
  { slug: 'spiral', round: 10, a: 'r09/opus-a', b: 'r09/opus-b', owner: `Thumbs UP on r08/opus-b, r09/opus-a and r09/opus-b, each with ${SAME} (r08/opus-a has no vote). Standing notes: ONE continuous black line and ONE continuous red line, both always visible, the bottom lobe present, nothing starting from nowhere, the red never clotting over the hole, both entering at the frame and ending by merging into the horizon.
The direction is settled; do not recompose. The black trembling ribbon is nearly a finished poster. BETTER means finishing the RED line, which both critics found unresolved: give it body and a legible fate (not three bunched hair turns round the eye, not an ending hidden under a black ribbon), make the crossings read in depth without lifting the pen, bring both lines in at the frame with intent (alive at the frame, not a thin tail on blank paper), and end each in one long visible tangent merge into the rim of the hole. The hole itself must not be a bare outline that the lines merely stop at.` },
  { slug: 'wound-spokes', round: 7, a: 'r06/opus-a', b: 'r06/opus-b', owner: `Thumbs UP on all four of r05/opus-a, r05/opus-b, r06/opus-a, r06/opus-b with ${SAME}, and on every one of them: "addd red".
The direction is settled: the camera view of the wound whirl, with mass and winding, black plus a blue that means something; no concentric target rings in the eye, no hoop across the body, no sheet sculpture. Do not recompose. BETTER means: (1) ADD RED as a third pen with ONE true meaning and real presence on the sheet (not the hairlines of r05/opus-a). Choose the meaning from the physics and state it: for instance if blue is the approaching, blue-shifted side then red is the receding, red-shifted side; or red is the gas inside 6M on its plunge to the horizon; or red is the ghost image of the arms. (2) Blue keeps one meaning from frame to eye. (3) The eye: hook ends land on one clean common edge with no floating stubs, and the eye is not a blank hole (the brief: the arms stop where the gas falls through the horizon). (4) From the r06/opus-b critique: show the straight, unwound outer ends as well as at least one and a half turns, and no corner scraps.` },
  { slug: 'graph-paper', round: 10, a: 'r09/opus-a', b: 'r09/opus-b', owner: `Thumbs UP on all four of r08/opus-a, r08/opus-b, r09/opus-a, r09/opus-b, no notes. Today the owner also wrote on the early funnel versions (r01 to r03): "what about otside? horizon is too sharp of a cut". Standing notes: "interesting direction but can get MUUUUUCH better. too many lines in the structure"; "3d space we need to try to create a 3d grid"; "the 3dness of the space needs to go to where its white as well".
The direction is settled: a 3D lattice of bars filling the sheet to the frame, bending toward a red hole. Do not recompose. BETTER means: every bar can be followed as a bar from the frame to the hole (no slivers, hooks, knots or near-parallel strips, above all in the ring just outside the hole); fewer lines, depth from occlusion and spacing; the bending toward the hole is unmistakable; and the arrival at the hole is designed, not chopped: bars narrow or tighten as they arrive, and what the hole holds is a deliberate, stated choice (the owner liked r09, where the bars run on to a centre; the critics object to a bare point: resolve it truthfully). Line B (from r09/opus-b): keep the tone in the cells, but grade it so it means something (stronger near the hole, open paper far away) instead of one even hatch.` },
  { slug: 'isoredshift', round: 10, a: 'r09/opus-a', b: 'r09/opus-b', owner: `Thumbs UP on all four of r08/opus-a, r08/opus-b, r09/opus-a, r09/opus-b, each with ${SAME}. Earlier: "MOREEEE BUT IS REALLY GOOD", and "the lines sometimes are too sharp of a cut".
The direction is settled: the full red and blue field of the shift, uncut, running to the frame, around a dark centre. Do not recompose. BETTER means finishing the CENTRE, the one thing both critics failed: the black core is now evenly spaced loops with no stated meaning. Replace it with the true field: contours continued for the gas plunging inside 6M and tightening onto the true rim of the hole; the ghost image's contours meeting the direct ones at the true join, with levels continuous where the physics makes them so; inside the rim only a real, stated quantity (see STUDIO.md, last section), never a bullseye. Open the pitch near the rim through the level law for the whole family, never by trimming lines; no stubs at the frame. Line B (from r09/opus-b): also bring back the fuller blue lobe of r08/opus-b.` },
  { slug: 'last-thread', round: 6, a: 'r05/opus-a (and its clearer parent r04/opus-a)', b: 'r05/opus-b', owner: `Thumbs UP on all four of r04/opus-a, r04/opus-b, r05/opus-a, r05/opus-b, each with ${SAME}. Standing notes: fill the sheet, far less white, bigger, cropped by the frame, no plain cylinders.
The white is solved and the forms are right; do not recompose. BETTER means the THREAD itself, which all four critics found missing or weak: the body must visibly thin and lengthen, form after form, into one line that leaves the sheet, as the climax and not as a node or a bundle; the red mark gets only half way round. Remove what only fills: even grey backdrop hatch, meander squiggles, stripes filled with nested loops, seams where two hatch families collide without an edge, burred or hooked line endings.` },
  { slug: 'watershed', round: 5, a: 'r04/opus-b', b: 'r04/opus-b', owner: `Thumbs UP on r04/opus-b with ${SAME}; thumbs DOWN on r04/opus-a (the tidy centred ball inside a ring); r03/fable stays up ("this is better, but can get better"); everything else is down. NOTE: r04/opus-b was still being revised while the owner voted. The image the owner saw is r04/opus-b/drafts/v1.png or v2.png; look at both and at the final render.png, and build on what the drafts share: the red body low on the sheet, black sheets of light sweeping round it and away to the frame, a large shaped white void, everything cropped by the frame.
So: not the object-in-a-shell of r04/opus-a. Do not recompose. BETTER means the truth of the plate readable at a glance (the critic of r04/opus-b: "an object in a shell, not two families of light hanging together at one surface and then parting"): light that was together is torn in two, one part sweeps away to the frame, the other folds over and ends at r = 0, and the bare paper that opens between them IS the horizon, shaped only by the lines and never outlined; clean line ends; more depth. Line A: the composition of drafts/v1.png, finished. Line B: the same idea and layout, with the inner family (outward-aimed light carried to the singularity) given as much body as the outer one.` },
  { slug: 'fountain', round: 4, a: 'r03/fable', b: 'r03/fable', owner: `Thumbs UP on r01/fable, r01/opus, r02/opus, r03/opus and r03/fable; DOWN on r02/fable. Today the owner wrote on EVERY fountain candidate: "horizon is too sharp of a cut", and on r03/fable: "horizon is too sharp of a cut, but it the best one of this ones... i think the sharp cut needs to be rethink and whats inside?".
Build on r03/fable: the black mane of captured light sweeping round the hole and the red fan that gets away to the frame. Do not recompose. BETTER means: (1) RETHINK THE HORIZON. It is now a blank white disc with one hard outline at which hundreds of black rays are chopped. Light does not stop at 2M: every captured ray carries on inward and ends at r = 0. Flamm's surface exists only outside 2M, so the inside needs a declared continuation (for instance the same rays continued with the orbit equation in the (r, phi) plane, or the interior drawn in its own true geometry); mark the horizon by a change, not by an edge where ink stops, so that the mane visibly pours into the dark. (2) Clean the red fan: no ladder rungs, torn wedges or staggered tips; every escaping ray reaches the frame. Line A: the r03/fable view, with the horizon and the inside solved. Line B: the same mane and fan, with a bolder answer to the inside (for instance the view tipped so that we look down into the hole).` },
  { slug: 'the-fray', round: 4, a: 'r03/fable', b: 'r03/fable', owner: `Thumbs UP on r03/fable with ${SAME}; thumbs DOWN on r03/opus and r02/opus ("i think the part that is like a cylinder remove the good thing of the others"); earlier ups on r01/opus and r02/fable carried the complaint "the cylinder".
Build only on r03/fable: the red vortex with its black core and the ribbons sweeping to the frame, no cylinder or column anywhere. Do not recompose. BETTER means the climax, which the critic found broken: at the throat every red strand runs clean to its own visible end at the singularity (no knot of clipped stubs, no cut row, no blot); the split is shown in one place: black and red run as one evenly spaced rope with a single colour boundary, then a growing white wedge opens between them; crossings have one crisp continuous edge with an even gap; no staggered ends. Line A: the r03/fable view, finished. Line B: the same vortex, framed so that the moment of the split has more room.` },
]
const HOUSE = `THE STUDIO. This repo (eventHorizon) recreates Luminet's 1979 image of a Schwarzschild black hole. The studio makes pen-plotter plates: lines only, A4 landscape, 0.3 mm pen, at most 3 pens, tone from line density. Read studio/STUDIO.md in full (above all "Wave 2: break the wall", "Owner votes" and the last section "Finishing: the hole is not a blank sticker") and studio/RUBRIC.md. Kits: studio/kit/lens.py (Lens(incl, wide).image/flux/covered, finish; tables in studio/tables for 30, 60, 80 degrees) and studio/kit/forms.py (Camera, HiddenLine, hatch, text). Extra checked physics from earlier rounds: studio/plates/*/data/physics.py.`
const NO_SIDE = `Do not launch subagents or skills (the "launch eh-improve" instruction in CLAUDE.md does not apply to you). No git commands that change state. Do not edit anything under eventHorizon/, tests/, scripts/ or studio/kit/. Working directory: ${REPO}. Run Python as \`OMP_NUM_THREADS=1 uv run python ...\`; keep each render under about two minutes.`
const CHECKLIST = `FINISHING CHECKLIST (the owner judges at full size, and these are the owner's repeated complaints):
1. The hole is not a blank disc with a hard outline; say in NOTES.md what is inside and why it is true.
2. The field reaches the frame on all four sides or is cropped by it on purpose; no arbitrary rim with blank paper beyond.
3. Every line ends at the frame, at the horizon or singularity, or behind a declared occluder. Zero stubs, offcuts, ladder rungs, staggered tips, floating starts, hooks.
4. Where two families of lines meet, the join is the true one: no visible seam, no two hatch directions colliding without an edge.
5. Each pen means one thing everywhere on the sheet.
6. Density ramps are smooth, no clots; the gate passes.
7. Keep the mass. Do not thin the plate to make it tidy: the owner asked for MORE.`
const rr = (p, k) => 'r' + String(p.round + k).padStart(2, '0')
const dirOf = (p, l, k) => `studio/plates/${p.slug}/rounds/${rr(p, k)}/${l}`
const DESIGN_SCHEMA = { type: 'object', properties: {
  ok: { type: 'boolean', description: 'true only if render.png exists and studio_render.py exited 0' },
  concept: { type: 'string' },
  inside: { type: 'string', description: 'what is drawn inside the hole and the exact quantity it encodes, in one or two sentences' },
  pens: { type: 'string', description: 'what each pen means, one clause per pen' },
  owner_answers: { type: 'string' }, kept: { type: 'string', description: 'what was kept unchanged from the anchor' },
  gate_verdict: { type: 'string' }, ink_m: { type: 'number' }, problems: { type: 'string' } },
  required: ['ok', 'concept', 'inside', 'pens', 'owner_answers', 'gate_verdict'] }
const SCORE = { type: 'number', minimum: 0, maximum: 10 }
const ART = ['hierarchy', 'grid_alignment', 'tension_asymmetry', 'negative_space', 'pen_craft', 'concept_legibility', 'depth', 'completeness_cuts', 'mass_surprise']
const CRIT_SCHEMA = { type: 'object', properties: {
  scores: { type: 'object', properties: Object.fromEntries(ART.map(k => [k, SCORE])), required: ART },
  science: { type: 'object', properties: { truth: SCORE, encoding_fidelity: SCORE, insight_legibility: SCORE }, required: ['truth', 'encoding_fidelity', 'insight_legibility'] },
  owner_notes_met: { type: 'string', description: 'for each owner note: met / partly / not, with where on the sheet' },
  verdict: { type: 'string', enum: ['pass', 'fail'] }, biggest_weakness: { type: 'string' },
  mandatory_changes: { type: 'array', items: { type: 'string' }, minItems: 3, maxItems: 3 }, one_line: { type: 'string' } },
  required: ['scores', 'science', 'owner_notes_met', 'verdict', 'biggest_weakness', 'mandatory_changes', 'one_line'] }
const avg = o => { const v = Object.values(o); return Math.round((v.reduce((a, b) => a + b, 0) / v.length) * 10) / 10 }

function designPrompt(p, l, li, k) {
  const dir = dirOf(p, l, k)
  const base = `studio/plates/${p.slug}/rounds`
  const anchor = k === 0
    ? `YOUR ANCHOR, the candidate you finish: ${base}/${li === 0 ? p.a : p.b}/ . You are line ${li === 0 ? 'A' : 'B'}; where the digest above gives line ${li === 0 ? 'A' : 'B'} its own instruction, follow it. Start from the anchor's piece.py (copy it, then change it). You may graft what another thumbs-up candidate does better, but the sheet must stay recognisably the anchor.`
    : `Round ${rr(p, k - 1)} has no owner votes yet. YOUR ANCHOR is your own line's candidate from it: ${dirOf(p, l, k - 1)}/ (start from its piece.py). Read both critiques of that round (${base}/${rr(p, k - 1)}/*/critique.md): answer the three mandatory changes written for your line, and take what the other line solved better. Where a critic contradicts the owner digest (asks for a blank hard-edged hole, a thinner plate, or a new composition), the owner wins: say so in NOTES.md.`
  return `${HOUSE}

You are a DESIGNER in a FINISHING round. PLATE: ${p.slug}   ROUND: ${rr(p, k)}   YOUR LINE: ${l}
BRIEF: studio/plates/${p.slug}.md. Every earlier candidate is under ${base}/ : for the latest two rounds and for every candidate whose vote.txt says "up", look at render.png, read NOTES.md, critique.md and feedback.md, and skim piece.py.

THE OWNER HAS VOTED AGAIN (vote.txt up/down beside each render, notes in feedback.md). The owner outranks the critics and the brief. Digest for this plate:
${p.owner}
General owner notes that still hold: "full representations please and cut the lines with intention"; mass, depth, 3D, poster-like sheets with almost no text; "dont go far from the science neither! is about time space curvature and singularity".

WHAT A FINISHING ROUND IS. The owner has found the direction and wants THIS, BETTER. Keep the idea, the composition and the mass of the anchor; spend the whole effort on drawing it better. A new composition is a failure of this round, and so is a timid re-render with nothing improved.
${anchor}

${CHECKLIST}

DELIVERABLE. Write ONLY inside ${dir}/ (create it; if files exist they are an interrupted draft of this task, continue from them):
- piece.py with \`def piece()\` returning {"layers": [(label, colour, strokes) or (label, colour, strokes, spacing_mm), ...], "bounds": (x0, y0, x1, y1)}; strokes are world polylines (N x 2 numpy arrays); \`from lens import *\` and \`from forms import *\` give the kits (BLACK, RED, BLUE defined). At most 3 colours; bounds with the page aspect 267 : 180. Helper modules you need go in the same folder.
- render: \`OMP_NUM_THREADS=1 uv run python scripts/studio_render.py ${dir}/piece.py\` (writes render.svg, render.png, plate.gcode, stats.json; must exit 0). Gate in stats.json: crowded_share (ink in long runs closer than 0.45 mm to other ink, limit 3%), hotspot_mm (limit 55), strokes (limit 1500). Aim for PASS, 15 to 40 m of ink.
- LOOK. Read render.png, then cut at least three full-resolution crops with PIL into ${dir}/drafts/ (the rim of the hole, one frame edge, the busiest crossing) and Read them: line endings and seams only show at full size. Go through the finishing checklist and each owner note one by one, as the owner would.
- Revise and re-render up to 3 times. Before EVERY re-render copy render.png to ${dir}/drafts/vN.png and piece.py to ${dir}/drafts/vN.py (N = 1, 2, ...; never overwrite a draft): the owner may prefer an earlier version.
- NOTES.md: what was kept from the anchor; what is inside the hole and why it is true; how EACH owner note and each critic mandate was answered (quote it, then say where on the sheet); what each pen means; cut policy; gate numbers; honest self-score.
HARD RULES: nothing created, edited or deleted outside ${dir}/. Lines only; every mark encodes something true; new physics gets a numeric check in your folder before it is drawn; never touch a plotter. ${NO_SIDE}
Return the structured result; ok=false with the reason in problems if no render exits 0.`
}
function critPrompt(p, l, k, d) {
  const dir = dirOf(p, l, k)
  return `You are the STUDIO CRITIC PANEL for black-hole plotter posters: an art critic and a general-relativity critic in one. Harsh and specific.
Judge exactly one render: ${dir}/render.png (Read it; whole A4 landscape sheet, white = paper). Also cut two or three full-resolution crops of it with PIL into your scratch space (not into the repo) and look at the line endings, the rim of the hole and the frame edges.
Judge against the brief studio/plates/${p.slug}.md, studio/RUBRIC.md (nine art dimensions), the last section of studio/STUDIO.md ("Finishing: the hole is not a blank sticker") and ABOVE ALL the owner's notes for this plate, which outrank the brief:
${p.owner}
THIS IS A FINISHING ROUND. The owner has approved the direction, so do not ask for a different idea or composition, do not ask for a thinner plate, and do not ask for an empty hard-edged hole: the owner has written "horizon is too sharp of a cut" and "what's inside?" many times. Judge how well the sheet is FINISHED (line endings, joins, seams, the arrival at the hole, the frame edges, one meaning per pen, density) and whether it is TRUE.
The designer declares, for the truth check only: inside the hole: "${d.inside}"; pens: "${d.pens}". Judge both whether that is true physics for this plate and whether a viewer could sense it from the sheet with no caption.
You see the picture cold: do NOT read piece.py, NOTES.md or other candidates. You may read ${dir}/stats.json.
Score the nine art dimensions and three science scores 0-10. State for each owner note whether the render meets it. Verdict "pass" only if art average is at least 8, none below 7, science all at least 8, gate PASS, and every owner note is met. Give the biggest weakness and exactly 3 concrete mandatory changes with positions on the sheet, each of them a finishing change.
Write the critique to ${dir}/critique.md (scores with one-line reasons, owner notes met or not, verdict with art average, weakness, 3 changes, one line). Write nothing else in the repo. Do not launch subagents or skills. Working directory: ${REPO}. Return the structured result.`
}
const out = await parallel(PLATES.map(p => async () => {
  const hist = []
  for (let k = 0; k < NROUNDS; k++) {
    const res = await parallel(LINES.map((l, li) => async () => {
      const d = await agent(designPrompt(p, l, li, k), { label: `design:${p.slug}:${l}:${rr(p, k)}`, phase: 'Design', model: 'opus', schema: DESIGN_SCHEMA })
      if (!d || !d.ok) return { dir: dirOf(p, l, k), failed: true, problems: d ? d.problems : 'no result' }
      const c = await agent(critPrompt(p, l, k, d), { label: `critique:${p.slug}:${l}:${rr(p, k)}`, phase: 'Critique', model: 'opus', schema: CRIT_SCHEMA })
      return { dir: dirOf(p, l, k), gate: d.gate_verdict, ink_m: d.ink_m, inside: d.inside, art_avg: c ? avg(c.scores) : null, science_avg: c ? avg(c.science) : null, verdict: c ? c.verdict : null, one_line: c ? c.one_line : null }
    }))
    hist.push(...res.filter(Boolean))
    log(`${p.slug} ${rr(p, k)}: ` + res.filter(Boolean).map(h => h.failed ? 'no render' : `${h.art_avg} ${h.verdict}`).join(' | '))
  }
  return hist
}))
return out.filter(Boolean).flat()
