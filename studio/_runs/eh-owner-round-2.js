export const meta = {
  name: 'event-horizon-studio-owner-round-2',
  description: 'Two more rounds on seven plates, driven by the owner thumbs and notes; Opus designers and critics',
  phases: [{ title: 'Design', detail: 'two Opus designers per plate' }, { title: 'Critique', detail: 'cold critique of each render' }],
}
const REPO = '/Users/engenious/Desktop/event-horizon'
const LINES = ['opus-a', 'opus-b']
const NROUNDS = 2
const PLATES = [
  { slug: 'lensed-sky', round: 8, owner: `Thumbs UP on r07/opus-a and r07/opus-b; note on opus-b: "MORE". The direction is right (centred hole, heavy current to the frame, red and blue interior). Now MORE: more mass, more interior structure (true higher-order skies toward the photon ring, at their TRUE scale: critics marked r07/opus-b down for inflating them and r07/opus-a for drawing sky inside the shadow), more drama. Do not change the idea; intensify it.` },
  { slug: 'spiral', round: 8, owner: `Thumbs UP on both r07: opus-a "this direction but much better", opus-b "this is getting really somewhere". Keep: ONE continuous black line and ONE continuous red line, both always visible, bottom lobe present, nothing starting from nowhere. Now make it much better: the opus-b ribbon has the mass, the opus-a has the clarity; the red must not clot over the hole; endings and beginnings need care (enter at the frame, end by merging into the horizon).` },
  { slug: 'wound-spokes', round: 5, owner: `Thumbs DOWN on both r04 (opus-a with the target-like eye and hoop; opus-b the curled sheet with a red post). Thumbs UP stay on r03/fable ("getting in a really nice direction but we need more"), r03/opus ("is missing something but going in a good direction"), r02/fable ("okish. maybe blue?"). So r04 went the wrong way: go back to the r03 camera view of the wound whirl and give it more (mass, winding, a blue pen with true meaning) WITHOUT concentric target rings in the eye, without a hoop across the body, without turning it into a sheet sculpture.` },
  { slug: 'graph-paper', round: 8, owner: `Thumbs UP on r07/opus-a: "interesting direction but can get MUUUUUCH better. too many lines in the structure"; r07/opus-b: "yes and no". Keep the 3D lattice of space around the hole. Make it much better: FEWER lines in the structure (do not draw every bar as a thick box with all its edges: thin it, simplify bars to one or two lines, let depth come from hidden-line occlusion and spacing), a clearer read of space bending toward the hole, no blue scribble, and the lattice must hold right up to the horizon without going blank or fraying.` },
  { slug: 'isoredshift', round: 8, owner: `Thumbs UP on both r07 (first ups ever on this plate): opus-b "MOREEEE BUT IS REALLY GOOD"; opus-a "the lines sometimes are too sharp of a cut, but 45% there". Build on r07/opus-b: MORE of it (more levels, more mass, the full field top and bottom). Fix: no sharp cuts (lines must not end abruptly or at a visible seam; where direct and ghost image meet, the join must be the true one), and contours must not run into each other.` },
  { slug: 'last-thread', round: 4, owner: `All thumbs UP. Notes: r03/fable (stepped spiral ramp) "good direction"; r03/opus (striped disc pierced by a needle) "i think theres too much white, but is on the good side"; r02/opus (checkered curved sheet) "yes, but more, too much white"; r02/fable "too cylindric". So: keep these forms, but FILL THE SHEET: far less white, bigger, cropped by the frame, more mass and more of the form; avoid plain cylinders.` },
  { slug: 'watershed', round: 4, owner: `Thumbs DOWN on everything except r03/fable (red sphere inside a black shell): "this is better, but can get better". Build only on r03/fable; drop the flat three-mass sheets and the dome. Make it better: cleaner, more depth, more of the truth of the plate (the horizon as the surface where outgoing light stands still) readable at a glance.` },
]
const HOUSE = `THE STUDIO. This repo (eventHorizon) recreates Luminet's 1979 image of a Schwarzschild black hole. The studio makes pen-plotter plates: lines only, A4 landscape, 0.3 mm pen, at most 3 pens, tone from line density. Read studio/STUDIO.md in full (including "Wave 2: break the wall" and "Owner votes") and studio/RUBRIC.md. Kits: studio/kit/lens.py (Lens(incl, wide).image/flux/covered, finish; tables in studio/tables for 30, 60, 80 degrees) and studio/kit/forms.py (Camera, HiddenLine, hatch, text). Extra checked physics from earlier rounds: studio/plates/*/data/physics.py.`
const NO_SIDE = `Do not launch subagents or skills (the "launch eh-improve" instruction in CLAUDE.md does not apply to you). No git commands that change state. Do not edit anything under eventHorizon/, tests/, scripts/ or studio/kit/. Working directory: ${REPO}. Run Python as \`OMP_NUM_THREADS=1 uv run python ...\`; the machine is heavily loaded, keep each render under about two minutes.`
const rr = (p, k) => 'r' + String(p.round + k).padStart(2, '0')
const dirOf = (p, l, k) => `studio/plates/${p.slug}/rounds/${rr(p, k)}/${l}`
const DESIGN_SCHEMA = { type: 'object', properties: { ok: { type: 'boolean' }, concept: { type: 'string' }, new_idea: { type: 'string' }, owner_answers: { type: 'string' }, gate_verdict: { type: 'string' }, ink_m: { type: 'number' }, problems: { type: 'string' } }, required: ['ok', 'concept', 'new_idea', 'owner_answers', 'gate_verdict'] }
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
  return `${HOUSE}

You are a DESIGNER. PLATE: ${p.slug}   ROUND: ${rr(p, k)}   YOUR LINE: ${l}
BRIEF: studio/plates/${p.slug}.md. Every earlier candidate is under studio/plates/${p.slug}/rounds/ : for the latest two rounds and for every candidate with a vote.txt of "up", look at render.png, read NOTES.md, critique.md, feedback.md, and skim piece.py (reuse working code).

THE OWNER HAS NOW VOTED ON EVERYTHING (vote.txt up/down beside each render, notes in feedback.md). The owner outranks critics and the brief. Digest for this plate:
${p.owner}
General owner notes: "i think we are not breaking the wall of creativity"; "full representations please and cut the lines with intention" (a line ends only at the page frame, at the horizon, or where it closes; nothing starts or stops in mid-air); wants mass, depth, 3D, poster-like sheets with almost no text, but "dont go far from the science neither! is about time space curvature and singularity".
${k > 0 ? 'The previous round (' + rr(p, k - 1) + ') has no owner votes yet: read its two critiques (critique.md), answer their mandatory changes where they agree with the owner notes, and go further than both of its candidates. ' : ''}${li === 0 ? 'You are line A: build directly on the best thumbs-up candidate and answer every owner note literally.' : 'You are line B: answer every owner note too, but through a clearly different composition or viewpoint from the thumbs-up candidates (the other designer builds directly on them).'}

DELIVERABLE. Write ONLY inside ${dir}/ (create it; if files exist they are an interrupted draft of this task, continue):
- piece.py with \`def piece()\` returning {"layers": [(label, colour, strokes) or (label, colour, strokes, spacing_mm), ...], "bounds": (x0, y0, x1, y1)}; strokes are world polylines (N x 2 numpy arrays); \`from lens import *\` and \`from forms import *\` give the kits (BLACK, RED, BLUE defined). At most 3 colours; bounds with the page aspect 267 : 180.
- render: \`OMP_NUM_THREADS=1 uv run python scripts/studio_render.py ${dir}/piece.py\` (writes render.svg, render.png, plate.gcode, stats.json; must exit 0). Gate in stats.json: crowded_share (ink in long runs closer than 0.45 mm to other ink, limit 3%), hotspot_mm (limit 55), strokes (limit 1500). Aim for PASS, 15 to 40 m of ink.
- LOOK at render.png (Read it) and check it against each owner note one by one, as the owner would. Revise and re-render up to 3 times, first copying each earlier render.png to ${dir}/drafts/v1.png, v2.png, ...
- NOTES.md: concept; how EACH owner note was answered (quote it, then say where on the sheet); cut policy; gate numbers; honest self-score.
HARD RULES: nothing outside ${dir}/. Lines only; every mark encodes something true; never touch a plotter. ${NO_SIDE}
Return the structured result; ok=false with the reason in problems if no render exits 0.`
}
function critPrompt(p, l, k) {
  const dir = dirOf(p, l, k)
  return `You are the STUDIO CRITIC PANEL for black-hole plotter posters: an art critic and a general-relativity critic in one. Harsh and specific.
Judge exactly one render: ${dir}/render.png (Read it; whole A4 landscape sheet, white = paper). Judge against the brief studio/plates/${p.slug}.md, studio/RUBRIC.md (nine art dimensions), and ABOVE ALL the owner's notes for this plate, which outrank the brief:
${p.owner}
You see the picture cold: do NOT read piece.py, NOTES.md or other candidates. You may read ${dir}/stats.json.
Score the nine art dimensions and three science scores 0-10. State for each owner note whether the render meets it. Verdict "pass" only if art average is at least 8, none below 7, science all at least 8, gate PASS, and every owner note is met. Give the biggest weakness and exactly 3 concrete mandatory changes with positions on the sheet.
Write the critique to ${dir}/critique.md (scores with one-line reasons, owner notes met or not, verdict with art average, weakness, 3 changes, one line). Write nothing else. Do not launch subagents or skills. Working directory: ${REPO}. Return the structured result.`
}
const out = await parallel(PLATES.map(p => async () => {
  const hist = []
  for (let k = 0; k < NROUNDS; k++) {
    const res = await parallel(LINES.map((l, li) => async () => {
      const d = await agent(designPrompt(p, l, li, k), { label: `design:${p.slug}:${l}:${rr(p, k)}`, phase: 'Design', model: 'opus', schema: DESIGN_SCHEMA })
      if (!d || !d.ok) return { dir: dirOf(p, l, k), failed: true, problems: d ? d.problems : 'no result' }
      const c = await agent(critPrompt(p, l, k), { label: `critique:${p.slug}:${l}:${rr(p, k)}`, phase: 'Critique', model: 'opus', schema: CRIT_SCHEMA })
      return { dir: dirOf(p, l, k), gate: d.gate_verdict, ink_m: d.ink_m, art_avg: c ? avg(c.scores) : null, science_avg: c ? avg(c.science) : null, one_line: c ? c.one_line : null }
    }))
    hist.push(...res.filter(Boolean))
  }
  return hist
}))
return out.filter(Boolean).flat()
