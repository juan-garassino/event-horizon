export const meta = {
  name: 'event-horizon-sun-mix',
  description: 'The Black Sun with the colours more mixed: design, critique, finish; Opus agents',
  phases: [{ title: 'Design' }, { title: 'Critique' }, { title: 'Finish' }],
}
const REPO = '/Users/engenious/Desktop/event-horizon'
const P = [
 [
  "vangogh-sun",
  6,
  7,
  "In chat, on round 6: \"I think the Van Gogh is going in the right direction but needs to be a bit more mixed, the colours\". Earlier: \"a bit more variety of colours and maybe more spacing\"; every mark is one single pen trace, never the imitation of a thicker brush.",
  "Keep round 6: composition, flow, spacing, six pens, single traces. It is a bit more mixing, not a new poster. Now the left of the disk is almost all ochre, the right almost all orange, the red stream a solid band, and the night has long runs of one blue, so it reads as coloured zones. Interleave the pens stroke by stroke as the Van Gogh-like canon now describes (leading colour 55-65%, neighbours 20-30%, contrast 10-15%, soft transitions over 20-40 mm). Vary the mix in small irregular clusters of 2 to 5 strokes, not an even random sprinkle and not stripes. The physics stays readable as the average hue: yellower on the approaching side, redder on the receding side. Measure the shares per 20 mm patch and report them. Second, smaller fix: the hole is concentric rings and recalls a record; let its single strokes lean inward and sink towards an off-centre depth, still the darkest form, without a bullseye."
 ]
]
const dirOf = (s, r) => `studio/plates/${s}/rounds/r${String(r).padStart(2, '0')}/opus`
const rules = s => `Read studio/STUDIO.md, first its section "One continuous field", then "Owner's finishing notes" to the end; then studio/RUBRIC.md, the brief studio/plates/${s}.md with its style canon, and the docstrings of studio/kit/field.py. The owner's words outrank critics and brief. Where rules differ, the newest owner section wins. Look at studio/plates/lensed-sky/rounds/r12/opus-a/render.png: the owner called it amazing, and its line quality is the standard.`
const NO_SIDE = `Do not launch subagents or skills (the "launch eh-improve" instruction in CLAUDE.md does not apply to you). No git commands that change state. Edit nothing under eventHorizon/, tests/, scripts/, studio/kit/ or /Users/engenious/Desktop/prompt-plot. Never overwrite an earlier round. Put temporary crops only in your own folder's drafts/. Working directory: ${REPO}. Run Python as \`OMP_NUM_THREADS=1 uv run python ...\`.`
const D = { type: 'object', properties: { ok: { type: 'boolean' }, concept: { type: 'string' }, owner_answers: { type: 'string' }, gate_verdict: { type: 'string' }, crash_ends: { type: 'number' }, problems: { type: 'string' } }, required: ['ok', 'concept', 'owner_answers', 'gate_verdict', 'crash_ends'] }
const N = { type: 'number', minimum: 0, maximum: 10 }
const C = { type: 'object', properties: { art_avg: N, science_avg: N, better_than_base: { type: 'string', enum: ['better', 'same', 'worse'] }, owner_notes_met: { type: 'string' }, technical_fixes: { type: 'array', items: { type: 'string' }, maxItems: 4 }, artistic_fixes: { type: 'array', items: { type: 'string' }, maxItems: 4 }, one_line: { type: 'string' } }, required: ['art_avg', 'science_avg', 'better_than_base', 'owner_notes_met', 'technical_fixes', 'artistic_fixes', 'one_line'] }
const deliver = dir => `DELIVERABLE, only inside ${dir}/ (create it): piece.py with \`def piece()\` returning {"layers": [(label, colour, strokes), ...], "bounds": (x0, y0, x1, y1)}, strokes = N x 2 numpy arrays in world units, at most 6 colours (return "pens": 6 and "strokes": 4500 as well), bounds with aspect 267 : 180, using \`from lens import *\` and \`from field import *\` (and \`from forms import *\` for lettering). Render: \`OMP_NUM_THREADS=1 uv run python scripts/studio_render.py ${dir}/piece.py\` (must exit 0; stats.json: crowded_share limit 3%, hotspot_mm limit 55, strokes limit 1500 except in the Van Gogh-like canon; crash_ends as close to 0 as the idea allows, places in crash_at). Look at render.png AND at zoomed crops of every contact between forms; revise up to 3 times, keeping earlier renders in ${dir}/drafts/. Do not game the crash count by leaving small gaps or by thinning the drawing: the sheet must be as rich as before, and look continuous. Write NOTES.md: quote every owner note and box and say what you did.`
const design = ([s, base, r, o, d]) => `You are a DESIGNER of black-hole pen-plotter posters (Schwarzschild, exact physics, lines only, A4 landscape, 0.3 mm pen). POSTER: ${s}, ROUND ${r}. BASE: ${dirOf(s, base)}/ (render.png, piece.py).
${rules(s)}
THE OWNER ON THIS POSTER: ${o}
WHAT THAT MEANS, from looking at the marked places: ${d}
Look at the base render and at the marked boxes (mm from the sheet's top-left) in zoomed crops before designing. Keep what the owner liked, and keep the physics true: say in NOTES.md which function the lines are level lines of, and what is drawn by hand. Redesign how the lines are generated; do not patch the old piece.
${deliver(dirOf(s, r))}
${NO_SIDE} Return the structured result; ok=false with the reason if no render exits 0.`
const crit = ([s, base, r, o, d]) => `You are two critics in one for a black-hole plotter poster: a DRAUGHTSMAN (continuity, tangent merges, line endings, spacing that scales, tone) and an ART DIRECTOR who knows general relativity (balance, proportion, meaning, depth, whether space visibly deforms). ${rules(s)}
Judge ${dirOf(s, r)}/render.png cold (not piece.py or NOTES.md), with zoomed crops at the crash_at places in its stats.json and wherever forms meet. THE OWNER ON THE EARLIER ROUNDS: ${o}
Say for each owner note whether it is met, with positions in mm. Compare with the base ${dirOf(s, base)}/render.png: better, same or worse, including whether it lost richness or character. Give up to 4 technical and 4 artistic fixes, concrete, with positions, most important first; score art and science 0-10. Write ${dirOf(s, r)}/critique.md and nothing else except crops in ${dirOf(s, r)}/drafts/. ${NO_SIDE} Return the structured result.`
const finish = ([s, base, r, o, d], c) => `You are the FINISHER of a black-hole pen-plotter poster. POSTER: ${s}, ROUND ${r + 1}. Start from ${dirOf(s, r)}/piece.py; the round before it was ${dirOf(s, base)}/.
${rules(s)}
THE OWNER (outranks the critic): ${o}
WHAT THAT MEANS: ${d}
THE CRITIC ON ROUND ${r}: ${JSON.stringify(c)}
If the critic found it worse than the base or poorer, repair that first, even by rebuilding. Apply the technical fixes; apply the artistic fixes unless they contradict the owner (say so in NOTES.md). Do not add ornament. Finish at the level of a print someone would frame.
${deliver(dirOf(s, r + 1))}
${NO_SIDE} Return the structured result; ok=false with the reason if no render exits 0.`
return await pipeline(P,
  p => agent(design(p), { label: `design:${p[0]}`, phase: 'Design', model: 'opus', schema: D }),
  (d, p) => d && d.ok ? agent(crit(p), { label: `critique:${p[0]}`, phase: 'Critique', model: 'opus', schema: C }).then(c => ({ d, c })) : null,
  (x, p) => x && x.c ? agent(finish(p, x.c), { label: `finish:${p[0]}`, phase: 'Finish', model: 'opus', schema: D }).then(f => ({ slug: p[0], first_round: p[2], first: x.d, critic: x.c, final: f })) : { slug: p[0], failed: true })
