export const meta = {
  name: 'event-horizon-three-back',
  description: 'Woodblock, Cubist and Pop reworked from the versions the owner preferred: design, critique, finish; Opus agents',
  phases: [{ title: 'Design' }, { title: 'Critique' }, { title: 'Finish' }],
}
const REPO = '/Users/engenious/Desktop/event-horizon'
const P = [
 [
  "woodblock-wave",
  4,
  5,
  "r04, thumbs down: \"those look like claws... I do not like that part\". r03, thumbs down: \"the claws\". r01: thumbs up.",
  "The only named fault, twice, is the claws. Keep the r04 idea and flow (the sea lines drawn up and over the still hole by bent light, bold swelling contour, blue bands, red second image, open paper) and solve the crest without any hook, finger, talon or tooth. For example the crest rolls over as one full smooth lip that thins and closes into the tube, its lines gathering tangentially to a single soft tip; spray, if any, is a few true infalling drops along exact paths. Do not merely shorten or round the claws. Also avoid the eye look: hole off the centre of the tube, no even ring of paper round it. Check cold: does any part resemble a hand or a claw?"
 ],
 [
  "cubist-hole",
  2,
  5,
  "r01: thumbs up. r02, thumbs up: \"I like how it deforms the space but we need to rethink it a bit\". r03 and r04: thumbs down.",
  "r03 and r04 turned the poster into one ruled field and lost what the owner liked: interlocking planes with bold contours, clear tones, two views of the hole (nearly edge-on and nearly face-on), white and coloured planes passing through each other. Go back to r02 as the base and keep its composition and character. Rethink only how it is made and organised: fewer, larger, clearer planes (about 5 to 7) with one dominant; each plane edge is a true curve bent by the hole, so the planes themselves bow and warp more, the nearer the more; tone inside each plane is closed graded lines (field.soft_fill) or lines that turn along the edges and flow, never lines stopping on the frame; where a plane passes over another its outline is the shared contour. Less scaffolding, no thin leftover slivers. Avoid an accidental face."
 ],
 [
  "pop-holes",
  8,
  10,
  "Ranking by the owner, best first (made before r08 existed): r05, r07, r06, r03, r04. r08: thumbs up. r09: thumbs down, no note. Earlier: \"the cut! instead of tangency merges\"; the hole \"is too offset, parallel, and not with some kind of scaling but stable\".",
  "r09 went pale and lost Pop punch: thin red, light dots. Combine the two the owner prefers: look closely at r05, their favourite (studio/plates/pop-holes/rounds/r05/opus/render.png: open bold red bands that swell, dots gathered round the hole as a designed shape with white paper around, not a rectangle of dots), and r08 (clean closed lines, no trims, a hole that scales). Pop needs flat strong masses: black rims bold, the hole clearly the darkest form, the red loud, fewer and larger dots with solid tone and bold size steps. Keep zero crashing lines. Build density evenly up to the gate's limits instead of thinning everything."
 ]
]
const dirOf = (s, r) => `studio/plates/${s}/rounds/r${String(r).padStart(2, '0')}/opus`
const rules = s => `Read studio/STUDIO.md, first its section "One continuous field", then "Owner's finishing notes" to the end; then studio/RUBRIC.md, the brief studio/plates/${s}.md with its style canon, and the docstrings of studio/kit/field.py. The owner's words outrank critics and brief. Where rules differ, the newest owner section wins. Look at studio/plates/lensed-sky/rounds/r12/opus-a/render.png: the owner called it amazing, and its line quality is the standard.`
const NO_SIDE = `Do not launch subagents or skills (the "launch eh-improve" instruction in CLAUDE.md does not apply to you). No git commands that change state. Edit nothing under eventHorizon/, tests/, scripts/, studio/kit/ or /Users/engenious/Desktop/prompt-plot. Never overwrite an earlier round. Put temporary crops only in your own folder's drafts/. Working directory: ${REPO}. Run Python as \`OMP_NUM_THREADS=1 uv run python ...\`.`
const D = { type: 'object', properties: { ok: { type: 'boolean' }, concept: { type: 'string' }, owner_answers: { type: 'string' }, gate_verdict: { type: 'string' }, crash_ends: { type: 'number' }, problems: { type: 'string' } }, required: ['ok', 'concept', 'owner_answers', 'gate_verdict', 'crash_ends'] }
const N = { type: 'number', minimum: 0, maximum: 10 }
const C = { type: 'object', properties: { art_avg: N, science_avg: N, better_than_base: { type: 'string', enum: ['better', 'same', 'worse'] }, owner_notes_met: { type: 'string' }, technical_fixes: { type: 'array', items: { type: 'string' }, maxItems: 4 }, artistic_fixes: { type: 'array', items: { type: 'string' }, maxItems: 4 }, one_line: { type: 'string' } }, required: ['art_avg', 'science_avg', 'better_than_base', 'owner_notes_met', 'technical_fixes', 'artistic_fixes', 'one_line'] }
const deliver = dir => `DELIVERABLE, only inside ${dir}/ (create it): piece.py with \`def piece()\` returning {"layers": [(label, colour, strokes), ...], "bounds": (x0, y0, x1, y1)}, strokes = N x 2 numpy arrays in world units, at most 3 colours, bounds with aspect 267 : 180, using \`from lens import *\` and \`from field import *\` (and \`from forms import *\` for lettering). Render: \`OMP_NUM_THREADS=1 uv run python scripts/studio_render.py ${dir}/piece.py\` (must exit 0; stats.json: crowded_share limit 3%, hotspot_mm limit 55, strokes limit 1500 except in the Van Gogh-like canon; crash_ends as close to 0 as the idea allows, places in crash_at). Look at render.png AND at zoomed crops of every contact between forms; revise up to 3 times, keeping earlier renders in ${dir}/drafts/. Do not game the crash count by leaving small gaps or by thinning the drawing: the sheet must be as rich as before, and look continuous. Write NOTES.md: quote every owner note and box and say what you did.`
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
