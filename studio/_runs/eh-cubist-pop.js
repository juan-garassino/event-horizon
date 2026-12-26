export const meta = {
  name: 'event-horizon-cubist-pop',
  description: 'Cubist with red, and Pop restored from round 5: design, critique, finish; Opus agents',
  phases: [{ title: 'Design' }, { title: 'Critique' }, { title: 'Finish' }],
}
const REPO = '/Users/engenious/Desktop/event-horizon'
const P = [
 [
  "cubist-hole",
  6,
  7,
  "r06, thumbs up: \"I really like how this is turning into some kind of lines and surrealism. We probably also need the red\". r05: thumbs up, and first in the ranking, r06 second. r02: \"I like how it deforms the space\".",
  "Keep the r06 composition: see-through planes, two views of the hole, the blue plane bowing over it, lines that run on under other contours. Look at r05 too, ranked first, and keep what it does better (clean closed joints). Two moves. (1) Add RED as a fourth pen, with weight and a true meaning, for example the redshifted receding gas or the ghost image of the disk: one strong red form plus one small echo, placed for balance, not a sprinkle. (2) Push the surreal side a little: planes that melt, droop or stretch near the hole as space does, lines leaving one plane and becoming part of another; no figures, no clocks, no known picture restaged. Fix the lines that crash in the plane corners by letting fans merge tangentially. Return \"pens\": 4 so the gate allows it."
 ],
 [
  "pop-holes",
  5,
  12,
  "Ranking, best first: r05, r10, r11, r09, r08. Votes: r05 up, r10 up, r11 down, r09 down. r05 has been first in both rankings. Earlier: \"the cut! instead of tangency merges\"; \"too offset, parallel, not with some kind of scaling but stable\".",
  "Six rounds after r05 have not beaten it. Do a restoration, not a redesign: keep r05 as it is in composition, silhouette, band rhythm, white space, sizes and dot arrangement, so that at arm's length it is the same poster. Change only the drawing faults the owner named elsewhere: line ends that crash become tangent merges or closed loops, the hole gets rings whose spacing scales, bands breathe instead of repeating an offset. Look at r10 (second) for how it closed the bands. If a repair changes the look, leave it out and say so. Lay the two renders over each other to check."
 ]
]
const dirOf = (s, r) => `studio/plates/${s}/rounds/r${String(r).padStart(2, '0')}/opus`
const rules = s => `Read studio/STUDIO.md, first its section "One continuous field", then "Owner's finishing notes" to the end; then studio/RUBRIC.md, the brief studio/plates/${s}.md with its style canon, and the docstrings of studio/kit/field.py. The owner's words outrank critics and brief. Where rules differ, the newest owner section wins. Look at studio/plates/lensed-sky/rounds/r12/opus-a/render.png: the owner called it amazing, and its line quality is the standard.`
const NO_SIDE = `Do not launch subagents or skills (the "launch eh-improve" instruction in CLAUDE.md does not apply to you). No git commands that change state. Edit nothing under eventHorizon/, tests/, scripts/, studio/kit/ or /Users/engenious/Desktop/prompt-plot. Never overwrite an earlier round. Put temporary crops only in your own folder's drafts/. Working directory: ${REPO}. Run Python as \`OMP_NUM_THREADS=1 uv run python ...\`.`
const D = { type: 'object', properties: { ok: { type: 'boolean' }, concept: { type: 'string' }, owner_answers: { type: 'string' }, gate_verdict: { type: 'string' }, crash_ends: { type: 'number' }, problems: { type: 'string' } }, required: ['ok', 'concept', 'owner_answers', 'gate_verdict', 'crash_ends'] }
const N = { type: 'number', minimum: 0, maximum: 10 }
const C = { type: 'object', properties: { art_avg: N, science_avg: N, better_than_base: { type: 'string', enum: ['better', 'same', 'worse'] }, owner_notes_met: { type: 'string' }, technical_fixes: { type: 'array', items: { type: 'string' }, maxItems: 4 }, artistic_fixes: { type: 'array', items: { type: 'string' }, maxItems: 4 }, one_line: { type: 'string' } }, required: ['art_avg', 'science_avg', 'better_than_base', 'owner_notes_met', 'technical_fixes', 'artistic_fixes', 'one_line'] }
const deliver = dir => `DELIVERABLE, only inside ${dir}/ (create it): piece.py with \`def piece()\` returning {"layers": [(label, colour, strokes), ...], "bounds": (x0, y0, x1, y1)}, strokes = N x 2 numpy arrays in world units, at most 3 colours (4 for cubist-hole), bounds with aspect 267 : 180, using \`from lens import *\` and \`from field import *\` (and \`from forms import *\` for lettering). Render: \`OMP_NUM_THREADS=1 uv run python scripts/studio_render.py ${dir}/piece.py\` (must exit 0; stats.json: crowded_share limit 3%, hotspot_mm limit 55, strokes limit 1500 except in the Van Gogh-like canon; crash_ends as close to 0 as the idea allows, places in crash_at). Look at render.png AND at zoomed crops of every contact between forms; revise up to 3 times, keeping earlier renders in ${dir}/drafts/. Do not game the crash count by leaving small gaps or by thinning the drawing: the sheet must be as rich as before, and look continuous. Write NOTES.md: quote every owner note and box and say what you did.`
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
