export const meta = {
  name: 'event-horizon-three-deep',
  description: 'Bauhaus Fall and Shift reworked, One Lap rethought from two new ideas; design, critique, finish; Opus agents',
  phases: [{ title: 'Design' }, { title: 'Critique' }, { title: 'Finish' }],
}
const REPO = '/Users/engenious/Desktop/event-horizon'
const P = [
 [
  "bauhaus-fall",
  9,
  10,
  "On all three r09 sheets: \"still we need to improve (a lot) the three of them particularly the second one\". On r07: \"could have the line that is really thick and crosses the full page\". On r08, a 6 mm bar: \"the original has a more elegant fitted line\". r05: \"this is going in an incredible direction! but missing something\". r04: \"great! but some are too trimmed\". r07 is ticked for the final catalogue.",
  "Keep the idea and the composition that made r05 and r07 liked: one body falling along one diagonal, ball, egg, needle, its three flashes, the hole low right. Look at r04, r05, r07, r08 and r09 side by side. r09 is only r07 with r05's three strokes put back, and it still reads as separate parts laid on each other. Raise it a lot. (1) The line is the spine of the poster: fitted, elegant, with presence across the page; let it have its own drawn shape, for example strands that swell, close in and are stretched by the tide as they near the hole, passing into and out of the bodies as if bodies and path were one bundle of matter. Not a flat bar, not three timid parallels; never stacked ink. (2) The hole is a dead even grey disc: give it depth with rings whose spacing scales and that answer the fall. (3) Light fronts that stop against another flash or run ragged at the horizon should merge tangentially. (4) Check proportion, tension and white space as a Bauhaus master would; the pale egg and the loose title included."
 ],
 [
  "bauhaus-shift",
  9,
  10,
  "On all three r09 sheets: \"still we need to improve (a lot) the three of them particularly the second one\". On r06, with a picture of the foot of the hole: \"should also have the bottom part (even if it is like under the disk)\". On r08: \"not just one circle but the full accretion disk under, that has a really nice shape (see function)\". r05: \"gooood but some are too trimmed\". r06 is ticked for the final catalogue.",
  "The owner wants the ghost image of the whole disk under the hole, with its true shape from the lens function (Lens.image(1, ...)). Look at r06, r08 and r09. r09 has it, but as a plain red bowl stuck on: red loops and black blade butt against its edge, red on red, its horns crowd at the rim, the foot of the hole is a separate hatch. Raise it a lot: make hole, ghost and direct disk one continuous body in which the ghost's beautiful shape is the discovery of the poster. You may change the inclination (tables exist for 30, 60 and 80 degrees; at 80 the ghost is a generous round bulb and the direct disk arches over the hole; compare both on paper before you choose) and re-derive the loops for it. Loops should flow round or merge into the ghost tangentially, not be sawn off. Keep the poster's identity: blue petal left, red petal right, black unshifted blades, the great circle with its body, the two-colour wave fan; drop or redraw any of these that no longer earns its place. Watch for an eye or a face appearing."
 ]
]
const LAP = ["On all three r09 sheets: \"still we need to improve (a lot) the three of them particularly the second one\". On r08, 40 even lines: \"more lines but thoughtfully, that is just bullshit... if not we will just remove it, if you cannot do something better\". On r07: \"one lap is missing lines... why there are so many but not more?\" r03: \"this is also better, but needs review and a bit fewer parallel lines\". r09, eight pleats: not enough.", "Everything so far is the same diagram: a quarter-fan of lines boxed between a baseline and an arc, dotted circles, small discs. The diagram is the problem. Rethink the poster; keep only its truth (bodies released together at 6M, 9.5M, 15M and 24M from one line; when the innermost has closed one lap the others have done 1/2, 1/4 and 1/8; clocks near the hole run slow, sqrt(1 - 3/r)) and the ink, teal and rust palette if it serves. It must be beautiful and surprising before it is read. Every line needs a reason and a place in the rhythm; no even filling, no dotted rings, no box. The title ONE LAP may stay, small. YOUR IDEA, to be made your own: "]
const IDEAS = [
 "THE WINDING. The start line is a line of matter that the orbits wind up for ever: angular speed r^-1.5. Draw one continuous field over most of the sheet, the winding itself, whose strands sweep in from far away nearly straight, bend, and coil ever tighter round the hole until they merge into its rim. One lap is shown by what the field does, for example one swollen strand carrying the front, with rust where time is lost. Strands enter and leave tangentially and vary in weight; the sheet has one great gesture and one quiet space.",
 "THE FOUR ARCS. A bold constructed poster of very few forms: four monumental arcs round one hole, their lengths exactly 1, 1/2, 1/4 and 1/8 of a lap, each a rope of fine strands with its own swelling, tension and tapered ending, which at the start line are one single sheaf and peel away from each other like tracks or petals. Large scale, strong asymmetry, generous white; the time lost by the clocks is a second colour threaded inside each rope, thickest near the hole. Think of a classic mid-century poster, not of a chart."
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

const lapP = n => ['arcs-orbits', 9, 10 + n, LAP[0], LAP[1] + IDEAS[n]]
const lapCrit = `${crit(lapP(0))}
There are TWO candidates of this poster to judge, made from different ideas: ${dirOf('arcs-orbits', 10)}/ (the winding) and ${dirOf('arcs-orbits', 11)}/ (the four arcs). Judge both as above, write a critique.md in each folder, and choose the one with the stronger future as a framed print. Be hard: the owner will remove the poster if it is not much better than r09. Start one_line with "r10:" or "r11:", the one you choose; scores and fixes are for the chosen one, and a fix may borrow from the other.`
async function lap() {
  const d = await parallel([0, 1].map(n => () => agent(design(lapP(n)), { label: `design:one-lap-${n ? 'arcs' : 'winding'}`, phase: 'Design', model: 'opus', schema: D })))
  if (!d.some(x => x && x.ok)) return { slug: 'arcs-orbits', failed: true, d }
  const c = await agent(lapCrit, { label: 'critique:one-lap', phase: 'Critique', model: 'opus', schema: C })
  if (!c) return { slug: 'arcs-orbits', failed: true, d }
  const n = /^\W*r11/i.test(c.one_line) ? 1 : 0
  const p = lapP(n)
  const f = await agent(finish([p[0], 9, 11, p[3], p[4]], c).replaceAll(`Start from ${dirOf('arcs-orbits', 11)}/`, `Start from ${dirOf('arcs-orbits', 10 + n)}/`).replace('THE CRITIC ON ROUND 11', `THE CRITIC, who compared r10 and r11 and chose r${10 + n}`), { label: 'finish:one-lap', phase: 'Finish', model: 'opus', schema: D })
  return { slug: 'arcs-orbits', chosen: 10 + n, d, critic: c, final: f }
}
const [two, one] = await parallel([() => pipeline(P,
  p => agent(design(p), { label: `design:${p[0]}`, phase: 'Design', model: 'opus', schema: D }),
  (d, p) => d && d.ok ? agent(crit(p), { label: `critique:${p[0]}`, phase: 'Critique', model: 'opus', schema: C }).then(c => ({ d, c })) : null,
  (x, p) => x && x.c ? agent(finish(p, x.c), { label: `finish:${p[0]}`, phase: 'Finish', model: 'opus', schema: D }).then(f => ({ slug: p[0], first_round: p[2], first: x.d, critic: x.c, final: f })) : { slug: p[0], failed: true }), lap])
return { two, one }
