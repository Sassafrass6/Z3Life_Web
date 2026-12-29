// Rule tiers for the three-family paper, in the order of claude_writup/draft.tex (spec: TRI_TIERS.md).
// Load after ladder.js.  No rule code is added: a tier is a switch set of the ladder engine, run on Conway's
// Life ('life') or on the full lattice ('lv').  The file adds the paper's layout: the stage table (TIERS, Table 1
// of the draft), the Results sections with their settings and examples (SECTIONS), and the starts they use.
//
// Settings (all sections use the same object):
//   base      'life' (empty cells, births, Conway occupancy) | 'lv' (full lattice, every cell holds a state)
//   tier      id of a row of TIERS; it must exist on the base
//   dice      false: deterministic, an attack lands only if the attacker outweighs its victim
//             true: attacks, cannibalism and ties are rolled (the dice section)
//   clock     'coin' | 'period'; alpha = 1 makes both synchronous
//   alpha     probability (coin) or rate (period) at which a cell is updated
//   w         weights [w_Y, w_B, w_R], sum 1
//   start     'random' | 'pair' | 'biased' | 'r110' (not in the engine yet)
//   drop, keep, empty   pair start: the family taken out (0 Y, 1 B, 2 R); the share of its cells left in;
//                       true = its cells become empty (Life only), false = they are split between the other two
//   bias, share         biased start: a family and the share of the live cells given to it
//   knockout  true: no conversions and no reverts, whatever the tier (the runs' --no-cross)

(function () {
'use strict';
const { Ladder, STAGES, LV_STAGES, makeRng } = typeof module !== 'undefined' ? require('./ladder.js') : window.LadderLib;

const BASE = { base: 'life', tier: '1dL', dice: false, clock: 'coin', alpha: 1, w: [1 / 3, 1 / 3, 1 / 3], start: 'random', density: 0.4,
               drop: null, keep: 0, empty: false, bias: null, share: 0.6, knockout: false };
const BASES = { life: 'Life', lv: 'Full lattice' };
const FAMILY = ['Y', 'B', 'R'];

// The core rule, and the four stages ladder.js does not have yet.  Each array is [Y, B, R].
const CORE = { parent: [1, 1, 1], pincer: [0, 0, 0], liquid: [0, 0, 0], cannibal: [0, 0, 0], takeover: 0, no_conv: 0, no_revert: 0 };
const NEW_STAGES = {
  L1cL: Object.assign({}, CORE, { liquid: [1, 1, 1] }),
  L1dL: Object.assign({}, CORE, { liquid: [1, 1, 1], cannibal: [1, 1, 1] }),
  S1cL: Object.assign({}, CORE, { liquid: [1, 1, 1] }),
  S1dL: Object.assign({}, CORE, { liquid: [1, 1, 1], cannibal: [1, 1, 1] }),
};

// The rows of Table 1.  life, lv = the stage's name on each substrate (null = it does not exist there);
// from = the tier it extends; adds = what it adds to that tier; group: 'below' the core, 'core', 'rule'
// (covariant extensions of the core), 'variant' (switches given to one family).
const TIERS = [
  { id: '0', life: 'L0', lv: 'S0', group: 'below', from: null, covariant: true,
    adds: 'Attacks only. The victim becomes the attacker\'s original, so no product exists.' },
  { id: '1a', life: 'L1a', lv: 'S1a', group: 'below', from: '0', covariant: true,
    adds: 'An attacked cell becomes the attacker\'s product. Products survive or end, and neither convert nor revert.' },
  { id: '1b', life: 'L1b', lv: 'S1b', group: 'below', from: '1a', covariant: true,
    adds: 'One of the two product interactions: conversions on Life (L1b), reverts on the full lattice (S1b).' },
  { id: '1c', life: 'L1c', lv: 'S1c', group: 'core', from: '1b', covariant: true,
    adds: 'Conversions and reverts together: the core rule.' },
  { id: '1d', life: 'L1d', lv: 'S1d', group: 'rule', from: '1c', covariant: true,
    adds: 'Cannibalism for every family whose weight is above 1/3.' },
  { id: '1cL', life: 'L1cL', lv: 'S1cL', group: 'rule', from: '1c', covariant: true,
    adds: 'The liquid band for every family whose weight is above 1/3.' },
  { id: '1dL', life: 'L1dL', lv: 'S1dL', group: 'rule', from: '1c', covariant: true, rule: true,
    adds: 'Cannibalism and the liquid band for every family whose weight is above 1/3. This is the rule of the paper.' },
  { id: '2a', life: 'L2a', lv: 'S2a', group: 'variant', from: '1c', covariant: false,
    adds: 'The pincer of R on Y: Y is attacked when two R sit on opposite sides of it.' },
  { id: '2b', life: 'L2b', lv: 'S2b', group: 'variant', from: '1c', covariant: false,
    adds: 'Cannibalism for B only.' },
  { id: '2c', life: 'L2c', lv: 'S2c', group: 'variant', from: '1c', covariant: false,
    adds: 'The liquid band for P only.' },
  { id: '2d', life: 'L2d', lv: null, group: 'variant', from: '1c', covariant: false,
    adds: 'G does not vote in births.' },
  { id: '2', life: 'L2', lv: 'S2', group: 'variant', from: '1c', covariant: false,
    adds: 'The family-specific variant: every switch of 2a to 2d that exists on the substrate.' },
];

// Words for the transitions, as the paper uses them (for tooltips and the switch table).
const TERMS = {
  attack: 'An original with at least three originals of its predator family among its eight neighbours becomes that family\'s product.',
  survival: 'A product survives a step with one to four neighbours of its own family and fewer than two of its prey family.',
  conversion: 'A surviving product turns neighbouring originals of its predator family into copies of itself.',
  revert: 'A surviving product returns neighbouring products of its prey family to their originals.',
  cannibalism: 'An original beside a surviving product of its own family becomes that product. Without dice: wherever the family\'s weight is above 1/3. With dice: with probability (w − 1/3)/(2/3) above that weight.',
  liquid: 'A product survives on two or three own-family neighbours instead of one to four, where its family\'s weight is above 1/3.',
  pincer: 'Y is attacked when two R originals sit on opposite sides of it, instead of when three of its neighbours are R originals.',
  dice: 'With dice an attack lands with probability w_attacker / max w, and ties are broken at random. Without dice it lands only if the attacker outweighs its victim, and a tie means no change.',
};

// The Results sections of the draft, in order.  set = the section's settings on top of BASE; tiers = the rows
// offered; controls = what the reader may change.  examples: settings that show a result of the paper at a size
// and length a browser can run.  status: 'shown' = run in this engine by tri_tiers_test.js and the want-list
// passed; 'runs' = known from the GPU and CPU runs only; 'open' = no result to state yet, or the engine lacks
// the start.  want = what the test checks on each board (see tri_tiers_test.js); exact = checked by the exact tests instead.
const SECTIONS = [
  { id: 'rule', title: 'One colour rule on two substrates', bases: ['life', 'lv'],
    tiers: ['1c', '1d', '1cL', '1dL', '2'], controls: ['base', 'tier', 'weights', 'alpha', 'rotate'],
    set: { w: [0.2, 0.5, 0.3] },
    examples: [
      { name: 'Equal weights: no attack lands', set: { w: [1 / 3, 1 / 3, 1 / 3], alpha: 0.7 }, L: 128, steps: 500, status: 'shown',
        want: { products: 0 },
        expect: 'No product is ever made. Without dice an attack needs a heavier attacker, so at equal weights the board is Life in three colours.' },
      { name: 'Unequal weights: two attacks of three', set: { w: [0.2, 0.5, 0.3], alpha: 0.7 }, L: 128, steps: 500, status: 'shown',
        want: { never: [6], ever: [4, 5] },
        expect: 'B attacks R and R attacks Y, so P and O appear. Y cannot attack B, so G never does. The cycle is not closed.' },
      { name: 'The same on the full lattice', set: { base: 'lv', w: [0.2, 0.5, 0.3], alpha: 0.7 }, L: 128, steps: 500, status: 'shown',
        want: { never: [6], ever: [4, 5] },
        expect: 'The same two attacks on a board with no empty cells: P and O appear, G never does.' },
      { name: 'Rotate everything', set: { w: [0.47, 0.31, 0.22], alpha: 0.7 }, L: 128, steps: 300, status: 'shown', exact: true,
        expect: 'Renaming Y → B → R → Y and G → P → O → G on the board, and moving the weights with it, renames the whole run. Checked exactly for tiers 0 to 1dL on both substrates; tiers 2a to 2 fail it.' }] },

  { id: 'computation', title: 'The full-lattice rule emulates Rule 110', bases: ['lv'],
    tiers: ['1dL', '1cL', '2'], controls: ['tier', 'alpha'],
    set: { base: 'lv', w: [0.5, 0.4, 0.1], alpha: 1 },
    examples: [
      { name: 'A random start makes a sea with swimmers', set: { base: 'lv', w: [0.5, 0.4, 0.1], alpha: 1 }, L: 128, steps: 4000, status: 'shown',
        want: { major: 0, share: [0.96, 1], activityBelow: 0.03 },
        expect: 'The board relaxes to a yellow sea, above 0.98 of the cells, that holds moving swimmers; each swimmer changes 20 cells per step. The paper\'s runs measure this under the variant S2 (64 of 64 runs); for the rule it is work order T19, Part D. Tier 2 gives the same picture here.' },
      { name: 'With skipped updates there is no sea', set: { base: 'lv', w: [0.5, 0.4, 0.1], alpha: 0.9 }, L: 128, steps: 4000, status: 'shown',
        want: { major: 0, share: [0.64, 0.74], lost: [2], activity: [0.17, 0.22] },
        expect: 'At α = 0.9 Y holds 0.64 of the cells (0.69 with its product G), B and P the rest, and a fifth of the cells change at every step. The runs give the same numbers under S2 and find no swimmer.' },
      { name: 'The Rule 110 register', set: { base: 'lv', w: [0.5, 0.4, 0.1], alpha: 1, start: 'r110' }, L: 512, steps: 2000, status: 'open',
        expect: 'Needs the scene builder and the twisted boundary, which the engine does not have (see TRI_TIERS.md). In the runs every cell of the register is right for 20 generations.' }] },

  { id: 'asynchrony', title: 'The substrate decides which variable updates rewrite', bases: ['life', 'lv'],
    tiers: ['1dL', '2'], controls: ['base', 'tier', 'alpha', 'weights', 'start'],
    set: { w: [0.2, 0.5, 0.3], alpha: 0.7 },
    examples: [
      { name: 'α = 1: sparse ash', set: { w: [0.2, 0.5, 0.3], alpha: 1 }, L: 256, steps: 6000, status: 'shown',
        want: { lost: [0], major: 1, liveBelow: 0.06, activityBelow: 0.03 },
        expect: 'Three per cent of the cells stay live, as still lifes and oscillators. B and R both remain, about four to one, because nothing moves them any more.' },
      { name: 'α = 0.9: one family', set: { w: [0.2, 0.5, 0.3], alpha: 0.9 }, L: 256, steps: 6000, status: 'shown',
        want: { lost: [0, 2], major: 1, liveBelow: 0.12, activity: [0.02, 0.06] },
        expect: 'The same weights with one update in ten skipped. R is gone within a few thousand steps and B holds a thin, moving board alone.' },
      { name: 'α = 0.7: the labyrinth', set: { w: [0.2, 0.5, 0.3], alpha: 0.7 }, L: 256, steps: 6000, status: 'shown',
        want: { lost: [0], major: 1, share: [0.68, 0.82], live: [0.40, 0.45], activity: [0.16, 0.21] },
        expect: 'Y is gone within the first steps. B and R then share a dense board of winding walls that never stops moving: 0.42 of the cells live, B at about three quarters of them (0.74 to 0.75 in the runs), and 0.18 of the cells changing at every step.' },
      { name: 'A labyrinth led by the prey of the heaviest', set: { w: [0.1, 0.6, 0.3], alpha: 0.7 }, L: 256, steps: 8000, status: 'shown',
        want: { lost: [0], major: 2, share: [0.85, 0.94], activity: [0.07, 0.11] },
        expect: 'B is the heaviest, yet R holds 0.90 of the live cells. The share overshoots and rings down over the first few thousand steps. On a board this small a single frame scatters by about 0.04, so read the composition as a mean over time.' },
      { name: 'A start biased to the minority returns', set: { w: [0.2, 0.5, 0.3], alpha: 0.7, start: 'biased', bias: 2, share: 0.6 }, L: 256, steps: 12000, status: 'shown',
        want: { lost: [0], major: 1, share: [0.69, 0.80] },
        expect: 'Started with 60% R, B first rises above 0.9 of the live cells. The board then comes back, over about 8,000 steps, to the composition of the random start, B at about three quarters. In the runs 30 of 30 starts with 60% of one family return.' },
      { name: 'Slow coarsening at α = 0.9', set: { w: [0.4, 0.2, 0.4], alpha: 0.9 }, L: 256, steps: 10000, status: 'runs',
        expect: 'One of the few weight points that keep two families at α = 0.9. In the runs Y and R are both there at step 10,000, with R at 0.13 and 0.31 on two boards, and such boards are still losing families at step 40,000.' },
      { name: 'The full lattice at the labyrinth\'s weights', set: { base: 'lv', w: [0.2, 0.5, 0.3], alpha: 0.7 }, L: 256, steps: 3000, status: 'shown',
        want: { lost: [0], major: 2, activity: [0.06, 0.09] },
        expect: 'B and R share the board here too, with 0.07 to 0.08 of the cells changing per step. In the runs half of those changes move a cell to another family, against 0.2 to 0.5% on Life; the page does not count that yet.' }] },

  { id: 'competition', title: 'Pair contests name the winner until products convert', bases: ['life', 'lv'],
    tiers: ['0', '1a', '1b', '1dL', '2'], controls: ['tier', 'weights', 'alpha', 'start', 'knockout'],
    set: { clock: 'period', w: [0.7, 0.3, 0], alpha: 0.9 },
    examples: [
      { name: 'Pair board: Y against B', set: { clock: 'period', w: [0.7, 0.3, 0], alpha: 0.9, start: 'pair', drop: 2 }, L: 256, steps: 5000, status: 'shown',
        want: { major: 0, share: [0.95, 1] },
        expect: 'With R taken out of the start, Y eliminates B.' },
      { name: 'The same contest with R present', set: { clock: 'period', w: [0.7, 0.3, 0], alpha: 0.9 }, L: 256, steps: 5000, status: 'shown',
        want: { major: 1, share: [0.95, 1], lost: [2] },
        expect: 'B eliminates Y, although R itself dies out. B makes P out of R, and P converts Y.' },
      { name: 'R present, conversions and reverts off', set: { clock: 'period', w: [0.7, 0.3, 0], alpha: 0.9, knockout: true }, L: 256, steps: 5000, status: 'shown',
        want: { major: 0, share: [0.95, 1] },
        expect: 'Y wins again (0.99 in the runs): the reversal went through the conversions.' },
      { name: 'R present, inert products', set: { tier: '1a', clock: 'period', w: [0.7, 0.3, 0], alpha: 0.9 }, L: 256, steps: 5000, status: 'shown',
        want: { major: 0, share: [0.95, 1] },
        expect: 'Below the conversion stage the pair board names the winner: Y.' },
      { name: 'R present, conversions on', set: { tier: '1b', clock: 'period', w: [0.7, 0.3, 0], alpha: 0.9 }, L: 256, steps: 5000, status: 'shown',
        want: { major: 1, share: [0.95, 1] },
        expect: 'The failure of the pair board enters here: B wins.' },
      { name: 'How little R is enough', set: { clock: 'period', w: [0.7, 0.3, 0], alpha: 0.9, start: 'pair', drop: 2, keep: 0.05 }, L: 256, steps: 5000, status: 'shown',
        want: { major: 1, share: [0.95, 1] },
        expect: 'With 5% of the R cells left in the start, B already wins on the two boards run here. The paper has no measurement of this threshold yet: work order T24 (shares of 2%, 5% and 10%) has not run.' }] },

  { id: 'dice', title: 'Dice close the cycle', bases: ['life', 'lv'],
    tiers: ['1dL'], controls: ['base', 'weights', 'alpha'],
    set: { dice: true, w: [1 / 3, 1 / 3, 1 / 3], alpha: 1 },
    examples: [
      { name: 'Full lattice: three families at a steady composition', set: { base: 'lv', dice: true, w: [0.5, 0.3, 0.2], alpha: 0.7 }, L: 256, steps: 3000, status: 'shown',
        want: { families: 3, major: 2, minor: 1 },
        expect: 'All three families stay, at about 0.27, 0.15 and 0.59. A family\'s share goes with the weight of the family it attacks, so R, which attacks the heaviest, is the largest, and B, which attacks the lightest, the smallest.' },
      { name: 'Full lattice, same weights, no dice', set: { base: 'lv', dice: false, w: [0.5, 0.3, 0.2], alpha: 0.7 }, L: 256, steps: 3000, status: 'shown',
        want: { familiesAtMost: 2 },
        expect: 'Without dice no run keeps three families (0 of 792 in the runs).' },
      { name: 'Life: dice take the heaviest family out', set: { dice: true, w: [0.2, 0.5, 0.3], alpha: 0.7 }, L: 256, steps: 6000, status: 'shown',
        want: { lost: [1] },
        expect: 'At the labyrinth\'s weights the two lighter families share a dense board that slows down, and B, the heaviest, is lost. The labyrinth is a no-dice result.' },
      { name: 'Life: a three-family cycle', set: { dice: true, w: [0.3, 0.3, 0.4], alpha: 0.9 }, L: 512, steps: 40000, status: 'runs',
        expect: 'Next to the centre at α = 0.9 the lead passes from a family to its predator about every 11,000 steps, on a sparse board. Six boards, about one turn each.' }] },
];

const tier = id => TIERS.find(t => t.id === id);
const section = id => SECTIONS.find(s => s.id === id);
const stageName = (base, id) => { const t = tier(id); return t ? t[base] : null; };
// the switch set of a tier on a substrate: ladder.js's own preset where it has one
function switches(base, id) {
  const name = stageName(base, id);
  if (!name) return null;
  return JSON.parse(JSON.stringify((base === 'lv' ? LV_STAGES : STAGES)[name] || NEW_STAGES[name]));
}
const settings = (id, over) => Object.assign({}, BASE, section(id).set, over);
const exampleSettings = ex => Object.assign({}, BASE, ex.set);

// reasons a settings object cannot run, as readable sentences (empty = fine)
function problems(s) {
  const p = [];
  if (!BASES[s.base]) p.push('unknown substrate ' + s.base);
  else if (!tier(s.tier)) p.push('unknown tier ' + s.tier);
  else if (!stageName(s.base, s.tier)) p.push(`tier ${s.tier} (${tier(s.tier).life || tier(s.tier).lv}) does not exist on the ${BASES[s.base].toLowerCase()}`);
  if (!Array.isArray(s.w) || s.w.length !== 3 || s.w.some(v => !(v >= 0)) || Math.abs(s.w[0] + s.w[1] + s.w[2] - 1) > 1e-9) p.push('the weights must be three numbers of at least 0 that sum to 1');
  if (!(s.alpha > 0 && s.alpha <= 1)) p.push('α must be above 0 and at most 1');
  if (!['coin', 'period'].includes(s.clock)) p.push('the clock is coin or period');
  if (s.start === 'r110') p.push('the Rule 110 start is not in the engine yet');
  else if (s.start === 'pair') {
    if (![0, 1, 2].includes(s.drop)) p.push('a pair start needs the family to take out (drop: 0, 1 or 2)');
    if (!(s.keep >= 0 && s.keep <= 1)) p.push('keep is a share between 0 and 1');
    if (s.empty && s.base === 'lv') p.push('the full lattice has no empty cells, so the dropped cells must be split between the other two families');
  } else if (s.start === 'biased') {
    if (![0, 1, 2].includes(s.bias)) p.push('a biased start needs a family (bias: 0, 1 or 2)');
    if (!(s.share >= 0 && s.share <= 1)) p.push('share is between 0 and 1');
  } else if (s.start !== 'random') p.push('unknown start ' + s.start);
  return p;
}

// The start board, or null for the engine's own random start.  Pair and biased starts recolour the engine's
// random start for this seed, so a pair board and its three-family board have the same live cells.
// These boards are not those of the Rust simulators, which draw their random numbers differently.
function startBoard(s, L, seed) {
  if (s.start === 'random') return null;
  const g = new Ladder({ L, seed, base: s.base, density: s.density }).g.slice();
  const rng = makeRng((seed ^ 0x51ed270b) >>> 0);
  if (s.start === 'pair') {
    const d = s.drop + 1, a = (s.drop + 1) % 3 + 1, b = (s.drop + 2) % 3 + 1;
    for (let i = 0; i < g.length; i++) if (g[i] === d) {
      const keep = rng() < s.keep, coin = rng() < 0.5;   // both drawn for every dropped cell, so keep only thins the same split
      if (!keep) g[i] = s.empty ? 0 : coin ? a : b;
    }
  } else {
    const d = s.bias + 1, a = (s.bias + 1) % 3 + 1, b = (s.bias + 2) % 3 + 1;
    for (let i = 0; i < g.length; i++) if (g[i]) { const u = rng(); g[i] = u < s.share ? d : u < s.share + (1 - s.share) / 2 ? a : b; }
  }
  return g;
}

// an engine for a settings object; o: L, seed
function make(s, o = {}) {
  const bad = problems(s);
  if (bad.length) throw new Error(bad.join('; '));
  const L = o.L || 128, seed = o.seed == null ? 1 : o.seed, sw = switches(s.base, s.tier);
  if (s.knockout) { sw.no_conv = 1; sw.no_revert = 1; }
  const opt = { L, seed, base: s.base, sw, w: s.w.slice(), dice: !!s.dice, clock: s.clock, alpha: s.alpha, density: s.density };
  const board = startBoard(s, L, seed);
  if (board) opt.board = board;
  return new Ladder(opt);
}

// family shares among the non-empty cells [Y, B, R], the non-empty share of the board, and the product share of the non-empty cells
function families(sim) {
  const c = sim.counts(), live = sim.N - c[0], f = [c[1] + c[6], c[2] + c[5], c[3] + c[4]];
  return { share: f.map(v => live ? v / live : 0), live: live / sim.N, product: live ? (c[4] + c[5] + c[6]) / live : 0 };
}
// the rotation Y -> B -> R -> Y, G -> P -> O -> G, of a board and of a weight triple
const ROT = [0, 2, 3, 1, 6, 4, 5];
const rotateBoard = g => Uint8Array.from(g, v => ROT[v]);
const rotateWeights = w => [w[2], w[0], w[1]];

const lib = { TIERS, SECTIONS, TERMS, BASE, BASES, FAMILY, NEW_STAGES, tier, section, stageName, switches, settings, exampleSettings, problems, startBoard, make, families, rotateBoard, rotateWeights };
if (typeof module !== 'undefined') module.exports = lib;
if (typeof window !== 'undefined') window.TriTiersLib = lib;
})();
