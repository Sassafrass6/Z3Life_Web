// The Z3 Life page's layout: the three rulesets, the words for the transitions, and the sections and examples
// carried over from tri_tiers.js (the Results sections of the draft of 24 December).  Load after z3.js.
// No rule code is here.
//
// Settings (one object for sections, examples and the page):
//   rule      'life'    Covariant Conway's Life: the rule with empty cells, births, Conway occupancy where no colour transition applies
//             'lv'      Covariant Lotka-Volterra: the rule on the full lattice (every cell holds a state)
//             'custom'  the rule with switches; reads base, sw and dice
//   base      custom only: 'life' | 'lv', the version the custom rule runs on
//   sw        custom only: the switches that differ from the rule's, e.g. { no_conv: 1, no_revert: 1 } (see RULE_SW in z3.js)
//   dice      any ruleset.  false: an attack lands only if the attacker outweighs its victim.  true: attacks,
//             self-conversion and ties are rolled (the two named rulesets then run as Custom with the rule's switches)
//   attack    any ruleset.  'weighted': the attack as dice has it above.  'all': every attack lands, whatever the
//             weights, with or without dice; nothing else changes (the two named rulesets then run as Custom too)
//   clock     'coin' | 'period'; alpha = 1 makes both synchronous
//   alpha     probability (coin) or rate (period) at which a cell is updated
//   w         weights [w_Y, w_B, w_R], sum 1
//   start     'random' | 'pair' | 'biased' | 'r110' (not in the engine)
//   drop, keep, empty   pair start: the family taken out (0 Y, 1 B, 2 R); the share of its cells left in;
//                       true = its cells become empty (Conway version only), false = they are split between the other two
//   bias, share         biased start: a family and the share of the live cells given to it

(function () {
'use strict';
const Z = typeof module !== 'undefined' ? require('./z3.js') : window.Z3Lib;
const { Z3Life, switchSet, startBoard } = Z;

const BASE = { rule: 'life', base: 'life', sw: null, dice: false, attack: 'weighted', clock: 'coin', alpha: 1, w: [1 / 3, 1 / 3, 1 / 3], start: 'random', density: 0.4,
               drop: null, keep: 0, empty: false, bias: null, share: 0.6 };
const RULES = { life: "Covariant Conway's Life", lv: 'Covariant Lotka–Volterra', custom: 'Custom' };
const VERSIONS = { life: 'Conway (empty cells)', lv: 'Lotka–Volterra (full lattice)' };
const FAMILY = ['Y', 'B', 'R'];
// the version a settings object runs on
const versionOf = s => s.rule === 'custom' ? (s.base === 'lv' ? 'lv' : 'life') : s.rule;

// Words for the transitions (tooltips and the switch table).
const TERMS = {
  attack: 'A primary with at least three primaries of its predator family among its eight neighbours becomes that family\'s product, if the predator\'s weight is the larger.',
  survival: 'A product survives a step with one to four neighbours of its own family and fewer than two of its prey family.',
  conversion: 'A surviving product turns neighbouring primaries of its predator family into copies of itself.',
  revert: 'A surviving product returns neighbouring products of its prey family to their primaries.',
  selfconv: 'Self-conversion: a primary beside a surviving product of its own family becomes that product, for a family whose weight is above 1/3. With dice: with probability (w − 1/3)/(2/3).',
  band: 'The narrow survival band: a product survives on two or three neighbours of its own family instead of one to four, for a family whose weight is above 1/3.',
  pincer: 'The family attacks when two of its primaries sit on opposite sides of the victim, instead of when three of the victim\'s eight neighbours are its primaries.',
  votes: 'A product counts as a parent of its family in a birth (Conway version only).',
  takeover: 'An attacked cell becomes the attacker\'s primary, so attacks make no product.',
  dice: 'With dice an attack lands with probability w_attacker / max w, self-conversion is rolled, and ties are broken at random. Without dice an attack lands only if the attacker outweighs its victim, and a tie means no change.',
  attacks: 'Weighted Attacks: without dice an attack lands only if the attacker outweighs its victim, so at most two of the three attacks land and the cycle Y → B → R → Y stays open; with dice it lands with probability w_attacker / max w. Attacks Always Land: every attack lands, whatever the weights, with or without dice, so the cycle is closed. Nothing else in the rule changes.',
};

// The sections, in the order of the draft.  set = the section's settings on top of BASE; bases = the versions it
// offers (Covariant Conway's Life if 'life', Covariant Lotka-Volterra if 'lv', and Custom on either); controls = what the reader may change:
//   'clock', 'alpha', 'start', 'weights', 'rotate', and for the Custom ruleset 'base', 'dice', 'switches', 'knockout'.
// examples: settings that show a result at a size and length a browser can run.  status: 'shown' = run in this
// engine by z3_test.js and the want-list passed; 'runs' = known from the GPU and CPU runs only; 'open' = no result
// to state yet, or the engine lacks the start.  want = what the test checks on each board; exact = checked by the
// exact tests instead.
const SECTIONS = [
  { id: 'rule', title: 'One colour rule on two substrates', bases: ['life', 'lv'],
    controls: ['weights', 'alpha', 'rotate', 'base', 'switches'],
    set: { w: [0.2, 0.5, 0.3] },
    examples: [
      { name: 'Equal weights: no attack lands', set: { w: [1 / 3, 1 / 3, 1 / 3], alpha: 0.7 }, L: 128, steps: 500, status: 'shown',
        want: { products: 0 },
        expect: 'No product is ever made. An attack needs a heavier attacker, so at equal weights the board is Conway\'s Life in three colours.' },
      { name: 'Unequal weights: two attacks of three', set: { w: [0.2, 0.5, 0.3], alpha: 0.7 }, L: 128, steps: 500, status: 'shown',
        want: { never: [6], ever: [4, 5] },
        expect: 'B attacks R and R attacks Y, so P and O appear. Y cannot attack B, so G never does. The cycle is not closed.' },
      { name: 'The same on the full lattice', set: { rule: 'lv', w: [0.2, 0.5, 0.3], alpha: 0.7 }, L: 128, steps: 500, status: 'shown',
        want: { never: [6], ever: [4, 5] },
        expect: 'The same two attacks on a board with no empty cells: P and O appear, G never does.' },
      { name: 'Rotate everything', set: { w: [0.47, 0.31, 0.22], alpha: 0.7 }, L: 128, steps: 300, status: 'shown', exact: true,
        expect: 'Renaming Y → B → R → Y and G → P → O → G on the board, and moving the weights with it, renames the whole run. Checked exactly for the rule in both versions; a Custom rule that gives a switch to one family fails it.' }] },

  { id: 'computation', title: 'The full-lattice rule emulates Rule 110', bases: ['lv'],
    controls: ['alpha', 'switches'],
    set: { rule: 'lv', w: [0.5, 0.4, 0.1], alpha: 1 },
    examples: [
      { name: 'A random start makes a sea with swimmers', set: { rule: 'lv', w: [0.5, 0.4, 0.1], alpha: 1 }, L: 128, steps: 4000, status: 'shown',
        want: { major: 0, share: [0.96, 1], activityBelow: 0.03 },
        expect: 'The board relaxes to a yellow sea, above 0.98 of the cells, that holds moving swimmers; each swimmer changes 20 cells per step. The paper\'s runs measure this under the variant S2 (64 of 64 runs); for the rule it is work order T19, Part D.' },
      { name: 'With skipped updates there is no sea', set: { rule: 'lv', w: [0.5, 0.4, 0.1], alpha: 0.9 }, L: 128, steps: 4000, status: 'shown',
        want: { major: 0, share: [0.64, 0.74], lost: [2], activity: [0.17, 0.22] },
        expect: 'At α = 0.9 Y holds 0.64 of the cells (0.69 with its product G), B and P the rest, and a fifth of the cells change at every step. The runs give the same numbers under S2 and find no swimmer.' },
      { name: 'The Rule 110 register', set: { rule: 'lv', w: [0.5, 0.4, 0.1], alpha: 1, start: 'r110' }, L: 512, steps: 2000, status: 'open',
        expect: 'Needs the scene builder and the twisted boundary, which this engine does not have. In the runs every cell of the register is right for 20 generations.' }] },

  { id: 'asynchrony', title: 'The substrate decides which variable updates rewrite', bases: ['life', 'lv'],
    controls: ['alpha', 'weights', 'start', 'base', 'switches'],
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
      { name: 'The full lattice at the labyrinth\'s weights', set: { rule: 'lv', w: [0.2, 0.5, 0.3], alpha: 0.7 }, L: 256, steps: 3000, status: 'shown',
        want: { lost: [0], major: 2, activity: [0.06, 0.09] },
        expect: 'B and R share the board here too, with 0.07 to 0.08 of the cells changing per step. In the runs half of those changes move a cell to another family, against 0.2 to 0.5% in Covariant Conway\'s Life; the page does not count that yet.' }] },

  { id: 'competition', title: 'Pair contests name the winner until products convert', bases: ['life'],
    controls: ['weights', 'alpha', 'start', 'knockout', 'switches'],
    set: { clock: 'period', w: [0.7, 0.3, 0], alpha: 0.9 },
    examples: [
      { name: 'Pair board: Y against B', set: { clock: 'period', w: [0.7, 0.3, 0], alpha: 0.9, start: 'pair', drop: 2 }, L: 256, steps: 5000, status: 'shown',
        want: { major: 0, share: [0.95, 1] },
        expect: 'With R taken out of the start, Y eliminates B.' },
      { name: 'The same contest with R present', set: { clock: 'period', w: [0.7, 0.3, 0], alpha: 0.9 }, L: 256, steps: 5000, status: 'shown',
        want: { major: 1, share: [0.95, 1], lost: [2] },
        expect: 'B eliminates Y, although R itself dies out. B makes P out of R, and P converts Y.' },
      { name: 'R present, conversions and reverts off', set: { rule: 'custom', sw: { no_conv: 1, no_revert: 1 }, clock: 'period', w: [0.7, 0.3, 0], alpha: 0.9 }, L: 256, steps: 5000, status: 'shown',
        want: { major: 0, share: [0.95, 1] },
        expect: 'Custom: the rule with the knockout. Y wins again (0.99 in the runs): the reversal went through the conversions.' },
      { name: 'R present, inert products', set: { rule: 'custom', sw: { band: [0, 0, 0], selfconv: [0, 0, 0], no_conv: 1, no_revert: 1 }, clock: 'period', w: [0.7, 0.3, 0], alpha: 0.9 }, L: 256, steps: 5000, status: 'shown',
        want: { major: 0, share: [0.95, 1] },
        expect: 'Custom: attacks make products, which survive or end and do nothing else (no conversions, reverts, self-conversion or narrow band). Below the conversion stage the pair board names the winner: Y.' },
      { name: 'R present, conversions on', set: { rule: 'custom', sw: { band: [0, 0, 0], selfconv: [0, 0, 0], no_revert: 1 }, clock: 'period', w: [0.7, 0.3, 0], alpha: 0.9 }, L: 256, steps: 5000, status: 'shown',
        want: { major: 1, share: [0.95, 1] },
        expect: 'Custom: the same with conversions switched on. The failure of the pair board enters here: B wins.' },
      { name: 'How little R is enough', set: { clock: 'period', w: [0.7, 0.3, 0], alpha: 0.9, start: 'pair', drop: 2, keep: 0.05 }, L: 256, steps: 5000, status: 'shown',
        want: { major: 1, share: [0.95, 1] },
        expect: 'With 5% of the R cells left in the start, B already wins on the two boards run here. The paper has no measurement of this threshold yet: work order T24 (shares of 2%, 5% and 10%) has not run.' }] },

  { id: 'dice', title: 'Dice close the cycle', bases: ['life', 'lv'],
    controls: ['base', 'dice', 'weights', 'alpha'],
    set: { rule: 'custom', dice: true, w: [1 / 3, 1 / 3, 1 / 3], alpha: 1 },
    examples: [
      { name: 'Full lattice: three families at a steady composition', set: { rule: 'custom', base: 'lv', dice: true, w: [0.5, 0.3, 0.2], alpha: 0.7 }, L: 256, steps: 3000, status: 'shown',
        want: { families: 3, major: 2, minor: 1 },
        expect: 'Custom: the rule with dice. All three families stay, at about 0.27, 0.15 and 0.59. A family\'s share goes with the weight of the family it attacks, so R, which attacks the heaviest, is the largest, and B, which attacks the lightest, the smallest.' },
      { name: 'Full lattice, same weights, no dice', set: { rule: 'lv', w: [0.5, 0.3, 0.2], alpha: 0.7 }, L: 256, steps: 3000, status: 'shown',
        want: { familiesAtMost: 2 },
        expect: 'Without dice no run keeps three families (0 of 792 in the runs).' },
      { name: 'Conway: dice take the heaviest family out', set: { rule: 'custom', base: 'life', dice: true, w: [0.2, 0.5, 0.3], alpha: 0.7 }, L: 256, steps: 6000, status: 'shown',
        want: { lost: [1] },
        expect: 'Custom: the rule with dice. At the labyrinth\'s weights the two lighter families share a dense board that slows down, and B, the heaviest, is lost. The labyrinth is a no-dice result.' },
      { name: 'Conway: a three-family cycle', set: { rule: 'custom', base: 'life', dice: true, w: [0.3, 0.3, 0.4], alpha: 0.9 }, L: 512, steps: 40000, status: 'runs',
        expect: 'Custom: the rule with dice. Next to the centre at α = 0.9 the lead passes from a family to its predator about every 11,000 steps, on a sparse board. Six boards, about one turn each.' }] },
];

const section = id => SECTIONS.find(s => s.id === id);
const settings = (id, over) => Object.assign({}, BASE, section(id).set, over);
const exampleSettings = ex => Object.assign({}, BASE, ex.set);
// the full switch object of a settings object (null for the two fixed rulesets)
const switchesOf = s => s.rule === 'custom' ? switchSet(s.sw) : s.dice || s.attack === 'all' ? switchSet(null) : null;

// reasons a settings object cannot run, as readable sentences (empty = fine)
function problems(s) {
  const p = [];
  if (!RULES[s.rule]) p.push('unknown ruleset ' + s.rule);
  else if (s.rule === 'custom' && !VERSIONS[s.base]) p.push('unknown version ' + s.base);
  if (!Array.isArray(s.w) || s.w.length !== 3 || s.w.some(v => !(v >= 0)) || Math.abs(s.w[0] + s.w[1] + s.w[2] - 1) > 1e-9) p.push('the weights must be three numbers of at least 0 that sum to 1');
  if (!(s.alpha > 0 && s.alpha <= 1)) p.push('α must be above 0 and at most 1');
  if (!['coin', 'period'].includes(s.clock)) p.push('the clock is coin or period');
  if (s.attack != null && !['weighted', 'all'].includes(s.attack)) p.push('attack is weighted or all');
  const lattice = versionOf(s) === 'lv';
  if (s.start === 'r110') p.push('the Rule 110 start is not in the engine yet');
  else if (s.start === 'pair') {
    if (![0, 1, 2].includes(s.drop)) p.push('a pair start needs the family to take out (drop: 0, 1 or 2)');
    if (!(s.keep >= 0 && s.keep <= 1)) p.push('keep is a share between 0 and 1');
    if (s.empty && lattice) p.push('the full lattice has no empty cells, so the dropped cells must be split between the other two families');
  } else if (s.start === 'biased') {
    if (![0, 1, 2].includes(s.bias)) p.push('a biased start needs a family (bias: 0, 1 or 2)');
    if (!(s.share >= 0 && s.share <= 1)) p.push('share is between 0 and 1');
  } else if (s.start !== 'random') p.push('unknown start ' + s.start);
  return p;
}

// an engine for a settings object; o: L, seed
function make(s, o = {}) {
  const bad = problems(s);
  if (bad.length) throw new Error(bad.join('; '));
  const L = o.L || 128, seed = o.seed == null ? 1 : o.seed, base = versionOf(s);
  const opt = { L, seed, base, w: s.w.slice(), clock: s.clock, alpha: s.alpha, density: s.density };
  if (s.rule === 'custom' || s.dice || s.attack === 'all') { opt.sw = switchesOf(s); opt.dice = !!s.dice; opt.attack = s.attack === 'all' ? 'all' : 'weighted'; }
  const board = startBoard(Object.assign({}, s, { base }), L, seed);
  if (board) opt.board = board;
  return new Z3Life(opt);
}

const lib = { BASE, RULES, VERSIONS, FAMILY, TERMS, SECTIONS, section, settings, exampleSettings, versionOf, switchesOf, problems, make };
if (typeof module !== 'undefined') module.exports = lib;
if (typeof window !== 'undefined') window.Z3Sections = lib;
})();
