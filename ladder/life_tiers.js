// Rule tiers for Conway's Life, in the order of the paper in writeup_conway/draft.tex (spec: LIFE_TIERS.md).
// Load after ladder.js.  One colour only: state 1 (Y) is a live cell, 0 is a dead one.
//
// LifeTiers extends the ladder engine.  It adds separate birth and death rates, the paper's clocks, one skip clock per
// kind of update, and crystal starts.  The lag bound K and the read rule q are the ladder's generational clock (its beta is q).
//
// Settings (all tiers use the same object):
//   aB, aD   probability that a pending birth / death is executed
//   timing   'random' | 'periodic' | 'fixed-rate' | 'pattern' | 'channel'
//   K, q     lag bound (Infinity = none) and probability of reading an ahead neighbour's current state (1 = always)
//   sigma    null, or the phase spread of the periodic clock in cycles, or 'uniform' (Sec. 4.1; needs q = 0)
//   m        pattern clock: exact number of adjacent skip pairs in the 200-step cycle, or null for unconstrained
//   rB, rD   channel clock: double-skip rate of the birth clock and of the death clock (1 = no memory)
//   start    'random' (density) | 'crystal' | 'vacancy' (crystal, one live cell missing) | 'extra' (one live cell added)

(function () {
'use strict';
const { Ladder, STAGES } = typeof module !== 'undefined' ? require('./ladder.js') : window.LadderLib;

const BASE = { aB: 1, aD: 1, timing: 'random', K: Infinity, q: 1, sigma: null, m: null, rB: 1, rD: 1, start: 'random', density: 0.4 };
const CYCLE = 200;   // steps in one cycle of the pattern clock

// Each tier: from = the tier it extends, set = its default settings, controls = what the reader may change,
// link = births and deaths share one rate.  examples: settings that show a result of the paper; L and steps are
// enough to see it in the browser; status 'shown' = checked in life_tiers_test.js, 'runs' = GPU runs only, 'open' = no result yet.
const TIERS = [
  { id: 'C0', name: 'Synchronous Life', section: '1', from: null, link: true, controls: [],
    adds: 'Conway\'s Life. Every pending birth and death happens at once.',
    set: {},
    examples: [
      { name: 'Ash with blinkers', set: {}, L: 128, steps: 6000, status: 'shown', expect: 'Settles into still lifes and blinkers. The blinkers never stop.' }] },

  { id: 'C1', name: 'One rate', section: '2.1, 3', from: 'C0', link: true, controls: ['alpha'],
    adds: 'Each pending update happens with probability α, for births and deaths alike. This is α-asynchronous Life.',
    set: { aB: 0.9, aD: 0.9 },
    examples: [
      { name: 'Active labyrinth', set: { aB: 0.5, aD: 0.5 }, L: 256, steps: 1000, status: 'shown', expect: 'Stays active: about 24% of cells have a pending update.' },
      { name: 'Just below the threshold', set: { aB: 0.9, aD: 0.9 }, L: 256, steps: 6000, status: 'shown', expect: 'Stays active, but only a few percent of cells are pending. The threshold is α ≈ 0.911.' },
      { name: 'Ash', set: { aB: 0.95, aD: 0.95 }, L: 128, steps: 6000, status: 'shown', expect: 'Freezes into still lifes. Even the blinkers die.' },
      { name: 'Active again near synchrony', set: { aB: 0.9995, aD: 0.9995 }, L: 512, steps: 6000, status: 'runs', expect: 'Stays active as a thin gas of oscillators. This needs a large board: 256 × 256 boards freeze after about 100,000 steps.' }] },

  { id: 'C2', name: 'Two rates', section: '2.1, 3', from: 'C1', link: false, controls: ['alphaB', 'alphaD'],
    adds: 'Births happen with probability α_B and deaths with α_D. One rate is the diagonal of this plane.',
    set: { aB: 0.9, aD: 0.9 },
    examples: [
      { name: 'Skip births only', set: { aB: 0.9, aD: 1 }, L: 128, steps: 3000, status: 'shown', expect: 'Freezes into ash. Skipped births remove activity.' },
      { name: 'Skip deaths only', set: { aB: 1, aD: 0.9 }, L: 256, steps: 1500, status: 'shown', expect: 'Stays active: about 25% of cells are pending. Skipped deaths supply activity.' },
      { name: 'Slow both: ash', set: { aB: 0.8, aD: 0.9 }, L: 128, steps: 3000, status: 'shown', expect: 'Freezes into ash.' },
      { name: 'Same births, slower deaths: active', set: { aB: 0.8, aD: 0.7 }, L: 256, steps: 1500, status: 'shown', expect: 'Stays active: about 30% of cells are pending.' }] },

  { id: 'C3a', name: 'Generation mismatch', section: '4.1, 4.2', from: 'C1', link: true, controls: ['alpha', 'K', 'q', 'sigma'],
    adds: 'Cells count their updates. K limits how far neighbours may drift apart, and q sets whether a cell reads a neighbour that is ahead in its current state (q = 1) or in its state at the reader\'s own generation (q = 0).',
    set: { aB: 0.95, aD: 0.95, K: 1, q: 0 },
    examples: [
      { name: 'No mismatch: Life in slow motion', set: { aB: 0.95, aD: 0.95, K: 1, q: 0 }, L: 128, steps: 6000, status: 'shown', expect: 'Every generation is the one synchronous Life would give, so the blinkers survive.' },
      { name: 'Free mismatch, same rate', set: { aB: 0.95, aD: 0.95 }, L: 128, steps: 6000, status: 'shown', expect: 'The standard model. Freezes, and the blinkers die.' },
      { name: 'Phases in step', set: { aB: 0.915, aD: 0.915, timing: 'periodic', q: 0, sigma: 0 }, L: 128, steps: 6000, status: 'shown', expect: 'All cells update together, so the blinkers survive.' },
      { name: 'Phases slightly spread', set: { aB: 0.915, aD: 0.915, timing: 'periodic', q: 0, sigma: 0.15 }, L: 128, steps: 6000, status: 'shown', expect: 'Neighbours differ by at most one generation, yet almost all activity goes out.' },
      { name: 'Lag bound K = 4', set: { aB: 0.93, aD: 0.93, K: 4 }, L: 128, steps: 6000, status: 'shown', expect: 'Stays active, though the standard model dies out at this α. Waiting cells lower the realized rate to about 0.86.' }] },

  { id: 'C3b', name: 'Timing of skips', section: '4.3', from: 'C1', link: true, controls: ['alpha', 'timing', 'm'],
    adds: 'The mean rate stays at α, but the clock decides how often a cell skips two steps in a row (the double-skip rate r). The random clock has r = 1.',
    set: { aB: 0.91, aD: 0.91, timing: 'periodic' },
    examples: [
      { name: 'Random clock, r = 1', set: { aB: 0.91, aD: 0.91 }, L: 512, steps: 8000, status: 'shown', expect: 'Close to the threshold. Activity is low and keeps falling.' },
      { name: 'Periodic clock, r = 0', set: { aB: 0.91, aD: 0.91, timing: 'periodic' }, L: 512, steps: 8000, status: 'shown', expect: 'Clearly more activity than with the random clock at the same rate. In the paper\'s longer runs it is about three times as much.' },
      { name: 'Fixed pattern, no double skips', set: { aB: 0.91, aD: 0.91, timing: 'pattern', m: 0 }, L: 512, steps: 8000, status: 'shown', expect: 'Close to the periodic clock.' },
      { name: 'Fixed pattern, four double skips', set: { aB: 0.91, aD: 0.91, timing: 'pattern', m: 4 }, L: 512, steps: 8000, status: 'shown', expect: 'r = 2.5. Less activity than with the random clock.' }] },

  { id: 'C4', name: 'Separate skip clocks', section: '4.4', from: 'C2', link: false, controls: ['alphaB', 'alphaD', 'rB', 'rD'],
    adds: 'Each cell has one skip clock for births and one for deaths. r_B and r_D set how often each skips twice in a row, at fixed mean rates.',
    set: { aB: 0.915, aD: 0.915, timing: 'channel', rB: 1, rD: 1 },
    examples: [
      { name: 'Independent skips', set: { aB: 0.915, aD: 0.915, timing: 'channel', rB: 1, rD: 1 }, L: 256, steps: 6000, status: 'shown', expect: 'The standard model, close to its threshold. By the end about 1% of cells change per step, or the board has frozen.' },
      { name: 'Repeated birth skips', set: { aB: 0.915, aD: 0.915, timing: 'channel', rB: 4, rD: 1 }, L: 256, steps: 6000, status: 'shown', expect: 'Same mean rates, but skipped births come in runs. Freezes.' },
      { name: 'Repeated death skips', set: { aB: 0.915, aD: 0.915, timing: 'channel', rB: 1, rD: 4 }, L: 256, steps: 6000, status: 'shown', expect: 'Same mean rates, but skipped deaths come in runs. Stays active: about 8% of cells change per step.' }] },

  { id: 'C5', name: 'Stripe crystals', section: '5', from: 'C2', link: false, controls: ['alphaB', 'alphaD', 'start'],
    adds: 'The rule of C2 with slow deaths, and starts that contain a crystal. No new rule.',
    set: { aB: 1, aD: 0.35 },
    examples: [
      { name: 'Crystals from a random board', set: { aB: 1, aD: 0.35 }, L: 256, steps: 6000, status: 'shown', expect: 'Stripe domains of both orientations form and grow. Only their walls stay active.' },
      { name: 'Labyrinth, deaths a little faster', set: { aB: 1, aD: 0.45 }, L: 256, steps: 1500, status: 'shown', expect: 'Stays active: about 19% of cells are pending.' },
      { name: 'One missing cell heals', set: { aB: 1, aD: 0.3, start: 'vacancy' }, L: 64, steps: 300, status: 'shown', expect: 'Heals in 99.7% of trials.' },
      { name: 'One missing cell spreads', set: { aB: 1, aD: 0.5, start: 'vacancy' }, L: 128, steps: 1000, status: 'shown', expect: 'Heals in only 7% of trials. Otherwise activity spreads over the board.' },
      { name: 'One extra cell', set: { aB: 1, aD: 0.5, start: 'extra' }, L: 64, steps: 100, status: 'shown', expect: 'Always disappears.' }] },
];
const tier = id => TIERS.find(t => t.id === id);
const settings = (id, over) => Object.assign({}, BASE, tier(id).set, over);
// an example is complete in itself: what it does not name has its BASE value, not the tier's default
const exampleSettings = ex => Object.assign({}, BASE, ex.set);

// reasons why a settings object is not one of the paper's models ([] = fine)
function problems(s) {
  const e = [], one = v => v >= 0 && v <= 1, gen = s.K !== Infinity || s.q !== 1 || s.sigma !== null, eps = 1 - s.aB;
  if (!one(s.aB) || !one(s.aD) || !one(s.q)) e.push('rates and q must lie between 0 and 1');
  if (!['random', 'periodic', 'fixed-rate', 'pattern', 'channel'].includes(s.timing)) e.push('unknown clock ' + s.timing);
  if (s.aB !== s.aD && (gen || !['random', 'channel'].includes(s.timing))) e.push('this clock or read rule is defined for one rate only (α_B = α_D)');
  if (gen && !['random', 'periodic'].includes(s.timing)) e.push('K, q and the phase spread need the random or the periodic clock');
  if (!(s.K === Infinity || (Number.isInteger(s.K) && s.K >= 1))) e.push('K must be a whole number from 1, or Infinity');
  if (s.sigma !== null && (s.timing !== 'periodic' || s.q !== 0 || !(s.sigma === 'uniform' || s.sigma >= 0))) e.push('a phase spread needs the periodic clock with q = 0');
  if (s.timing === 'fixed-rate' && s.aB < 0.5) e.push('the fixed-rate clock needs α ≥ 0.5');
  if (s.timing === 'pattern') {
    const n = Math.round(eps * CYCLE);
    if (Math.abs(n - eps * CYCLE) > 1e-6) e.push('the pattern clock needs α in steps of 0.005');
    if (s.m !== null && !(Number.isInteger(s.m) && s.m >= 0 && (n === 0 ? s.m === 0 : s.m < n) && n - s.m <= CYCLE - n)) e.push(`m = ${s.m} adjacent pairs do not fit ${n} skips per ${CYCLE} steps`);
  }
  if (s.timing === 'channel') for (const [a, r, k] of [[s.aB, s.rB, 'r_B'], [s.aD, s.rD, 'r_D']])
    if (!(r >= 0 && r * (1 - a) < 1 && (a > 0 || r === 1) && skipProbs(1 - a, r)[0] <= 1)) e.push(`${k} = ${r} is not possible at this rate`);
  if (!['random', 'crystal', 'vacancy', 'extra'].includes(s.start)) e.push('unknown start ' + s.start);
  return e;
}
// channel clock: probability of a skip after an executed step and after a skipped one; the mean is exactly eps
const skipProbs = (eps, r) => r === 1 || eps === 0 ? [eps, eps] : [eps * (1 - r * eps) / (1 - eps), r * eps];

class LifeTiers extends Ladder {
  // opts: L, seed, and the settings above
  constructor(o = {}) {
    const s = Object.assign({}, BASE); for (const k in BASE) if (o[k] !== undefined) s[k] = o[k];
    const L = o.L || 128;
    if (s.start !== 'random' && L % 2) throw new Error('a crystal needs an even board size');
    super({ L, seed: o.seed, density: s.density, allY: 1, sw: STAGES.Life, board: o.board || (s.start === 'random' ? null : LifeTiers.crystal(L, s.start)) });
    this.pendB = this.pendD = this.skipB = this.skipD = 0;
    this.configure(s);
  }
  static crystal(L, start) {   // live rows alternate with dead rows
    const g = new Uint8Array(L * L), c = 2 * (L >> 2);
    for (let y = 0; y < L; y += 2) g.fill(1, y * L, y * L + L);
    if (start === 'vacancy') g[c * L + c] = 0;
    if (start === 'extra') g[(c + 1) * L + c] = 1;
    return g;
  }
  // change settings during a run; the board stays. A clock's own memory restarts only if that clock's settings change.
  configure(over) {
    const s = Object.assign({}, this.s || BASE, over), bad = problems(s);
    if (bad.length) throw new Error(bad.join('; '));
    const key = JSON.stringify([s.timing, s.sigma, s.m, ['pattern', 'fixed-rate'].includes(s.timing) ? s.aB : 0]), fresh = key !== this._key;
    this.s = s; this._key = key; this.alpha = s.aB; this.K = s.K; this.beta = s.q;
    this.generational = s.K !== Infinity || s.q !== 1 || s.sigma !== null;
    this.clock = s.timing === 'periodic' ? 'period' : this.generational ? 'generational' : 'coin';
    this.forceGen = this.generational;
    if (!this.generational) this._genOn = false;
    if (fresh) this._startClock();
  }
  _startClock() {
    const { timing, sigma, m, aB, aD } = this.s, N = this.N, rng = this.rng;
    this.rate = this.pat = this.memB = this.memD = null;
    if (timing === 'periodic' && sigma !== null && sigma !== 'uniform') for (let i = 0; i < N; i++) {
      const z = Math.sqrt(-2 * Math.log(1 - rng())) * Math.cos(2 * Math.PI * rng()), p = 0.5 + sigma * z;
      this.phase[i] = p - Math.floor(p);
    }
    if (timing === 'fixed-rate') { this.phase.fill(0); this.rate = Float64Array.from({ length: N }, () => 2 * aB - 1 + 2 * (1 - aB) * rng()); }
    if (timing === 'pattern') {
      this.pat = new Uint8Array(N * CYCLE / 8);
      const n = Math.round((1 - aB) * CYCLE);
      for (let i = 0; i < N && n > 0; i++) this._pattern(i, n, m);
    }
    if (timing === 'channel') {   // stationary start
      this.memB = Uint8Array.from({ length: N }, () => rng() < 1 - aB ? 1 : 0);
      this.memD = Uint8Array.from({ length: N }, () => rng() < 1 - aD ? 1 : 0);
    }
  }
  // one cell's skips: n of CYCLE steps, uniform, or uniform among those with exactly m adjacent pairs (skip_stats.py mask_pairs)
  _pattern(i, n, m) {
    const put = t => { t %= CYCLE; this.pat[i * CYCLE / 8 + (t >> 3)] |= 1 << (t & 7); };
    if (m === null) { for (const t of this._choose(CYCLE, n)) put(t); return; }
    const parts = total => { const c = [0, ...this._choose(total - 1, n - m - 1).map(v => v + 1), total]; return c.slice(1).map((v, k) => v - c[k]); };
    const run = parts(n), gap = parts(CYCLE - n);
    let t = Math.floor(this.rng() * CYCLE);
    for (let k = 0; k < run.length; k++) { for (let j = 0; j < run[k]; j++) put(t++); t += gap[k]; }
  }
  _choose(total, k) { const out = []; for (let t = 0; t < total && k > 0; t++) if (this.rng() * (total - t) < k) { out.push(t); k--; } return out; }

  step() {
    if (this.generational) {   // K, q, phase spread: the ladder's generation engine
      if (!this._genOn) this.resetGenerations();
      super.step(); this.pendB = this.pendD = this.skipB = this.skipD = null; return;
    }
    const { L, g, nx, phase, rate, pat, memB, memD, rng } = this, { timing, aB, aD, rB, rD } = this.s;
    const coin = timing === 'random' && (aB < 1 || aD < 1), per = timing === 'periodic' || timing === 'fixed-rate';
    const [b0, b1] = skipProbs(1 - aB, rB), [d0, d1] = skipProbs(1 - aD, rD), c = this.steps % CYCLE, byte = c >> 3, bit = 1 << (c & 7);
    let pB = 0, pD = 0, kB = 0, kD = 0, updates = 0;
    for (let y = 0; y < L; y++) {
      const u = (y ? y - 1 : L - 1) * L, r = y * L, d = (y + 1 < L ? y + 1 : 0) * L;
      for (let x = 0; x < L; x++) {
        const w = x ? x - 1 : L - 1, e = x + 1 < L ? x + 1 : 0, i = r + x, s = g[i];
        const n = g[u + w] + g[u + x] + g[u + e] + g[r + w] + g[r + e] + g[d + w] + g[d + x] + g[d + e];
        let sel = true;
        if (coin) sel = rng() < (s ? aD : aB);   // one draw per cell, as the ladder's coin clock: equal rates give its boards bit for bit
        else if (per) { let ph = phase[i] + (rate ? rate[i] : aB); sel = ph >= 1; if (sel) ph -= 1; phase[i] = ph; }
        else if (pat) sel = !(pat[i * CYCLE / 8 + byte] & bit);
        else if (memB) {
          memB[i] = rng() < (memB[i] ? b1 : b0) ? 1 : 0; memD[i] = rng() < (memD[i] ? d1 : d0) ? 1 : 0;
          sel = !(s ? memD[i] : memB[i]);
        }
        if (sel) updates++;
        if (s ? n === 2 || n === 3 : n !== 3) { nx[i] = s; continue; }   // nothing pending
        if (s) { pD++; if (!sel) kD++; } else { pB++; if (!sel) kB++; }
        nx[i] = sel ? 1 - s : s;
      }
    }
    this.g = nx; this.nx = g; this.steps++;
    this.pendB = pB; this.pendD = pD; this.skipB = kB; this.skipD = kD; this.updates = updates; this.changed = pB + pD - kB - kD;
  }
  // pending updates of the current board: 0 none, 1 birth, 2 death. Nothing pending = frozen for good.
  pending() {
    const { L, g } = this, out = new Uint8Array(this.N);
    for (let y = 0; y < L; y++) {
      const u = (y ? y - 1 : L - 1) * L, r = y * L, d = (y + 1 < L ? y + 1 : 0) * L;
      for (let x = 0; x < L; x++) {
        const w = x ? x - 1 : L - 1, e = x + 1 < L ? x + 1 : 0;
        const n = g[u + w] + g[u + x] + g[u + e] + g[r + w] + g[r + e] + g[d + w] + g[d + x] + g[d + e];
        out[r + x] = g[r + x] ? (n === 2 || n === 3 ? 0 : 2) : n === 3 ? 1 : 0;
      }
    }
    return out;
  }
}

const lib = { LifeTiers, TIERS, BASE, tier, settings, exampleSettings, problems, skipProbs };
if (typeof module !== 'undefined') module.exports = lib;
if (typeof window !== 'undefined') window.LifeTiersLib = lib;
})();
