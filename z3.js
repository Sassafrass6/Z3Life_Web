// Z3 Life: the colour rule in its two versions, and the same rule with switches for the page's Custom ruleset.
// Eight neighbours, L x L board with periodic boundaries.
//
// States: 0 empty, 1 Y, 2 B, 3 R (the originals), 4 O, 5 P, 6 G (the products of R, B and Y).
// Families f: Y = 0, B = 1, R = 2.  Y beats B, B beats R, R beats Y.
//   original(f) = f + 1, product(f) = 6 - f, prey(f) = (f + 1) % 3, predator(f) = (f + 2) % 3.
//
// THE RULE.  survives() and proposal() below are this pseudocode, line for line:
//
//   survives(X, c):                      # c holds a product of family f
//     own  = neighbours of c in family f (original or product)
//     kill = neighbours of c in the prey family of f
//     (lo, hi) = (2, 3) if w[f] > 1/3 else (1, 4)
//     return lo <= own <= hi and kill < 2
//
//   proposal(X, S, c):                   # S = survives(X, .) for every product
//     s = X[c];  live = neighbours of c that are not empty
//     if s is empty:                                         # Life-like version only
//       if live != 3: return empty
//       m[f] = neighbours of c in family f
//       if one family has the largest m[f]*w[f] > 0: return its original
//       if several share it: return empty
//       return the original of a family with m[f] >= 2       # all weights present are 0
//     if s is the product of f:
//       if a neighbour is a surviving product of predator(f): return original(f)
//       if S[c]: return s
//       return original(f) on the full lattice, empty in the Life-like version
//     # s is the original of f;  a = predator(f), b = prey(f)
//     C = {}
//     if >= 3 neighbours are original(a) and w[a] > w[f]:    add product(a) to C
//     if a neighbour is a surviving product(b):              add product(b) to C
//     if w[f] > 1/3 and a neighbour is a surviving product(f): add product(f) to C
//     if |C| = 1: return its member
//     if |C| > 1 and one family in C has the largest weight: return its state
//     on the full lattice: return s
//     in the Life-like version:
//       return s if live is 2 or 3, or 4 with a product(f) neighbour; else empty
//
//   step(X):
//     S[c] = survives(X, c) for every product c
//     q[c] = proposal(X, S, c) for every cell c
//     X'[c] = q[c] if the clock selects c, else X[c]
//
// COMPARISONS.  Two weights, or two birth scores, that differ by at most EPS = 1e-12 are equal.  Every
// comparison of the rule goes through gt(): w[a] > w[f], w[f] > 1/3, m[f]*w[f] > 0, and "the largest".
//
// CLOCKS (the part of step() that selects cells): 'coin', 'period' and 'generational', as in ladder.js.
//
// CUSTOM RULE.  With a switch object (sw) the engine runs _flag() and _rule() instead: the rule above with
// each transition behind a switch, and optional dice.  With the switches of RULE_SW and no dice it is the
// rule above (z3_test.js checks this board for board).  Its random draws are made in the order of ladder.js,
// so a custom run repeats the run of the archived page for the same seed.
//
// ATTACKS.  attack = 'weighted' (the default) is the rule's line
//     if >= 3 neighbours are original(a) and w[a] > w[f]:    add product(a) to C
// and with dice the attack lands with probability w[a] / max w instead.  attack = 'all' makes every attack land,
// whatever the weights, with or without dice:
//     if >= 3 neighbours are original(a):                    add product(a) to C
// Nothing else changes: product(a) is still one candidate of C, and without dice the heaviest family of C still
// takes the cell.  (TRILV_ATTACK=all of test T33; "gate" there is 'weighted' without dice and "roll" is 'weighted'
// with dice.)  Like dice, attack is read on the switch path only: pass sw (RULE_SW for the rule) with it.

(function () {
'use strict';

const EMPTY = 0;
const FAM = [-1, 0, 1, 2, 2, 1, 0];          // family of each state
const IS_PROD = [0, 0, 0, 0, 1, 1, 1];
const ORIGINAL = f => f + 1, PRODUCT = f => 6 - f;
const PREY = f => (f + 1) % 3, PRED = f => (f + 2) % 3;
const NAMES = ['W', 'Y', 'B', 'R', 'O', 'P', 'G'];
const EPS = 1e-12;
const gt = (x, y) => x > y + EPS;            // x > y; values within EPS are equal
const THIRD = 1 / 3;

// ---------------------------------------------------------------------------------------------------
// The rule.  A = the states read by the cell, nb = the indices in A of its eight neighbours.
// ---------------------------------------------------------------------------------------------------

// survives(X, c): s = A[c] is a product
function survives(A, nb, s, w) {
  const f = FAM[s], prey = PREY(f);
  let own = 0, kill = 0;
  for (let k = 0; k < 8; k++) {
    const t = A[nb[k]];
    if (t === EMPTY) continue;
    if (FAM[t] === f) own++;                 // own  = neighbours in family f (original or product)
    else if (FAM[t] === prey) kill++;        // kill = neighbours in the prey family of f
  }
  const narrow = gt(w[f], THIRD);            // (lo, hi) = (2, 3) if w[f] > 1/3 else (1, 4)
  const lo = narrow ? 2 : 1, hi = narrow ? 3 : 4;
  return lo <= own && own <= hi && kill < 2;
}

// "a neighbour is a surviving product": a neighbour in state t whose survival mark is set
function surviving(A, S, nb, t) {
  for (let k = 0; k < 8; k++) if (A[nb[k]] === t && S[nb[k]]) return true;
  return false;
}

// of n candidate states in C, the one whose family has the largest weight; -1 if two share that weight
function heaviest(C, n, w) {
  let top = -Infinity, pick = -1, shared = 0;
  for (let k = 0; k < n; k++) if (w[FAM[C[k]]] > top) top = w[FAM[C[k]]];
  for (let k = 0; k < n; k++) if (!gt(top, w[FAM[C[k]]])) { shared++; pick = C[k]; }
  return shared === 1 ? pick : -1;
}

const _cnt = new Int32Array(7), _C = [0, 0, 0], _m = [0, 0, 0];

// proposal(X, S, c): s = A[c], S = the survival marks (indexed as A), selfS = S[c],
// lattice = true on the full lattice, false in the Life-like version
function proposal(A, S, nb, s, selfS, w, lattice) {
  const cnt = _cnt, C = _C, m = _m;
  cnt.fill(0);
  for (let k = 0; k < 8; k++) cnt[A[nb[k]]]++;
  const live = 8 - cnt[EMPTY];                                 // neighbours that are not empty

  if (s === EMPTY) {                                           // Life-like version only
    if (lattice) return EMPTY;                                 // (the full lattice has no empty cell; one would stay empty)
    if (live !== 3) return EMPTY;
    let best = 0;
    for (let f = 0; f < 3; f++) {
      m[f] = cnt[ORIGINAL(f)] + cnt[PRODUCT(f)];               // m[f] = neighbours in family f
      if (m[f] * w[f] > best) best = m[f] * w[f];
    }
    if (gt(best, 0)) {                                         // the largest m[f]*w[f] is above 0
      let shared = 0, win = -1;
      for (let f = 0; f < 3; f++) if (!gt(best, m[f] * w[f])) { shared++; win = f; }
      return shared === 1 ? ORIGINAL(win)                      // one family has it: its original
                          : EMPTY;                             // several share it: empty
    }
    for (let f = 0; f < 3; f++) if (m[f] >= 2) return ORIGINAL(f);   // all weights present are 0
    return EMPTY;                                              // (not reached: the weights sum to 1)
  }

  const f = FAM[s];
  if (IS_PROD[s]) {                                            // s is the product of f
    if (surviving(A, S, nb, PRODUCT(PRED(f)))) return ORIGINAL(f);
    if (selfS) return s;
    return lattice ? ORIGINAL(f) : EMPTY;
  }

  const a = PRED(f), b = PREY(f);                              // s is the original of f
  let n = 0;                                                   // C = {}
  if (cnt[ORIGINAL(a)] >= 3 && gt(w[a], w[f])) C[n++] = PRODUCT(a);
  if (surviving(A, S, nb, PRODUCT(b))) C[n++] = PRODUCT(b);
  if (gt(w[f], THIRD) && surviving(A, S, nb, PRODUCT(f))) C[n++] = PRODUCT(f);
  if (n === 1) return C[0];
  if (n > 1) { const t = heaviest(C, n, w); if (t >= 0) return t; }
  if (lattice) return s;
  return (live === 2 || live === 3 || (live === 4 && cnt[PRODUCT(f)] > 0)) ? s : EMPTY;
}

// ---------------------------------------------------------------------------------------------------
// Switches of the custom rule.  Arrays are [Y, B, R]: the family that has the switch.
//   votes     a product of the family counts as its parent in a birth (Life-like version only)
//   pincer    the family attacks with two originals on opposite sides of the victim, instead of three anywhere
//   band      the family's product has the narrow survival band where its weight is above 1/3
//   selfconv  the family has self-conversion where its weight is above 1/3
//   takeover  an attacked cell becomes the attacker's original, so attacks make no product
//   no_conv   no conversions;  no_revert  no reverts
// RULE_SW is the rule.
// ---------------------------------------------------------------------------------------------------
const RULE_SW = { votes: [1, 1, 1], pincer: [0, 0, 0], band: [1, 1, 1], selfconv: [1, 1, 1], takeover: 0, no_conv: 0, no_revert: 0 };
const SW_ROWS = ['votes', 'pincer', 'band', 'selfconv'], SW_FLAGS = ['takeover', 'no_conv', 'no_revert'];
// a full switch object: the rule's switches with the entries of o on top
function switchSet(o) {
  const s = {};
  for (const k of SW_ROWS) s[k] = (o && o[k] ? o[k] : RULE_SW[k]).map(v => v ? 1 : 0);
  for (const k of SW_FLAGS) s[k] = (o && k in o ? o[k] : RULE_SW[k]) ? 1 : 0;
  return s;
}
const ramp = w => Math.min(1, Math.max(0, (w - THIRD) / (2 / 3)));   // chance of self-conversion with dice

function makeRng(seed) {                     // the generator of ladder.js, so boards and clocks repeat the archived page's
  let a = 0x9e3779b9, b = 0x243f6a88, c = 0xb7e15162, d = (seed >>> 0) ^ 0x5bd1e995;
  const next = () => {
    a >>>= 0; b >>>= 0; c >>>= 0; d >>>= 0;
    let t = (a + b) | 0;
    a = b ^ (b >>> 9);
    b = (c + (c << 3)) | 0;
    c = (c << 21) | (c >>> 11);
    d = (d + 1) | 0;
    t = (t + d) | 0;
    c = (c + t) | 0;
    return (t >>> 0) / 4294967296;
  };
  for (let i = 0; i < 16; i++) next();
  return next;
}

const HIST = 16, HR = HIST + 1;   // generational clock: generations of history a cell keeps, in a ring of HIST + 1
const INNER = [6, 7, 8, 11, 12, 13, 16, 17, 18];

class Z3Life {
  // opts: L, seed, base ('life': Life-like version | 'lv': full lattice), w, density (Life-like random start, 0.4),
  //       board (optional Uint8Array), clock ('coin' | 'period' | 'generational'), genTick ('coin' | 'period'), alpha, K, beta,
  //       sw (absent: the rule; a switch object: the custom rule), dice (custom rule only),
  //       attack ('weighted' | 'all': every attack lands; custom rule only)
  constructor(o = {}) {
    this.L = o.L || 128; this.N = this.L * this.L;
    this.rng = makeRng(o.seed == null ? 1 : o.seed);
    this.base = o.base === 'lv' ? 'lv' : 'life';
    this.sw = o.sw ? switchSet(o.sw) : null;
    this.dice = !!o.dice;
    this.attack = o.attack === 'all' ? 'all' : 'weighted';
    this.w = (o.w || [THIRD, THIRD, THIRD]).slice();
    this.clock = o.clock || 'coin'; this.alpha = o.alpha == null ? 1 : o.alpha;
    this.g = new Uint8Array(this.N); this.nx = new Uint8Array(this.N); this.flag = new Uint8Array(this.N);
    if (o.board) this.g.set(o.board);
    else {
      // random start: a cell is live with probability density (1 on the full lattice), and a live cell is Y, B or R with equal chance
      const dens = this.base === 'lv' ? 1 : o.density == null ? 0.4 : o.density;
      for (let i = 0; i < this.N; i++) if (this.rng() < dens) this.g[i] = 1 + Math.min(2, Math.floor(this.rng() * 3));
    }
    this.phase = new Float64Array(this.N);   // period clock: one phase per cell, drawn once
    for (let i = 0; i < this.N; i++) this.phase[i] = this.rng();
    this.steps = 0; this.changed = 0; this.updates = 0;
    // neighbour offsets: N, S, W, E, NW, SE, NE, SW (opposite pairs 0-1, 2-3, 4-5, 6-7, which the pincer reads)
    this.DX = [0, 0, -1, 1, -1, 1, 1, -1]; this.DY = [-1, 1, 0, 0, -1, 1, -1, 1];
    // generational clock: coin or period ticks (genTick), lag bound K (Infinity = never wait), premature-read probability beta
    this.K = o.K == null ? Infinity : o.K; this.beta = o.beta == null ? 1 : o.beta; this.genTick = o.genTick || 'coin';
    this.gen = null; this.gen2 = null; this.hist = null; this._genOn = false; this.forceGen = false;
    this.idle = 0; this.pre = 0; this.stale = 0; this.ahead = 0; this.genMin = 0; this.genMax = 0;
    this._nb = new Int32Array(8); this._cnt = new Int32Array(7); this._m = [0, 0, 0]; this._cand = [0, 0, 0]; this._pa = [0, 0, 0];
    this._v = new Uint8Array(25); this._vf = new Uint8Array(25);
    this.VNB = [];   // neighbour indices inside the 5 x 5 view, for its inner 3 x 3
    for (let p = 0; p < 25; p++) {
      const py = (p / 5) | 0, px = p % 5;
      this.VNB.push(INNER.includes(p) ? Int32Array.from({ length: 8 }, (_, k) => (py + this.DY[k]) * 5 + px + this.DX[k]) : null);
    }
  }

  // For the page.  attackP()[a]: whether family a's attack on its prey lands (with dice: the chance that it does).
  attackP() {
    const w = this.w, m = Math.max(w[0], w[1], w[2]);
    if (this.sw && this.attack === 'all') return [1, 1, 1];
    if (this.sw && this.dice) return [0, 1, 2].map(a => m > 0 ? w[a] / m : 0);
    return [0, 1, 2].map(a => gt(w[a], w[PREY(a)]) ? 1 : 0);
  }
  // whether family f has self-conversion at these weights (with dice: its chance); 0 where a custom rule switches it off
  selfP(f) {
    if (this.sw && !this.sw.selfconv[f]) return 0;
    return this.sw && this.dice ? ramp(this.w[f]) : gt(this.w[f], THIRD) ? 1 : 0;
  }
  // whether family f's product has the narrow survival band at these weights
  narrow(f) { return (!this.sw || !!this.sw.band[f]) && gt(this.w[f], THIRD); }

  // step(X)
  step() {
    const L = this.L, g = this.g, nx = this.nx, fl = this.flag, rng = this.rng, w = this.w;
    const DX = this.DX, DY = this.DY, nb = this._nb;
    const custom = !!this.sw, lattice = this.base === 'lv';
    // coin and period clocks: every cell reads the board at the start of the step.
    // The generational clock is the only one that reads the 5 x 5 block, each cell at its own generation.
    const fast = this.clock !== 'generational' && !this.forceGen;
    if (fast) this._genOn = false;
    else if (!this._genOn) this.resetGenerations();
    if (fast) for (let y = 0; y < L; y++) for (let x = 0; x < L; x++) {   // S[c] = survives(X, c) for every product c
      const i = y * L + x;
      if (!IS_PROD[g[i]]) { fl[i] = 0; continue; }
      for (let k = 0; k < 8; k++) nb[k] = ((y + DY[k] + L) % L) * L + (x + DX[k] + L) % L;
      fl[i] = (custom ? this._flag(g, nb, g[i]) : survives(g, nb, g[i], w)) ? 1 : 0;
    }
    if (custom && this.dice) { const p = this.attackP(); this._pa[0] = p[0]; this._pa[1] = p[1]; this._pa[2] = p[2]; }
    // ticks: the period clock, or the generational clock on period ticks (genTick); otherwise a coin
    const periodic = this.clock === 'period' || (this.clock === 'generational' && this.genTick === 'period');
    const gen = this.gen, gen2 = this.gen2, hist = this.hist, K = this.K, beta = this.beta;
    const v = this._v, vf = this._vf, VNB = this.VNB, nb12 = VNB[12];
    let changed = 0, updates = 0, idle = 0, pre = 0, stale = 0, ahead = 0;
    for (let y = 0; y < L; y++) for (let x = 0; x < L; x++) {
      const i = y * L + x, s = g[i], gc = fast ? 0 : gen[i];
      // the clock selects c (drawn before anything else for the cell)
      let sel;
      if (periodic) { let ph = this.phase[i] + this.alpha; sel = ph >= 1; if (sel) ph -= 1; this.phase[i] = ph; }
      else sel = this.alpha >= 1 || rng() < this.alpha;
      if (!fast) gen2[i] = gc;
      if (!sel) { nx[i] = s; continue; }                                   // X'[c] = X[c]
      let q;
      if (fast) {
        for (let k = 0; k < 8; k++) nb[k] = ((y + DY[k] + L) % L) * L + (x + DX[k] + L) % L;
        q = custom ? this._rule(g, fl, nb, s, fl[i]) : proposal(g, fl, nb, s, fl[i], w, lattice);   // q[c] = proposal(X, S, c)
      } else {
        // generational clock: read the 24 other cells of the 5 x 5 block at generation gc
        let blocked = false, nPre = 0, nStale = 0, nAhead = 0;
        for (let p = 0; p < 25; p++) {
          if (p === 12) { v[p] = s; continue; }
          const j = ((y + ((p / 5) | 0) - 2 + L) % L) * L + (x + (p % 5) - 2 + L) % L, gj = gen[j];
          if (gj > gc) {
            nAhead++;
            if (beta >= 1 || (beta > 0 && rng() < beta)) { v[p] = g[j]; nPre++; }   // premature: its newest state
            else v[p] = hist[j * HR + Math.max(gc, gj - (HIST - 1)) % HR];       // consistent: its state at gc
          } else {
            v[p] = g[j];
            if (gj < gc) { nStale++; if (gc - gj > K - 1) blocked = true; }      // stale: allowed up to K - 1 behind
          }
        }
        if (blocked) { idle++; nx[i] = s; continue; }
        pre += nPre; stale += nStale; ahead += nAhead;
        for (const p of INNER) vf[p] = IS_PROD[v[p]] && (custom ? this._flag(v, VNB[p], v[p]) : survives(v, VNB[p], v[p], w)) ? 1 : 0;
        q = custom ? this._rule(v, vf, nb12, s, vf[12]) : proposal(v, vf, nb12, s, vf[12], w, lattice);
      }
      updates++;
      nx[i] = q;                                                           // X'[c] = q[c]
      if (!fast) { gen2[i] = gc + 1; hist[i * HR + (gc + 1) % HR] = q; }
      if (q !== s) changed++;
    }
    this.g = nx; this.nx = g;
    let gmin = 0, gmax = 0;
    if (!fast) {
      this.gen = gen2; this.gen2 = gen; gmin = Infinity;
      for (let i = 0; i < this.N; i++) { const t = gen2[i]; if (t < gmin) gmin = t; if (t > gmax) gmax = t; }
    }
    this.steps++; this.changed = changed; this.updates = updates;
    this.idle = idle; this.pre = pre; this.stale = stale; this.ahead = ahead; this.genMin = gmin; this.genMax = gmax;
  }
  // generational clock: every cell starts at generation 0 with the current board as its history
  resetGenerations() {
    if (!this.gen) { this.gen = new Uint32Array(this.N); this.gen2 = new Uint32Array(this.N); this.hist = new Uint8Array(this.N * HR); }
    this.gen.fill(0); this.gen2.fill(0);
    for (let i = 0; i < this.N; i++) this.hist[i * HR] = this.g[i];
    this._genOn = true;
  }

  // ---- the custom rule: survives() and proposal() with every transition behind a switch, and dice ----
  // survives(): the narrow band is switched per family
  _flag(A, nb, s) {
    const f = FAM[s], prey = PREY(f);
    let own = 0, kill = 0;
    for (let k = 0; k < 8; k++) { const t = A[nb[k]]; if (t === EMPTY) continue; if (FAM[t] === f) own++; else if (FAM[t] === prey) kill++; }
    const narrow = this.sw.band[f] && gt(this.w[f], THIRD);
    return own >= (narrow ? 2 : 1) && own <= (narrow ? 3 : 4) && kill < 2;
  }
  // proposal().  Dice: an attack lands with probability w[a] / max w, self-conversion happens with probability
  // ramp(w[f]), one of several candidates is taken with equal chance, and so is one of several tied families in a birth.
  _rule(A, S, nb, s, selfS) {
    const sw = this.sw, w = this.w, dice = this.dice, rng = this.rng, lattice = this.base === 'lv';
    const cnt = this._cnt, m = this._m, C = this._cand;
    cnt.fill(0);
    for (let k = 0; k < 8; k++) cnt[A[nb[k]]]++;
    const live = 8 - cnt[EMPTY];

    if (s === EMPTY) {
      if (lattice || live !== 3) return EMPTY;
      let n = 0, best = 0;
      for (let f = 0; f < 3; f++) {
        m[f] = cnt[ORIGINAL(f)] + (sw.votes[f] ? cnt[PRODUCT(f)] : 0);   // switch: does the product vote
        n += m[f];
        if (m[f] * w[f] > best) best = m[f] * w[f];
      }
      if (n === 0) return EMPTY;                                         // no neighbour votes
      if (gt(best, 0)) {
        let shared = 0;
        for (let f = 0; f < 3; f++) if (m[f] > 0 && !gt(best, m[f] * w[f])) C[shared++] = f;
        if (shared === 1) return ORIGINAL(C[0]);
        return dice ? ORIGINAL(C[Math.min(shared - 1, Math.floor(rng() * shared))]) : EMPTY;
      }
      for (let f = 0; f < 3; f++) if (m[f] >= 2) return ORIGINAL(f);
      if (dice) { let r = Math.floor(rng() * n); for (let f = 0; f < 3; f++) { if (r < m[f]) return ORIGINAL(f); r -= m[f]; } }
      return EMPTY;
    }

    const f = FAM[s];
    if (IS_PROD[s]) {
      if (!sw.no_revert && surviving(A, S, nb, PRODUCT(PRED(f)))) return ORIGINAL(f);
      if (selfS) return s;
      return lattice ? ORIGINAL(f) : EMPTY;
    }

    const a = PRED(f), b = PREY(f), oa = ORIGINAL(a), own = PRODUCT(f);
    let n = 0;
    // attack
    const reach = sw.pincer[a]
      ? (A[nb[0]] === oa && A[nb[1]] === oa) || (A[nb[2]] === oa && A[nb[3]] === oa) ||
        (A[nb[4]] === oa && A[nb[5]] === oa) || (A[nb[6]] === oa && A[nb[7]] === oa)
      : cnt[oa] >= 3;
    // weighted: without dice it lands if the attacker outweighs its victim, with dice with probability w[a] / max w.
    // attack = 'all': it lands, and no random number is drawn for it.
    if (reach && (this.attack === 'all' || (dice ? rng() < this._pa[a] : gt(w[a], w[f])))) C[n++] = sw.takeover ? oa : PRODUCT(a);
    // conversion
    if (!sw.no_conv && surviving(A, S, nb, PRODUCT(b))) C[n++] = PRODUCT(b);
    // self-conversion.  (With dice the Life-like version draws for every original beside a surviving product of its
    // family and the full lattice only where the chance is above 0: the draw order of ladder.js.)
    if (sw.selfconv[f]) {
      const r = ramp(w[f]);
      if (dice ? (lattice ? r > 0 : true) : gt(w[f], THIRD)) {
        if (surviving(A, S, nb, own) && (!dice || rng() < r)) C[n++] = own;
      }
    }
    if (n === 1) return C[0];
    if (n > 1) {
      if (dice) return C[Math.min(n - 1, Math.floor(rng() * n))];
      const t = heaviest(C, n, w);
      if (t >= 0) return t;
    }
    if (lattice) return s;
    return (live === 2 || live === 3 || (live === 4 && cnt[own] > 0)) ? s : EMPTY;
  }

  counts() { const c = new Array(7).fill(0); for (let i = 0; i < this.N; i++) c[this.g[i]]++; return c; }
}

// ---------------------------------------------------------------------------------------------------
// Starts, family shares and the rotation (nothing here reads the rule).
// ---------------------------------------------------------------------------------------------------

// The start board, or null for the engine's own random start.  s: base, density, start ('random' | 'pair' | 'biased'),
// drop, keep, empty (pair), bias, share (biased).  Pair and biased starts recolour the random start of the same seed,
// so a pair board and its three-family board have the same live cells.
function startBoard(s, L, seed) {
  if (s.start === 'random') return null;
  const g = new Z3Life({ L, seed, base: s.base, density: s.density }).g.slice();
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

// family shares among the non-empty cells [Y, B, R], the non-empty share of the board, and the product share of the non-empty cells
function families(sim) {
  const c = sim.counts(), live = sim.N - c[0], f = [c[1] + c[6], c[2] + c[5], c[3] + c[4]];
  return { share: f.map(v => live ? v / live : 0), live: live / sim.N, product: live ? (c[4] + c[5] + c[6]) / live : 0 };
}

// the rotation Y -> B -> R -> Y, G -> P -> O -> G, of a board, of a weight triple and of a switch object
const ROT = [0, 2, 3, 1, 6, 4, 5];
const rotateBoard = g => Uint8Array.from(g, v => ROT[v]);
const rotateWeights = w => [w[2], w[0], w[1]];
const rotateSwitches = sw => { const o = switchSet(sw); for (const k of SW_ROWS) o[k] = [o[k][2], o[k][0], o[k][1]]; return o; };

const lib = { Z3Life, survives, proposal, RULE_SW, SW_ROWS, SW_FLAGS, switchSet, EPS, gt, NAMES, FAM, IS_PROD, ORIGINAL, PRODUCT, PREY, PRED,
              ramp, makeRng, startBoard, families, rotateBoard, rotateWeights, rotateSwitches };
if (typeof module !== 'undefined') module.exports = lib;
if (typeof window !== 'undefined') window.Z3Lib = lib;
})();
