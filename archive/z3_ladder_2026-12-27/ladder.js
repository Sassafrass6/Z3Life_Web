// TriLife symmetry ladder (spec: theory note 12, "Rule Specification: Every Stage of the TriLife
// Symmetry Ladder", written from lifecid/src/v5.rs).  Moore neighbourhood, L x L torus.
//
// States: 0 EMPTY, 1 Y, 2 B, 3 R, 4 O (R's product), 5 P (B's product), 6 G (Y's product).
// Families f: Y = 0, B = 1, R = 2.  Y beats B, B beats R, R beats Y.
// parent(f) = f + 1, product(f) = 6 - f, prey(f) = (f + 1) % 3, predator(f) = (f + 2) % 3.
//
// One step: product survival flags from the board X; every cell computes its proposal from X and
// the flags; selected cells (coin or period clock) take their proposal, the rest keep X.
// Dice (v7.4 family) or no dice (v12 family): see note 12, section 5.
//
// Second base, 'lv' (TriLife without empty cells, Lotka-Volterra style; port of sims/trilv/src/main.rs,
// whose stages are S0-S2).  No births and no Life body: an original with no candidate stays as it is.
// Uses the same switch object, with these meanings:
//   takeover   products off: a landed attack makes the attacker's parent (S0)
//   no_conv    contact off: no parent -> prey's product conversion
//   no_revert  reverters off: products revert only by failing their survival check
//   pincer[a], liquid[f], cannibal[f] as in the Life base; parent[] is unused (there are no births).
// Product: touching a surviving product of its predator family (a reverter) or failing its survival check
//   -> its parent; otherwise it stays.
// Original: candidates attack (3+ attacker parents, or a pincer), contact, cannibalism; one -> it;
//   several -> dice: uniform; no dice: heaviest family, a tie -> no change.

(function () {
'use strict';

const EMPTY = 0;
const FAM = [-1, 0, 1, 2, 2, 1, 0];          // family of each state
const IS_PROD = [0, 0, 0, 0, 1, 1, 1];
const PARENT = f => f + 1, PRODUCT = f => 6 - f;
const PREY = f => (f + 1) % 3, PRED = f => (f + 2) % 3;
const NAMES = ['W', 'Y', 'B', 'R', 'O', 'P', 'G'];
const HIST = 16, HR = HIST + 1;   // generations of history readable (as lifecid), ring of HIST + 1
const INNER = [6, 7, 8, 11, 12, 13, 16, 17, 18];
const ramp = w => Math.min(1, Math.max(0, (w - 1 / 3) / (2 / 3)));

// Stage presets (note 12, section 4).  Life = the core with an all-Y start.
const STAGES = {
  Life: { parent: [1, 1, 1], pincer: [0, 0, 0], liquid: [0, 0, 0], cannibal: [0, 0, 0], takeover: 0, no_conv: 0, no_revert: 0, allY: 1 },
  L0:   { parent: [1, 1, 1], pincer: [0, 0, 0], liquid: [0, 0, 0], cannibal: [0, 0, 0], takeover: 1, no_conv: 0, no_revert: 0 },
  L1a:  { parent: [1, 1, 1], pincer: [0, 0, 0], liquid: [0, 0, 0], cannibal: [0, 0, 0], takeover: 0, no_conv: 1, no_revert: 1 },
  L1b:  { parent: [1, 1, 1], pincer: [0, 0, 0], liquid: [0, 0, 0], cannibal: [0, 0, 0], takeover: 0, no_conv: 0, no_revert: 1 },
  L1c:  { parent: [1, 1, 1], pincer: [0, 0, 0], liquid: [0, 0, 0], cannibal: [0, 0, 0], takeover: 0, no_conv: 0, no_revert: 0 },
  L1d:  { parent: [1, 1, 1], pincer: [0, 0, 0], liquid: [0, 0, 0], cannibal: [1, 1, 1], takeover: 0, no_conv: 0, no_revert: 0 },
  L2a:  { parent: [1, 1, 1], pincer: [0, 0, 1], liquid: [0, 0, 0], cannibal: [0, 0, 0], takeover: 0, no_conv: 0, no_revert: 0 },
  L2b:  { parent: [1, 1, 1], pincer: [0, 0, 0], liquid: [0, 0, 0], cannibal: [0, 1, 0], takeover: 0, no_conv: 0, no_revert: 0 },
  L2c:  { parent: [1, 1, 1], pincer: [0, 0, 0], liquid: [0, 1, 0], cannibal: [0, 0, 0], takeover: 0, no_conv: 0, no_revert: 0 },
  L2d:  { parent: [0, 1, 1], pincer: [0, 0, 0], liquid: [0, 0, 0], cannibal: [0, 0, 0], takeover: 0, no_conv: 0, no_revert: 0 },
  L2:   { parent: [0, 1, 1], pincer: [0, 0, 1], liquid: [0, 1, 0], cannibal: [0, 1, 0], takeover: 0, no_conv: 0, no_revert: 0 },
};
// LV-base stages (sims/trilv).  Note the order differs from the Life ladder: reverters come before contact.
const LV_STAGES = {
  S0:  { parent: [1, 1, 1], pincer: [0, 0, 0], liquid: [0, 0, 0], cannibal: [0, 0, 0], takeover: 1, no_conv: 1, no_revert: 1 },
  S1a: { parent: [1, 1, 1], pincer: [0, 0, 0], liquid: [0, 0, 0], cannibal: [0, 0, 0], takeover: 0, no_conv: 1, no_revert: 1 },
  S1b: { parent: [1, 1, 1], pincer: [0, 0, 0], liquid: [0, 0, 0], cannibal: [0, 0, 0], takeover: 0, no_conv: 1, no_revert: 0 },
  S1c: { parent: [1, 1, 1], pincer: [0, 0, 0], liquid: [0, 0, 0], cannibal: [0, 0, 0], takeover: 0, no_conv: 0, no_revert: 0 },
  S1d: { parent: [1, 1, 1], pincer: [0, 0, 0], liquid: [0, 0, 0], cannibal: [1, 1, 1], takeover: 0, no_conv: 0, no_revert: 0 },
  S2a: { parent: [1, 1, 1], pincer: [0, 0, 1], liquid: [0, 0, 0], cannibal: [0, 0, 0], takeover: 0, no_conv: 0, no_revert: 0 },
  S2b: { parent: [1, 1, 1], pincer: [0, 0, 0], liquid: [0, 0, 0], cannibal: [0, 1, 0], takeover: 0, no_conv: 0, no_revert: 0 },
  S2c: { parent: [1, 1, 1], pincer: [0, 0, 0], liquid: [0, 1, 0], cannibal: [0, 0, 0], takeover: 0, no_conv: 0, no_revert: 0 },
  S2:  { parent: [1, 1, 1], pincer: [0, 0, 1], liquid: [0, 1, 0], cannibal: [0, 1, 0], takeover: 0, no_conv: 0, no_revert: 0 },
};

function makeRng(seed) {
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

class Ladder {
  // opts: L, seed, density (0.4), allY, sw (switch object), w, dice, clock ('coin'|'period'|'generational'), genTick ('coin'|'period'), alpha, K, beta, board (optional Uint8Array)
  constructor(o = {}) {
    this.L = o.L || 128; this.N = this.L * this.L;
    this.rng = makeRng(o.seed == null ? 1 : o.seed);
    this.sw = JSON.parse(JSON.stringify(o.sw || STAGES.L2));
    this.w = (o.w || [1 / 3, 1 / 3, 1 / 3]).slice();
    this.base = o.base === 'lv' ? 'lv' : 'life';
    this.dice = o.dice !== false; this.clock = o.clock || 'coin'; this.alpha = o.alpha == null ? 1 : o.alpha;
    this.g = new Uint8Array(this.N); this.nx = new Uint8Array(this.N); this.flag = new Uint8Array(this.N);
    if (o.board) this.g.set(o.board);
    else {
      const dens = this.base === 'lv' ? 1 : o.density == null ? 0.4 : o.density;
      for (let i = 0; i < this.N; i++) {
        if (this.rng() < dens) this.g[i] = o.allY ? 1 : 1 + Math.min(2, Math.floor(this.rng() * 3));
      }
    }
    this.phase = new Float64Array(this.N);
    for (let i = 0; i < this.N; i++) this.phase[i] = this.rng();
    this.steps = 0; this.changed = 0; this.updates = 0;
    // neighbour offsets in the engine's order: N, S, W, E, NW, SE, NE, SW (opposite pairs 0-1, 2-3, 4-5, 6-7)
    this.DX = [0, 0, -1, 1, -1, 1, 1, -1]; this.DY = [-1, 1, 0, 0, -1, 1, -1, 1];
    // generational clock (lifecid generation engine): coin or period ticks (genTick), lag bound K (Infinity = never wait),
    // premature-read probability beta. K = Infinity with beta = 1 gives the coin clock's result, more slowly.
    this.K = o.K == null ? Infinity : o.K; this.beta = o.beta == null ? 1 : o.beta; this.genTick = o.genTick || 'coin';
    this.gen = null; this.gen2 = null; this.hist = null; this._genOn = false;
    this.idle = 0; this.pre = 0; this.stale = 0; this.ahead = 0; this.genMin = 0; this.genMax = 0;
    this._nb = new Int32Array(8); this._cnt = new Int32Array(7); this._m = [0, 0, 0]; this._cand = [0, 0, 0];
    this._v = new Uint8Array(25); this._vf = new Uint8Array(25);
    this.VNB = [];   // neighbour indices inside the 5 x 5 view, for its inner 3 x 3
    for (let p = 0; p < 25; p++) {
      const py = (p / 5) | 0, px = p % 5;
      this.VNB.push(INNER.includes(p) ? Int32Array.from({ length: 8 }, (_, k) => (py + this.DY[k]) * 5 + px + this.DX[k]) : null);
    }
  }
  attackP() {   // index = attacker family
    const w = this.w, m = Math.max(w[0], w[1], w[2]);
    if (!this.dice) return [0, 1, 2].map(a => w[a] > w[PREY(a)] ? 1 : 0);
    return [0, 1, 2].map(a => m > 0 ? w[a] / m : 0);
  }
  cannibalP(f) { return this.dice ? ramp(this.w[f]) : (ramp(this.w[f]) > 0 ? 1 : 0); }
  step() {
    const L = this.L, g = this.g, nx = this.nx, fl = this.flag, rng = this.rng;
    const DX = this.DX, DY = this.DY, nb = this._nb;
    // coin and period clocks: every read is the newest state of the 3 x 3 neighbourhood (plain alpha-asynchrony).
    // The generational clock (coin ticks plus generations, beta and K) is the only one that reads the 5 x 5 block.
    const fast = this.clock !== 'generational' && !this.forceGen;
    if (fast) this._genOn = false;
    else if (!this._genOn) this.resetGenerations();
    if (fast) for (let y = 0; y < L; y++) for (let x = 0; x < L; x++) {   // product survival flags from the board
      const i = y * L + x;
      if (!IS_PROD[g[i]]) { fl[i] = 0; continue; }
      for (let k = 0; k < 8; k++) nb[k] = ((y + DY[k] + L) % L) * L + (x + DX[k] + L) % L;
      fl[i] = this._flag(g, nb, g[i]);
    }
    const pa = this.attackP(), pc = [0, 1, 2].map(f => this.cannibalP(f));
    // ticks: the period clock, or the generational clock on period ticks (genTick); otherwise a coin
    const periodic = this.clock === 'period' || (this.clock === 'generational' && this.genTick === 'period');
    const gen = this.gen, gen2 = this.gen2, hist = this.hist, K = this.K, beta = this.beta;
    const v = this._v, vf = this._vf, VNB = this.VNB, nb12 = VNB[12];
    let changed = 0, updates = 0, idle = 0, pre = 0, stale = 0, ahead = 0;
    for (let y = 0; y < L; y++) for (let x = 0; x < L; x++) {
      const i = y * L + x, s = g[i], gc = fast ? 0 : gen[i];
      // clock (drawn first, as r0)
      let sel;
      if (periodic) { let ph = this.phase[i] + this.alpha; sel = ph >= 1; if (sel) ph -= 1; this.phase[i] = ph; }
      else sel = this.alpha >= 1 || rng() < this.alpha;
      if (!fast) gen2[i] = gc;
      if (!sel) { nx[i] = s; continue; }
      let q;
      if (fast) {
        for (let k = 0; k < 8; k++) nb[k] = ((y + DY[k] + L) % L) * L + (x + DX[k] + L) % L;
        q = this._rule(g, fl, nb, s, fl[i], pa, pc);
      } else {
        // generation engine (lifecid generation.rs): read the 24 other cells of the 5 x 5 block at generation gc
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
        for (const p of INNER) vf[p] = IS_PROD[v[p]] ? this._flag(v, VNB[p], v[p]) : 0;
        q = this._rule(v, vf, nb12, s, vf[12], pa, pc);
      }
      updates++;
      nx[i] = q;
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
  // survival flag of a product in state s whose neighbours are A[nb[0..7]]
  _flag(A, nb, s) {
    const f = FAM[s], pr = PREY(f), liq = this.sw.liquid[f] && this.w[f] > 1 / 3;
    let own = 0, kill = 0;
    for (let k = 0; k < 8; k++) { const t = A[nb[k]]; if (t) { if (FAM[t] === f) own++; else if (FAM[t] === pr) kill++; } }
    return own >= (liq ? 2 : 1) && own <= (liq ? 3 : 4) && kill < 2 ? 1 : 0;
  }
  // the rule for one cell: A = states, F = product flags, nb = its 8 neighbours' indices into A (engine order),
  // s = its state, selfFl = its own flag
  _rule(A, F, nb, s, selfFl, pa, pc) {
    const sw = this.sw, w = this.w, dice = this.dice, rng = this.rng, cnt = this._cnt, m = this._m, cand = this._cand;
    cnt.fill(0);
    for (let k = 0; k < 8; k++) cnt[A[nb[k]]]++;
    const live = 8 - cnt[0];
    let q;
    if (this.base === 'lv' && s !== EMPTY) {
      const f = FAM[s];
      if (IS_PROD[s]) {
        const rv = PRODUCT(PRED(f));
        let hit = false;
        if (!sw.no_revert) for (let k = 0; k < 8; k++) if (A[nb[k]] === rv && F[nb[k]]) { hit = true; break; }
        q = hit || !selfFl ? PARENT(f) : s;
      } else {
        const a = PRED(f), own = PRODUCT(f), pa_ = PARENT(a);
        let nc = 0;
        const cond = sw.pincer[a]
          ? (A[nb[0]] === pa_ && A[nb[1]] === pa_) || (A[nb[2]] === pa_ && A[nb[3]] === pa_) ||
            (A[nb[4]] === pa_ && A[nb[5]] === pa_) || (A[nb[6]] === pa_ && A[nb[7]] === pa_)
          : cnt[pa_] >= 3;
        if (cond && (dice ? rng() < pa[a] : w[a] > w[f] + 1e-12)) cand[nc++] = sw.takeover ? pa_ : PRODUCT(a);
        if (!sw.no_conv) {
          const cp = PRODUCT(PREY(f));
          for (let k = 0; k < 8; k++) if (A[nb[k]] === cp && F[nb[k]]) { cand[nc++] = cp; break; }
        }
        if (sw.cannibal[f] && (dice ? ramp(w[f]) > 0 : w[f] > 1 / 3 + 1e-12)) {
          let has = false;
          for (let k = 0; k < 8; k++) if (A[nb[k]] === own && F[nb[k]]) { has = true; break; }
          if (has && (!dice || rng() < ramp(w[f]))) cand[nc++] = own;
        }
        if (nc === 0) q = s;
        else if (nc === 1) q = cand[0];
        else if (dice) q = cand[Math.min(nc - 1, Math.floor(rng() * nc))];
        else {
          let top = -1, nt = 0, pick = s;
          for (let k = 0; k < nc; k++) { const wf = w[FAM[cand[k]]]; if (wf > top + 1e-12) { top = wf; nt = 1; pick = cand[k]; } else if (wf > top - 1e-12) nt++; }
          q = nt === 1 ? pick : s;
        }
      }
    } else if (s === EMPTY) {
      q = EMPTY;
      if (live === 3) {
        let n = 0;
        for (let f = 0; f < 3; f++) { m[f] = cnt[PARENT(f)] + (sw.parent[f] ? cnt[PRODUCT(f)] : 0); n += m[f]; }
        if (n > 0) {
          let best = 0;
          for (let f = 0; f < 3; f++) if (m[f] > 0 && m[f] * w[f] > best) best = m[f] * w[f];
          if (best > 0) {
            let nw = 0;
            for (let f = 0; f < 3; f++) if (m[f] > 0 && m[f] * w[f] > best - 1e-12) cand[nw++] = f;
            if (nw === 1) q = PARENT(cand[0]);
            else if (dice) q = PARENT(cand[Math.min(nw - 1, Math.floor(rng() * nw))]);
          } else {
            let maj = -1;
            for (let f = 0; f < 3; f++) if (m[f] >= 2) maj = f;
            if (maj >= 0) q = PARENT(maj);
            else if (dice) {   // uniform pick among the counted parent neighbours
              let r = Math.floor(rng() * n);
              for (let f = 0; f < 3; f++) { if (r < m[f]) { q = PARENT(f); break; } r -= m[f]; }
            }
          }
        }
      }
    } else if (IS_PROD[s]) {
      const f = FAM[s], rv = PRODUCT(PRED(f));
      let revert = false;
      if (!sw.no_revert) for (let k = 0; k < 8; k++) if (A[nb[k]] === rv && F[nb[k]]) { revert = true; break; }
      q = revert ? PARENT(f) : selfFl ? s : EMPTY;
    } else {
      const f = FAM[s], a = PRED(f), own = PRODUCT(f);
      const p = (live === 2 || live === 3 || (live === 4 && cnt[own] > 0)) ? s : EMPTY;
      let nc = 0;
      // attack
      let cond;
      if (sw.pincer[a]) {
        const pa_ = PARENT(a);
        cond = (A[nb[0]] === pa_ && A[nb[1]] === pa_) || (A[nb[2]] === pa_ && A[nb[3]] === pa_) ||
               (A[nb[4]] === pa_ && A[nb[5]] === pa_) || (A[nb[6]] === pa_ && A[nb[7]] === pa_);
      } else cond = cnt[PARENT(a)] >= 3;
      if (cond && (dice ? rng() < pa[a] : pa[a] > 0)) cand[nc++] = sw.takeover ? PARENT(a) : PRODUCT(a);
      // conversion
      if (!sw.no_conv) {
        const cp = PRODUCT(PREY(f));
        for (let k = 0; k < 8; k++) if (A[nb[k]] === cp && F[nb[k]]) { cand[nc++] = cp; break; }
      }
      // cannibalism
      if (sw.cannibal[f]) {
        let has = false;
        for (let k = 0; k < 8; k++) if (A[nb[k]] === own && F[nb[k]]) { has = true; break; }
        if (has && (dice ? rng() < pc[f] : pc[f] > 0)) cand[nc++] = own;
      }
      if (nc === 0) q = p;
      else if (nc === 1) q = cand[0];
      else if (dice) q = cand[Math.min(nc - 1, Math.floor(rng() * nc))];
      else {
        let top = -1, nb_ = 0, pick = p;
        for (let k = 0; k < nc; k++) { const wf = w[FAM[cand[k]]]; if (wf > top + 1e-12) { top = wf; nb_ = 1; pick = cand[k]; } else if (wf > top - 1e-12) nb_++; }
        q = nb_ === 1 ? pick : p;
      }
    }
    return q;
  }
  counts() { const c = new Array(7).fill(0); for (let i = 0; i < this.N; i++) c[this.g[i]]++; return c; }
}

const lib = { Ladder, STAGES, LV_STAGES, NAMES, FAM, PARENT, PRODUCT, PREY, PRED, ramp, makeRng };
if (typeof module !== 'undefined') module.exports = lib;
if (typeof window !== 'undefined') window.LadderLib = lib;
})();
