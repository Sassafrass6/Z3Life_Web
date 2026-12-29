// Generic CA engine for the site's "Generic CA" page: rules we did not design.
//
// Models
//   life  Conway's Life, B3/S23, 8 neighbours.  States 0 dead, 1 alive.
//   lv    Lotka-Volterra rock-paper-scissors: predation X + Y -> X + X at rate sigma (X beats Y).
//   ml    May-Leonard: selection X + Y -> X + 0 at rate sigma, reproduction X + 0 -> X + X at rate mu.
//   lv, ml: states 0 empty, 1 A, 2 B, 3 C (A beats B, B beats C, C beats A); 4 von Neumann neighbours;
//   mobility X + Y -> Y + X at rate eps on a random domino tiling.  The coin clock reproduces
//   sims/rps/web/rps.js exactly (same seed, same draws).
//
// Clocks (shared with the Z3 Life page)
//   coin          each cell updates with probability alpha, fresh every step
//   period        each cell adds alpha to its own phase every step and updates when it passes a whole number
//   generational  ticks from a coin or a period clock (genTick), plus the lifecid generation engine: every cell
//                 counts its updates (generation g) and reads its neighbours at g.  A neighbour that is ahead gives
//                 its newest state with probability beta, otherwise its state at g; a neighbour that is behind gives
//                 its newest state if it is at most K - 1 generations behind, otherwise the cell waits.
//                 Life reads its 8 neighbours, lv/ml their 4.  Mobility is off on this clock (a swap would mix
//                 two cells' generations), so Lambda = sigma (+ mu).
// Life has two rates: a dead cell's clock runs at aB and a live cell's at aD, on every clock. On the coin clock
// that is: a birth happens with probability aB, a death with aD. aB = aD = alpha is the one-rate clock.
// Every step reads the board as it stood at the start of the step.

(function () {
'use strict';

const HIST = 16, HR = HIST + 1;   // generations of history readable, kept in a ring of HIST + 1
const EMPTY = 0;
const beats = (x, y) => x !== 0 && y === (x % 3) + 1;   // x beats y

function makeRng(seed) {   // sfc32, floats in [0, 1)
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

class Generic {
  // opts: model, L (even), seed, density (life), empty (lv, ml), sigma, mu, eps,
  //       clock ('coin'|'period'|'generational'), genTick ('coin'|'period'), alpha, beta, K,
//       aB, aD (life only: the clock rate of a dead / a live cell; both default to alpha)
  constructor(o = {}) {
    this.model = o.model || 'life';
    this.L = o.L || 128; this.N = this.L * this.L;
    if (this.L % 2) throw new Error('L must be even');
    this.clock = o.clock || 'coin'; this.genTick = o.genTick || 'coin';
    this.alpha = o.alpha ?? 1; this.beta = o.beta ?? 1; this.K = o.K ?? Infinity;
    this.aB = o.aB ?? this.alpha; this.aD = o.aD ?? this.alpha;
    this.sigma = o.sigma ?? 1; this.mu = o.mu ?? 1; this.eps = o.eps ?? 0;
    const seed = o.seed ?? 1;
    this.rand = makeRng(seed);
    this.g = new Uint8Array(this.N); this.nx = new Uint8Array(this.N);
    if (o.board) this.g.set(o.board);
    else if (this.model === 'life') {
      const dens = o.density ?? 0.3;
      for (let i = 0; i < this.N; i++) this.g[i] = this.rand() < dens ? 1 : 0;
    } else {
      const ef = o.empty ?? (this.model === 'ml' ? 0.25 : 0);
      for (let i = 0; i < this.N; i++) this.g[i] = this.rand() < ef ? EMPTY : 1 + Math.floor(this.rand() * 3);
    }
    // phases come from their own generator, so the coin clock's draws match rps.js
    const pr = makeRng((seed ^ 0x51ed270b) >>> 0);
    this.phase = new Float64Array(this.N);
    for (let i = 0; i < this.N; i++) this.phase[i] = pr();
    this.ticked = new Uint8Array(this.N);
    this.gen = null; this.gen2 = null; this.hist = null; this._genOn = false;
    this.steps = 0; this.time = 0; this.sweeps = 0;
    this.events = { react: 0, swap: 0 };   // life: react = births, swap = deaths
    this.updates = 0; this.changed = 0;
    this.idle = 0; this.pre = 0; this.stale = 0; this.genMin = 0; this.genMax = 0;
  }
  generational() { return this.clock === 'generational'; }
  mobility() { return this.model !== 'life' && this.eps > 0 && !this.generational(); }
  lambda() {
    if (this.model === 'life') return 1;
    return this.sigma + (this.model === 'ml' ? this.mu : 0) + (this.mobility() ? 2 * this.eps : 0);
  }
  resetGenerations() {
    if (!this.gen) { this.gen = new Uint32Array(this.N); this.gen2 = new Uint32Array(this.N); this.hist = new Uint8Array(this.N * HR); }
    this.gen.fill(0); this.gen2.fill(0);
    for (let i = 0; i < this.N; i++) this.hist[i * HR] = this.g[i];
    this._genOn = true;
  }
  // does cell i tick this step? a is its clock rate (alpha, or for life aB / aD)
  _tick(i, periodic, a = this.alpha) {
    if (periodic) {
      let ph = this.phase[i] + a;
      const sel = ph >= 1; if (sel) ph -= 1;
      this.phase[i] = ph; return sel;
    }
    return a >= 1 || this.rand() < a;
  }
  // generational read of neighbour j by a cell at generation gc; sets this._blk, counts into this._c
  _read(j, gc) {
    const gj = this.gen[j];
    if (gj > gc) {
      if (this.beta >= 1 || (this.beta > 0 && this.rand() < this.beta)) { this._c.pre++; return this.g[j]; }
      return this.hist[j * HR + Math.max(gc, gj - (HIST - 1)) % HR];
    }
    if (gj < gc) { this._c.stale++; if (gc - gj > this.K - 1) this._blk = true; }
    return this.g[j];
  }
  step() {
    const gen = this.generational();
    if (!gen) this._genOn = false;
    else if (!this._genOn) this.resetGenerations();
    this._c = { pre: 0, stale: 0, idle: 0 };
    if (this.model === 'life') this._life(gen); else this._rps(gen);
    if (gen) {
      const t = this.gen; this.gen = this.gen2; this.gen2 = t;
      let mn = Infinity, mx = 0;
      for (let i = 0; i < this.N; i++) { const v = this.gen[i]; if (v < mn) mn = v; if (v > mx) mx = v; }
      this.genMin = mn; this.genMax = mx;
    } else { this.genMin = 0; this.genMax = 0; }
    this.idle = this._c.idle; this.pre = this._c.pre; this.stale = this._c.stale;
    this.steps++;
  }
  _advance(i, gc, q) { this.gen2[i] = gc + 1; this.hist[i * HR + (gc + 1) % HR] = q; }

  _life(gen) {
    const L = this.L, g = this.g, nx = this.nx;
    const periodic = gen ? this.genTick === 'period' : this.clock === 'period';
    let births = 0, deaths = 0, updates = 0;
    for (let y = 0; y < L; y++) {
      const ym = ((y - 1 + L) % L) * L, y0 = y * L, yp = ((y + 1) % L) * L;
      for (let x = 0; x < L; x++) {
        const xm = (x - 1 + L) % L, xp = (x + 1) % L, i = y0 + x, s = g[i];
        const a = s ? this.aD : this.aB;   // a dead cell's clock runs at aB, a live cell's at aD
        let q = s;
        if (!gen) {
          const n = g[ym + xm] + g[ym + x] + g[ym + xp] + g[y0 + xm] + g[y0 + xp] + g[yp + xm] + g[yp + x] + g[yp + xp];
          const want = s ? (n === 2 || n === 3 ? 1 : 0) : (n === 3 ? 1 : 0);
          // coin: only a cell whose outcome differs needs its coin; period: every phase advances
          if (periodic) { if (this._tick(i, true, a)) { updates++; q = want; } }
          else if (want !== s && this._tick(i, false, a)) q = want;
        } else {
          const gc = this.gen[i];
          this.gen2[i] = gc;
          if (!this._tick(i, periodic, a)) { nx[i] = s; continue; }
          this._blk = false;
          const n = this._read(ym + xm, gc) + this._read(ym + x, gc) + this._read(ym + xp, gc) + this._read(y0 + xm, gc) +
                    this._read(y0 + xp, gc) + this._read(yp + xm, gc) + this._read(yp + x, gc) + this._read(yp + xp, gc);
          if (this._blk) { this._c.idle++; nx[i] = s; continue; }
          q = s ? (n === 2 || n === 3 ? 1 : 0) : (n === 3 ? 1 : 0);
          updates++;
          this._advance(i, gc, q);
        }
        nx[i] = q;
        if (q !== s) { if (q) births++; else deaths++; }
      }
    }
    this.g = nx; this.nx = g;
    this.events.react += births; this.events.swap += deaths;
    // coin: only cells whose outcome differs draw a coin, so the number of updated cells is not defined
    this.updates = gen || periodic ? updates : null; this.changed = births + deaths;
    this.time += 1; this.sweeps += (this.aB + this.aD) / 2;
  }

  _rps(gen) {
    const L = this.L, g = this.g, nx = this.nx, rand = this.rand;
    const lam = this.lambda();
    if (!(lam > 0)) { nx.set(g); this.g = nx; this.nx = g; this.updates = 0; this.changed = 0; return; }
    const LV = this.model === 'lv', alpha = this.alpha;
    const pS = this.sigma / lam, pR = pS + (LV ? 0 : this.mu / lam);
    const periodic = gen ? this.genTick === 'period' : this.clock === 'period';
    const tk = this.ticked;
    let react = 0, swap = 0, updates = 0;
    const v = [0, 0, 0, 0];
    nx.set(g);
    for (let y = 0; y < L; y++) {
      const up = ((y + L - 1) % L) * L, dn = ((y + 1) % L) * L, row = y * L;
      for (let x = 0; x < L; x++) {
        const i = row + x;
        let gc = 0;
        if (gen) { gc = this.gen[i]; this.gen2[i] = gc; }
        const sel = periodic ? this._tick(i, true) : rand() < alpha;   // always one draw, as rps.js
        tk[i] = sel ? 1 : 0;
        if (!sel) continue;
        const jE = row + (x + 1) % L, jW = row + (x + L - 1) % L, jN = up + x, jS = dn + x;
        if (gen) {
          this._blk = false;
          v[0] = this._read(jE, gc); v[1] = this._read(jW, gc); v[2] = this._read(jN, gc); v[3] = this._read(jS, gc);
          if (this._blk) { this._c.idle++; continue; }
        }
        updates++;
        const d = (rand() * 4) | 0;
        const u = rand();
        let q = g[i];
        if (u < pR) {
          const s = g[i], t = gen ? v[d] : g[d === 0 ? jE : d === 1 ? jW : d === 2 ? jN : jS];
          if (u < pS) { if (beats(t, s)) { q = LV ? t : EMPTY; react++; } }
          else if (s === EMPTY && t !== EMPTY) { q = t; react++; }
        }
        nx[i] = q;
        if (gen) this._advance(i, gc, q);
      }
    }
    // mobility on one random domino tiling (coin: a domino is picked with probability alpha; period: when its
    // first cell ticked this step)
    if (this.mobility()) {
      const pE = 2 * this.eps / lam;
      const k = (rand() * 4) | 0, horiz = k < 2, off = k & 1;
      for (let y = 0; y < L; y++) {
        for (let x = 0; x < L; x++) {
          let i, j;
          if (horiz) { if (((x - off) & 1) !== 0) continue; i = y * L + x; j = y * L + (x + 1) % L; }
          else { if (((y - off) & 1) !== 0) continue; i = y * L + x; j = ((y + 1) % L) * L + x; }
          if (periodic) { if (!tk[i] || rand() >= pE) continue; }
          else if (rand() >= alpha || rand() >= pE) continue;
          const t = nx[i]; nx[i] = nx[j]; nx[j] = t; swap++;
        }
      }
    }
    let changed = 0;
    for (let i = 0; i < this.N; i++) if (nx[i] !== g[i]) changed++;
    this.g = nx; this.nx = g;
    this.events.react += react; this.events.swap += swap;
    this.updates = updates; this.changed = changed;
    this.sweeps += alpha; this.time += alpha / lam;
  }
  counts() {
    const c = [0, 0, 0, 0];
    for (let i = 0; i < this.N; i++) c[this.g[i]]++;
    return this.model === 'life' ? [c[0], c[1]] : c;
  }
}

const api = { Generic, makeRng, beats };
if (typeof module !== 'undefined') module.exports = api;
if (typeof window !== 'undefined') window.GenericLib = api;
})();
