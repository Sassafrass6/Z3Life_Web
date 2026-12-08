'use strict';

// Cell values
const EMPTY = 0, A = 1, B = 2, C = 3;
const O = 4, P = 5, G = 6;   // v5 product types
const NTYPES = 7;            // number of cell values, including EMPTY
const SEEDS = 3;   // variant id for Seeds-Life (single species; live cells are stored as 1)
const V3 = 4;      // variant id for v3: inherited species, weighted attacks
const V40 = 5;     // v4.0: v2 + (A kills B, loose pincer)
const V41 = 6;     // v4.1: v3 + (A kills B, loose pincer)
const V5 = 7;      // v5: v4.1 + product types G, P, O
const V51 = 8;     // v5.1: v5 + births steered by the weights
const V52 = 9;     // v5.2: v5.1 + plain pincer (two opposite C, no FRESH_C)
const V53 = 10;    // v5.3:   v5.2 + A (yellow) decay
const V532 = 11;   // v5.3.2: v5.2 + C (red) decay
const V6 = 12;     // v6: v5.3 (yellow decay) + squeezed triangle picker
const V54 = 13;    // v5.4: v5.2 + A, B and C all decay at the same rate
const V55 = 14;    // v5.5: v5.4 + encirclement (an original whose live neighbours are all one product it can become, becomes it)
const V56 = 15;    // v5.6: v5.4 + encirclement for A only
const V57 = 16;    // v5.7: v5.2 + an A whose live neighbours are all G becomes G (priority)
const V7 = 17;     // v7: v5.2 + family roles: A+G decay, B+P liquid (cannibal P), parent-product support
const V71 = 18;    // v7.1: v7 with roles that depend on the triangle position
const V72 = 19;    // v7.2: v7.1 + an A whose live neighbours are all G becomes G (green crystals)
const V73 = 20;    // v7.3: v7.1, but only A decays (G does not)
const V74 = 21;    // v7.4: v7.3, but G no longer counts as an A parent in births
const V8 = 22;     // v8 symmetry lab: v7.4 with its five family-specific rules as per-family switches (state.lab)
const V9 = 23;     // v9: v8 rules unchanged + a choice of colour palette (soft by default)
const V10 = 24;    // v10: v9 + certain attacks: a selected cell that qualifies for an attack or cannibalism always takes it
const V11 = 25;    // v11: v9, but alpha gates only births; every other rule acts on every cell every step
const V12 = 26;    // v12: v7.4 with no rolls except alpha (selection) and decay; every other choice is a weight vote, a tie means no action
const isLab = v => v >= V8 && v <= V11;   // v8-v11 share the lab rules
const hasPalette = v => v >= V9 && v <= V11;   // palette menu (soft by default)
const birthOnlyAlpha = v => v === V11;          // alpha is the birth probability, not the update probability
const certainAttacks = v => v === V10;                 // no second draw for attacks or cannibalism
// v12: each roll other than alpha and decay has a switch (state.rolls). Off: the choice is a
// weight vote and a tie means no action. On: it rolls exactly as in v7.4.
const fixed = key => state.variant === V12 && !state.rolls[key];
const isV5 = v => v >= V5 && v <= V12;    // v5.x, v6, v7.x and v8 share all product rules
const plainPincerRule = v => v >= V52 && v <= V12;   // no FRESH_C
const weightedBirthRule = v => v >= V51 && v <= V12;
const v7Rules = v => v === V7 || v === V71 || v === V72 || v === V73 || v === V74 || v === V12;   // family roles (decay, cannibal, parent-product support)
const scaledRoles = v => v === V71 || v === V72 || v === V73 || v === V74 || v === V12;   // v7.1-v7.4: roles vary across the triangle
const greenDecays = v => v === V7 || v === V71 || v === V72;            // v7.3/v7.4: G does not decay
const greenNoVote = v => v === V74 || v === V12;   // v7.4: G is live for the birth count but never a parent
// v7.1 ramp: 0 when w <= 1/3 (the centre value), rising linearly to 1 at the family's corner
const ramp = w => Math.min(1, Math.max(0, (w - 1 / 3) / (2 / 3)));
// v7.1: whether P is in its liquid (2-3) regime: always in v7, only where w_B > 1/3 in v7.1
const pLiquid = () => state.variant === V7 || (scaledRoles(state.variant) && state.w[B] > 1 / 3);
// Decay rate for the current rule: v7.1 scales A+G decay down toward corner A
const decayRate = () => scaledRoles(state.variant) ? state.decay * (1 - ramp(state.w[A])) : state.decay;
// v7 constants
const OWN_PRODUCT = [0, G, P, O];      // for s = A, B, C: its own product (A+G, B+P, C+O)
const V7_P_LO = 2, V7_P_HI = 3;        // v7: P survives like Life (2-3 B-or-P neighbours) so it stays liquid
// Does original species s decay under rule v?
const allDecay = v => v === V54 || v === V55 || v === V56;
const decays = (v, s) => allDecay(v) || ((v === V53 || v === V6 || v7Rules(v)) && s === A) || (v === V532 && s === C);
const hasDecay = v => v === V53 || v === V532 || v === V6 || v7Rules(v) || allDecay(v) ||
  (isLab(v) && state.lab.decay.some(Boolean));
// ---------- v8 symmetry lab ----------
// Families are indexed f = 0, 1, 2 for A+G, B+P, C+O. Each row of state.lab is one
// rule that v7.4 applies to only some families; in v8 every family has its own switch.
const LAB_SP = [A, B, C];      // family f's original
const LAB_PROD = [G, P, O];    // family f's product
const LAB_ATTACKER = [0, C, A, B];   // for s = A, B, C: the species that attacks it (C pincers A, A attacks B, B attacks C)
const LAB_ROWS = ['parent', 'pincer', 'liquid', 'cannibal', 'decay'];
const LAB_PRESETS = {
  core: { parent: [true, true, true],  pincer: [false, false, false], liquid: [false, false, false], cannibal: [false, false, false], decay: [false, false, false] },
  v73:  { parent: [true, true, true],  pincer: [false, false, true],  liquid: [false, true, false],  cannibal: [false, true, false],  decay: [true, false, false] },
  v74:  { parent: [false, true, true], pincer: [false, false, true],  liquid: [false, true, false],  cannibal: [false, true, false],  decay: [true, false, false] },
};
const labCopy = t => Object.fromEntries(LAB_ROWS.map(r => [r, t[r].slice()]));
// Plain pincer by any attacker species: two opposite neighbours on one axis are both `sp`
function pincerBy(cur, sp) {
  for (let k = 0; k < 8; k += 2) if (cur[nb[k]] === sp && cur[nb[k + 1]] === sp) return true;
  return false;
}
// Does the encirclement rule apply to original species s under rule v?
const encircles = (v, s) => v === V55 || (v === V56 && s === A);

// ---------- Seeded starts, matching the Rust simulator (sims/lifecid) ----------
// v5::init_grid: cell i draws philox4x32-10([i, T_INIT, STREAM, 0], key) with
// key = key_of(splitmix64(0x7635_0000_0000 + seed)); it is live if r0 < round(density * 2^32),
// and then its species is A + floor(3 * r1 / 2^32).
function mulhilo32(a, b) {   // 32 x 32 -> [hi, lo], exact in doubles
  const al = a & 0xffff, ah = a >>> 16, bl = b & 0xffff, bh = b >>> 16;
  const ll = al * bl, lh = al * bh, hl = ah * bl;
  const mid = (ll >>> 16) + (lh & 0xffff) + (hl & 0xffff);
  return [(ah * bh + (lh >>> 16) + (hl >>> 16) + Math.floor(mid / 65536)) >>> 0, Math.imul(a, b) >>> 0];
}
function philox4x32(ctr, key) {
  let [c0, c1, c2, c3] = ctr, [k0, k1] = key;
  for (let r = 0; r < 10; r++) {
    const [h0, l0] = mulhilo32(0xD2511F53, c0), [h1, l1] = mulhilo32(0xCD9E8D57, c2);
    [c0, c1, c2, c3] = [(h1 ^ c1 ^ k0) >>> 0, l1, (h0 ^ c3 ^ k1) >>> 0, l0];
    k0 = (k0 + 0x9E3779B9) >>> 0; k1 = (k1 + 0xBB67AE85) >>> 0;
  }
  return [c0, c1, c2, c3];
}
function splitmix64(z) {   // BigInt in, BigInt out
  const M = (1n << 64n) - 1n;
  z = (z + 0x9E3779B97F4A7C15n) & M;
  z = ((z ^ (z >> 30n)) * 0xBF58476D1CE4E5B9n) & M;
  z = ((z ^ (z >> 27n)) * 0x94D049BB133111EBn) & M;
  return z ^ (z >> 31n);
}
function rustSeedKey(seed) {
  const z = splitmix64(0x763500000000n + BigInt(seed));
  return [Number(z & 0xFFFFFFFFn), Number(z >> 32n)];
}
function rustInitGrid(cells, density, seed) {
  const key = rustSeedKey(seed);
  const th = density >= 1 ? 2 ** 32 : Math.round(density * 2 ** 32);
  for (let i = 0; i < cells.length; i++) {
    const r = philox4x32([i, 0xFFFFFFFF, 0x56350000, 0], key);
    cells[i] = r[0] < th ? 1 + Math.floor(r[1] * 3 / 2 ** 32) : EMPTY;
  }
}
// mulberry32: the seeded generator the app (and tools/traj_run.js) use for the steps
function mulberry32(seed) {
  let s = seed | 0;
  return () => { s = s + 0x6D2B79F5 | 0; let t = Math.imul(s ^ s >>> 15, 1 | s); t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t; return ((t ^ t >>> 14) >>> 0) / 4294967296; };
}

// ---------- State ----------
const state = {
  rolls: { attack: false, cannibal: false, pick: false, tie: false, parent: false },   // v12 roll switches
  N: 128,
  cells: null,      // current grid (Uint8Array)
  next: null,       // scratch grid
  fresh: null,      // FRESH_C flags for current grid
  nextFresh: null,
  prodFlags: null,  // v5: per-cell product (G/P/O) status at the start of a step
  // v5 product options (adjustable in the panel)
  decay: 0.05,      // v5.3 / v5.3.2: chance an updating cell of the decaying species simply dies
  prodBirth: false, // can products be born from product parents? If not, a product
                    // parent counts as its own parent species (a G parent counts as A)
  prodLo: 1,        // a product survives with prodLo..prodHi neighbours of its parent or own type
  prodHi: 4,
  prodKill: 2,      // ...and dies with prodKill or more neighbours of its killers
  variant: 23,      // 2 = weighted births (spec v2), 1 = per-species Life (spec v1), SEEDS = Seeds-Life
  alpha: 0.65,
  seedsMix: 0.5,    // Seeds-Life: probability a cell uses Seeds (B2/S) instead of Life (B3/S23)
  w: [0, 1 / 3, 1 / 3, 1 / 3], // weights the rules use, indexed by species: w[A], w[B], w[C]
  pick: [1 / 3, 1 / 3, 1 / 3],  // where the triangle handle is (barycentric A, B, C)
  squeeze: 0.85,    // v6: picker filter exponent gamma (< 1 shrinks the near-equal region)
  running: false,
  speed: 30,        // steps per second
  density: 0.4,     // initial live fraction, split equally between A, B, C
  steps: 0,
  tau: 0,           // updates per cell = sum of alpha over steps
  seed: null,       // seed typed in the Seed box (null = draw one at each Reset)
  seedInUse: null,  // the seed the current run started from (null for Seeds-Life)
  lab: null,        // v8 switch table (set below to the symmetric core)
};
state.lab = labCopy(LAB_PRESETS.core);

// ---------- Rule ----------
// Species of a newborn under v2, drawn from the weights. A weight of exactly 0
// never produces that species.
function drawSpecies() {
  const r = Math.random(), w = state.w;
  if (r < w[A]) return A;
  if (w[C] === 0) return w[B] > 0 ? B : A;
  if (w[B] > 0 && r < w[A] + w[B]) return B;
  return C;
}

// v1 birth: each species S with exactly 3 neighbours of S is eligible, and
// succeeds with probability w_S / max(w). More than one success -> stays empty.
function birthV1(cnt) {
  const w = state.w, wmax = Math.max(w[A], w[B], w[C]);
  let born = EMPTY, successes = 0;
  for (let s = A; s <= C; s++) {
    if (cnt[s] === 3 && w[s] > 0 && Math.random() < w[s] / wmax) {
      born = s;
      successes++;
    }
  }
  return successes === 1 ? born : EMPTY;
}

// v3 birth: the newborn copies the majority of its three live parents. With
// three different parents, it copies one of them chosen uniformly at random
// (in v3/v4 that is a uniform pick of A, B or C; in v5 a parent may also be G).
function inheritSpecies(cnt, cur) {
  // v5 without product births: a product parent counts as its parent species
  const fold = isV5(state.variant) && !state.prodBirth;
  const noG = anyNoVote;
  if (noG) {
    // v7.4 (G) / v8 (switched-off families): those products are not parents;
    // with no other parent, nothing is born
    for (let t = O; t <= G; t++) if (noVote[t]) cnt[t] = 0;
    let any = 0;
    for (let s = 1; s < NTYPES; s++) any += cnt[s];
    if (!any) return EMPTY;
  }
  if (fold) for (let s = O; s <= G; s++) { cnt[PARENT[s]] += cnt[s]; cnt[s] = 0; }
  if (weightedBirthRule(state.variant)) {
    const t = weightedVote(cnt);
    if (t < 0) return EMPTY;   // v12: tied vote, no birth
    if (t) return t;   // 0 only if every parent type has weight 0: fall back to majority
  }
  for (let s = 1; s < NTYPES; s++) if (cnt[s] >= 2) return s;
  if (fixed('parent')) return EMPTY;   // v12: three different parents, no majority: a tie, no birth
  let npar = 0;
  for (let k = 0; k < 8; k++) { const v = cur[nb[k]]; if (v !== EMPTY && !noVote[v]) npar++; }
  let pick = Math.floor(Math.random() * npar);
  for (let k = 0; k < 8; k++) {
    const v = cur[nb[k]];
    if (v !== EMPTY && !noVote[v] && pick-- === 0) return fold && v > C ? PARENT[v] : v;
  }
  return EMPTY; // unreachable: called only with exactly 3 live neighbours
}

// v5.1 birth: each parent type scores (number of parents of that type) x
// (its weight; a product uses its parent's weight). The highest score wins,
// ties broken at random. With equal weights this is the ordinary majority rule.
function weightedVote(cnt) {
  const w = state.w, nr = fixed('tie');
  let best = 0, bestScore = 0, ties = 0;
  for (let t = 1; t < NTYPES; t++) {
    if (!cnt[t]) continue;
    const score = cnt[t] * w[t > C ? PARENT[t] : t];
    if (score > bestScore + 1e-12) { best = t; bestScore = score; ties = 1; }
    else if (score > 0 && Math.abs(score - bestScore) <= 1e-12) {
      if (nr) ties++;                                   // v12: counted, never drawn
      else if (Math.random() < 1 / ++ties) best = t;
    }
  }
  return nr && ties > 1 ? -1 : best;   // v12: -1 = tie at the top, no birth
}

// v3 attack probabilities p_S = w_S / max(w).
function attackProbs() {
  if (certainAttacks(state.variant)) return [1, 1, 1];   // v10: every qualifying attack lands
  if (fixed('attack')) {   // v12: an attack lands only if the attacker outweighs its victim (A>B, B>C, C>A)
    const w = state.w;
    return [+(w[A] > w[B]), +(w[B] > w[C]), +(w[C] > w[A])];
  }
  const w = state.w, m = Math.max(w[A], w[B], w[C]);
  return [w[A] / m, w[B] / m, w[C] / m];
}

// Pincer tests over the four axes through the cell. nb holds the neighbours
// in opposite pairs: (0,1) vertical, (2,3) horizontal, (4,5) diagonal, (6,7) anti-diagonal.
// Strict (v1-v3): both opposite neighbours just became C.
function strictPincer(fr) {
  return (fr[nb[0]] && fr[nb[1]]) || (fr[nb[2]] && fr[nb[3]]) ||
         (fr[nb[4]] && fr[nb[5]]) || (fr[nb[6]] && fr[nb[7]]);
}
// Plain (v5.2): both opposite neighbours are C, fresh or not. FRESH_C is never read.
function plainPincer(cur) {
  for (let k = 0; k < 8; k += 2) if (cur[nb[k]] === C && cur[nb[k + 1]] === C) return true;
  return false;
}
// Loose (v4): one opposite neighbour just became C and the other is any C.
function loosePincer(cur, fr) {
  for (let k = 0; k < 8; k += 2) {
    const a = nb[k], b = nb[k + 1];
    if ((fr[a] && cur[b] === C) || (fr[b] && cur[a] === C)) return true;
  }
  return false;
}

// ---------- v5 product types ----------
// Each of A, B, C has a product type, created when its attack lands:
//   A attacks B  -> the B becomes G      B attacks C -> the C becomes P
//   C attacks A (pincer) -> the A becomes O
// The three products follow the same rules, rotated around the cycle
// (A->B->C->A, G->P->O->G). For a product X with parent S:
//   survives only with prodLo..prodHi neighbours that are S or X (default 1-4),
//     AND fewer than prodKill neighbours of its killers (default 2)
//     (dies otherwise; ignores the Life body)
//   is born only if prodBirth is on; otherwise births are always A, B or C
//   if it survives, converts neighbours of its target species into X
//   if it survives, converts neighbours of its enemy product (the product that
//     kills it) back into that product's parent: G turns P back into B,
//     P turns O back into C, O turns G back into A
//   (products do not convert their own parent species)
const PARENT  = [0, 0, 0, 0, C, B, A];            // indexed by type: O<-C, P<-B, G<-A
const KILLERS = [null, null, null, null, [A, G], [C, O], [B, P]];
const TARGET  = [0, 0, 0, 0, B, A, C];            // O converts B, P converts A, G converts C
const REVERTER = [0, 0, 0, 0, P, G, O];           // product whose survivors revert this product: O<-P, P<-G, G<-O
const SURVIVOR_PRODUCT = [0, P, O, G];            // for s = A, B, C: the product whose survivors convert s
const ATTACK_PRODUCT = [0, O, G, P];              // for s = A, B, C: what s becomes when attacked
// v5.5 encirclement: the two products each original can become (by attack or by conversion)
const CAN_BECOME = [null, [O, P], [G, O], [P, G]]; // A -> O or P, B -> G or O, C -> P or G
const P_SURVIVES = 1;

// Status of every product cell, from the grid at the start of the step, so
// that neighbouring cells can read it.
const pcnt = new Int32Array(NTYPES);
const liquidProd = new Uint8Array(NTYPES);
function computeProductFlags(cur, flags, n) {
  const lo = state.prodLo, hi = state.prodHi, kill = state.prodKill;
  // Which products use Life's 2-3 survival range (stay liquid): P in v7, and in
  // v7.1-v7.4 where w_B > 1/3; in v8 each family's product per its 'liquid' switch
  liquidProd.fill(0);
  if (isLab(state.variant)) {
    for (let f = 0; f < 3; f++) if (state.lab.liquid[f] && state.w[LAB_SP[f]] > 1 / 3) liquidProd[LAB_PROD[f]] = 1;
  } else if (pLiquid()) liquidProd[P] = 1;
  flags.fill(0);
  for (let y = 0; y < n; y++) {
    const rowM = ((y - 1 + n) % n) * n, row0 = y * n, rowP = ((y + 1) % n) * n;
    for (let x = 0; x < n; x++) {
      const i = row0 + x, t = cur[i];
      if (t <= C) continue;
      const xm = x === 0 ? n - 1 : x - 1, xp = x === n - 1 ? 0 : x + 1;
      pcnt.fill(0);
      pcnt[cur[rowM + xm]]++; pcnt[cur[rowM + x]]++; pcnt[cur[rowM + xp]]++;
      pcnt[cur[row0 + xm]]++;                         pcnt[cur[row0 + xp]]++;
      pcnt[cur[rowP + xm]]++; pcnt[cur[rowP + x]]++; pcnt[cur[rowP + xp]]++;
      const par = PARENT[t], [k1, k2] = KILLERS[t];
      const own = pcnt[par] + pcnt[t], killers = pcnt[k1] + pcnt[k2];
      const l = liquidProd[t] ? V7_P_LO : lo, h = liquidProd[t] ? V7_P_HI : hi;
      flags[i] = own >= l && own <= h && killers < kill ? P_SURVIVES : 0;
    }
  }
}
function neighbourWith(cur, flags, type, bit) {
  for (let k = 0; k < 8; k++) {
    const j = nb[k];
    if (cur[j] === type && (flags[j] & bit)) return true;
  }
  return false;
}

// v5 proposal for one cell, replacing the attack step. p is the Life-body proposal.
const cand = new Int32Array(3);
function proposeV5(i, s, p, cur, fr, flags, pA, pB, pC) {
  if (s > C) {                                              // product cell
    // v7: G decays like A (the A+G family decays)
    if (s === G && greenDecays(state.variant) && Math.random() < decayRate()) return EMPTY;
    if (neighbourWith(cur, flags, REVERTER[s], P_SURVIVES)) return PARENT[s];  // reverted by its prey
    return (flags[i] & P_SURVIVES) ? s : EMPTY;
  }
  if (s === EMPTY) return p;
  if (isLab(state.variant)) return proposeLab(s, p, cur, flags, pA, pB, pC);
  // v5.7 (priority, before anything else): an A whose live neighbours (at least one)
  // are all G becomes G
  // (also v7.2, where it lets green crystals form)
  if ((state.variant === V57 || state.variant === V72) && s === A && cnt[G] > 0 && cnt[G] === 8 - cnt[EMPTY]) return G;
  // v5.3 / v6 (A), v5.3.2 (C), v5.4 (A, B and C): an updating cell of a decaying
  // species first dies with probability `decay`, overriding everything else
  if (decays(state.variant, s) && Math.random() < decayRate()) return EMPTY;
  // v5.5: every live neighbour (at least one) is the same product this cell can
  // become -> it becomes that product. Empty neighbours are ignored.
  if (encircles(state.variant, s)) {   // v5.5: A, B and C; v5.6: A only
    const live = 8 - cnt[EMPTY], [x1, x2] = CAN_BECOME[s];
    if (live > 0 && cnt[x1] === live) return x1;
    if (live > 0 && cnt[x2] === live) return x2;
  }
  // Every conversion this A/B/C cell qualifies for; one is picked at random.
  let k = 0;
  const nr = fixed('attack');   // v12: p is 0 or 1, never drawn
  if (s === B) { if (cnt[A] >= 3 && (pA >= 1 || (!nr && Math.random() < pA))) cand[k++] = G; }
  else if (s === C) { if (cnt[B] >= 3 && (pB >= 1 || (!nr && Math.random() < pB))) cand[k++] = P; }
  else if ((plainPincerRule(state.variant) ? plainPincer(cur) : loosePincer(cur, fr)) &&
           (pC >= 1 || (!nr && Math.random() < pC))) cand[k++] = O;
  if (neighbourWith(cur, flags, SURVIVOR_PRODUCT[s], P_SURVIVES)) cand[k++] = SURVIVOR_PRODUCT[s];
  // v7 cannibal: a surviving P converts a neighbouring B into P, with probability p_B
  // (v7.1: with probability ramp(w_B) instead, so only where w_B > 1/3)
  if (v7Rules(state.variant) && s === B && neighbourWith(cur, flags, P, P_SURVIVES)) {
    const c = fixed('cannibal') ? (ramp(state.w[B]) > 0 ? 1 : 0)   // v12: certain wherever w_B > 1/3
      : scaledRoles(state.variant) ? ramp(state.w[B]) : pB;
    if (c >= 1 || (c > 0 && Math.random() < c)) cand[k++] = P;
  }
  if (k === 0) return p;
  if (k > 1 && fixed('pick')) {   // v12: the candidate whose family weighs most wins; a tie means no conversion
    let best = -1, bw = -1, tie = false;
    for (let j = 0; j < k; j++) {
      const wj = state.w[PARENT[cand[j]]];
      if (wj > bw + 1e-12) { best = j; bw = wj; tie = false; }
      else if (Math.abs(wj - bw) <= 1e-12) tie = true;
    }
    return tie ? p : cand[best];
  }
  return cand[k === 1 ? 0 : Math.floor(Math.random() * k)];
}

// v8: the v7.4 proposal for an original s, with each family-specific rule read
// from the switch table. Random draws happen in the same order as in proposeV5
// (decay, attack, cannibalism, pick), so the v7.4 preset reproduces v7.4 exactly.
function proposeLab(s, p, cur, flags, pA, pB, pC) {
  const L = state.lab, w = state.w, f = s - 1;
  if (L.decay[f] && Math.random() < state.decay * (1 - ramp(w[s]))) return EMPTY;
  let k = 0;
  const a = LAB_ATTACKER[s], fa = a - 1, pa = a === A ? pA : a === B ? pB : pC;
  if ((L.pincer[fa] ? pincerBy(cur, a) : cnt[a] >= 3) && (pa >= 1 || Math.random() < pa)) cand[k++] = LAB_PROD[fa];
  if (neighbourWith(cur, flags, SURVIVOR_PRODUCT[s], P_SURVIVES)) cand[k++] = SURVIVOR_PRODUCT[s];
  if (L.cannibal[f] && neighbourWith(cur, flags, LAB_PROD[f], P_SURVIVES)) {
    // v10: certain wherever the rule is active (w_s > 1/3), no draw
    const c = certainAttacks(state.variant) ? (ramp(w[s]) > 0 ? 1 : 0) : ramp(w[s]);
    if (c >= 1 || (c > 0 && Math.random() < c)) cand[k++] = LAB_PROD[f];
  }
  if (k === 0) return p;
  return cand[k === 1 ? 0 : Math.floor(Math.random() * k)];
}

// One time step (spec section 5). Every count and the pincer test read the
// grid as it was at the start of the step; results go into separate arrays.
const cnt = new Int32Array(NTYPES);
const nb = new Int32Array(8);
// Products that do not count as parents in births this step (v7.4: G; v8: per switch)
const noVote = new Uint8Array(NTYPES);
let anyNoVote = false;
function step() {
  if (state.onStep) state.onStep();   // weight-path recorder / player (path.js), before the step
  if (state.variant === SEEDS) return stepSeedsLife();
  const n = state.N, cur = state.cells, nxt = state.next;
  const fr = state.fresh, nf = state.nextFresh;
  const variant = state.variant, alpha = state.alpha, v1 = variant === 1;
  const birthGate = birthOnlyAlpha(variant);
  const v5 = isV5(variant);
  // v3-style (inherited births, weighted attacks): v3, v4.1, v5
  const v3 = variant === V3 || variant === V41 || v5;
  // v4 changes (v4.0, v4.1): A kills B instead of converting it, and the
  // pincer needs only one fresh C opposite any C. (v5 handles attacks itself.)
  const v4 = variant === V40 || variant === V41;
  const pf = state.prodFlags;
  const noFresh = plainPincerRule(variant);   // v5.2 / v5.3 have no FRESH_C bookkeeping
  if (v5) computeProductFlags(cur, pf, n);
  noVote.fill(0);
  if (greenNoVote(variant)) noVote[G] = 1;
  if (isLab(variant)) for (let f = 0; f < 3; f++) if (!state.lab.parent[f]) noVote[LAB_PROD[f]] = 1;
  anyNoVote = noVote.some(Boolean);
  // Attack success probabilities: always 1 in v1/v2/v4.0; weighted in v3/v4.1.
  const [pA, pB, pC] = v3 ? attackProbs() : [1, 1, 1];
  const aHit = v4 ? EMPTY : A;

  for (let y = 0; y < n; y++) {
    const rowM = ((y - 1 + n) % n) * n, row0 = y * n, rowP = ((y + 1) % n) * n;
    for (let x = 0; x < n; x++) {
      const i = row0 + x;
      const s = cur[i];

      // 5.2: a cell not selected this step keeps its state. Its proposal would
      // be thrown away, so it is skipped rather than computed.
      // v11: no selection; every cell runs the rule every step and only births are gated by alpha (below).
      if (!birthGate && alpha < 1 && Math.random() >= alpha) {
        nxt[i] = s;
        nf[i] = 0;
        continue;
      }

      const xm = x === 0 ? n - 1 : x - 1, xp = x === n - 1 ? 0 : x + 1;
      // Order: N, S, W, E, NW, SE, NE, SW (opposite pairs adjacent for the pincer test)
      nb[0] = rowM + x;  nb[1] = rowP + x;
      nb[2] = row0 + xm; nb[3] = row0 + xp;
      nb[4] = rowM + xm; nb[5] = rowP + xp;
      nb[6] = rowM + xp; nb[7] = rowP + xm;

      cnt.fill(0);
      for (let k = 0; k < 8; k++) cnt[cur[nb[k]]]++;
      const live = 8 - cnt[EMPTY];

      // Step 1: Life body
      let p;
      if (v1) {
        if (s === EMPTY) p = birthV1(cnt);
        else p = (cnt[s] === 2 || cnt[s] === 3) ? s : EMPTY;
      } else {
        if (s === EMPTY) p = live === 3 ? (v3 ? inheritSpecies(cnt, cur) : drawSpecies()) : EMPTY;
        else if ((v7Rules(variant) || isLab(variant)) && s <= C && cnt[OWN_PRODUCT[s]] > 0)
          p = (live >= 2 && live <= 4) ? s : EMPTY;   // v7: next to its own product, survives on 2-4
        else p = (live === 2 || live === 3) ? s : EMPTY;
      }

      // Step 2: attacks, based on the cell's current species. In v3 each
      // succeeds with its probability (one draw; a cell faces at most one attack).
      if (v5) {
        p = proposeV5(i, s, p, cur, fr, pf, pA, pB, pC);
      } else if (s === B) {
        // A converts B (v1-v3) or kills B (v4)
        if (cnt[A] >= 3 && (pA >= 1 || Math.random() < pA)) p = aHit;
      } else if (s === C) {
        if (cnt[B] >= 3 && (pB >= 1 || Math.random() < pB)) p = EMPTY; // B kills C
      } else if (s === A) {                                            // C converts A (pincer)
        const pincer = v4 ? loosePincer(cur, fr) : strictPincer(fr);
        if (pincer && (pC >= 1 || Math.random() < pC)) p = C;
      }

      // v11: a birth (empty cell that would become live) happens with probability alpha
      if (birthGate && s === EMPTY && p !== EMPTY && alpha < 1 && Math.random() >= alpha) p = EMPTY;
      nxt[i] = p;
      nf[i] = (!noFresh && p === C && s !== C) ? 1 : 0;   // 5.3 (never set in v5.2)
    }
  }

  // 5.4
  state.cells = nxt; state.next = cur;
  state.fresh = nf; state.nextFresh = fr;
  state.steps++;
  state.tau += birthGate ? 1 : alpha;   // v11: every cell updates every step, so tau = steps
}

// Seeds-Life: one species, synchronous. Each step, each cell independently uses
// Seeds (B2/S: born on exactly 2, never survives) with probability seedsMix,
// otherwise Life (B3/S23).
function stepSeedsLife() {
  const n = state.N, cur = state.cells, nxt = state.next, mix = state.seedsMix;
  for (let y = 0; y < n; y++) {
    const rowM = ((y - 1 + n) % n) * n, row0 = y * n, rowP = ((y + 1) % n) * n;
    for (let x = 0; x < n; x++) {
      const xm = x === 0 ? n - 1 : x - 1, xp = x === n - 1 ? 0 : x + 1;
      const live =
        cur[rowM + xm] + cur[rowM + x] + cur[rowM + xp] +
        cur[row0 + xm] +                 cur[row0 + xp] +
        cur[rowP + xm] + cur[rowP + x] + cur[rowP + xp];
      const i = row0 + x;
      const seeds = mix >= 1 || (mix > 0 && Math.random() < mix);
      if (seeds) nxt[i] = !cur[i] && live === 2 ? 1 : 0;
      else nxt[i] = cur[i] ? (live === 2 || live === 3 ? 1 : 0) : (live === 3 ? 1 : 0);
    }
  }
  state.cells = nxt; state.next = cur;
  state.fresh.fill(0);
  state.steps++;
  state.tau += 1;
}

// ---------- Grid setup ----------
function resize(n) {
  state.N = n;
  state.cells = new Uint8Array(n * n);
  state.next = new Uint8Array(n * n);
  state.fresh = new Uint8Array(n * n);
  state.nextFresh = new Uint8Array(n * n);
  state.prodFlags = new Uint8Array(n * n);
  canvas.width = canvas.height = n;
  image = ctx.createImageData(n, n);
  // Pre-fill alpha channel
  for (let p = 3; p < image.data.length; p += 4) image.data[p] = 255;
}

function resetCounters() {
  state.steps = 0;
  state.tau = 0;
  samples.length = 0;
}

const nativeRandom = Math.random;
function showSeedInUse() {
  const el = document.getElementById('seedUsed');
  if (el) el.textContent = state.seedInUse === null ? '' : state.seed !== null ? '' : 'using ' + state.seedInUse;
}
function randomize() {
  const c = state.cells, d = state.density;
  // With a seed: the Rust simulator's start grid for that seed, and the steps
  // after it driven by a seeded generator, so a Reset replays the same run.
  // Without one, a seed is drawn at random, so every run can be replayed.
  if (state.variant !== SEEDS) {
    state.seedInUse = state.seed !== null ? state.seed : 1 + Math.floor(nativeRandom() * 999999);
    showSeedInUse();
    rustInitGrid(c, d, state.seedInUse);
    Math.random = mulberry32(state.seedInUse);
    state.fresh.fill(0);
    resetCounters();
    render();
    return;
  }
  Math.random = nativeRandom;
  state.seedInUse = null;
  showSeedInUse();
  for (let i = 0; i < c.length; i++) {
    const r = Math.random();
    if (state.variant === SEEDS) c[i] = r < d ? 1 : EMPTY;
    else c[i] = r < d ? 1 + Math.floor((r / d) * 3) : EMPTY;
  }
  state.fresh.fill(0);
  resetCounters();
  render();
}

function clearGrid() {
  state.cells.fill(0);
  state.fresh.fill(0);
  resetCounters();
  render();
}

// ---------- Rendering ----------
const canvas = document.getElementById('grid');
const ctx = canvas.getContext('2d');
let image;
const COLORS = [
  [246, 247, 249],  // empty
  [238, 255, 0],    // A neon yellow #eeff00
  [47, 111, 219],   // B blue   #2f6fdb
  [242, 40, 40],    // C red    #f22828
  [242, 140, 40],   // O orange #f28c28
  [138, 79, 199],   // P purple #8a4fc7
  [46, 158, 79],    // G green  #2e9e4f
];
// Colour palettes (v9 lets you choose; every other rule uses primary).
// grid: A, B, C, O, P, G. text: the A colour used for text and plot lines on
// white, since both yellows are too light to read there.
const PALETTES = {
  primary: { A: '#eeff00', B: '#2f6fdb', C: '#f22828', O: '#f28c28', P: '#8a4fc7', G: '#2e9e4f', Atext: '#8c9600' },
  soft:    { A: '#f0e442', B: '#0072b2', C: '#d55e00', O: '#e69f00', P: '#cc79a7', G: '#009e73', Atext: '#9a8c00' },
};
const hexRGB = h => [1, 3, 5].map(k => parseInt(h.slice(k, k + 2), 16));
let paletteName = 'primary';
function applyPalette(name) {
  const p = PALETTES[name] || PALETTES.primary;
  paletteName = name;
  [[A, 'A'], [B, 'B'], [C, 'C'], [O, 'O'], [P, 'P'], [G, 'G']].forEach(([t, k]) => { COLORS[t] = hexRGB(p[k]); });
  const root = document.documentElement.style;
  for (const k of ['A', 'B', 'C', 'O', 'P', 'G']) root.setProperty('--' + k, p[k]);
  root.setProperty('--A-text', p.Atext);
  // called only after PLOT_SERIES (below) exists. samples: [tau, dA, dB, dC, dLive, dG, dO, dP]
  const byIdx = { 1: p.Atext, 2: p.B, 3: p.C, 5: p.G, 6: p.O, 7: p.P };
  for (const s of PLOT_SERIES) if (byIdx[s.idx]) s.color = byIdx[s.idx];
}
const FRESH_COLOR = [120, 16, 16];  // dark red
let showFresh = false;

const samples = [];   // [tau, dA, dB, dC, dLive, dG, dO, dP]
const MAX_HISTORY = 1500;

function render() {
  const d = image.data, c = state.cells, f = state.fresh;
  const tally = new Array(NTYPES).fill(0);
  for (let i = 0, p = 0; i < c.length; i++, p += 4) {
    const v = c[i];
    tally[v]++;
    const col = (showFresh && f[i]) ? FRESH_COLOR : COLORS[v];
    d[p] = col[0]; d[p + 1] = col[1]; d[p + 2] = col[2];
  }
  ctx.putImageData(image, 0, 0);

  const total = c.length;
  const dA = tally[A] / total, dB = tally[B] / total, dC = tally[C] / total;
  const dG = tally[G] / total, dO = tally[O] / total, dP = tally[P] / total;
  const dL = 1 - tally[EMPTY] / total;
  el.steps.textContent = `Step ${state.steps}`;
  el.tau.textContent = `τ ${state.tau.toFixed(1)}`;
  el.dA.textContent = dA.toFixed(3);
  el.dB.textContent = dB.toFixed(3);
  el.dC.textContent = dC.toFixed(3);
  el.dL.textContent = dL.toFixed(3);
  el.dG.textContent = dG.toFixed(3);
  el.dO.textContent = dO.toFixed(3);
  el.dP.textContent = dP.toFixed(3);
  // Extinction markers: a species is extinct as soon as its count is 0
  el.xA.hidden = tally[A] > 0;
  el.xB.hidden = tally[B] > 0;
  el.xC.hidden = tally[C] > 0;

  const last = samples[samples.length - 1];
  if (!last || last[0] !== state.tau) {
    samples.push([state.tau, dA, dB, dC, dL, dG, dO, dP]);
    if (samples.length > MAX_HISTORY) {
      // Halve resolution, keeping the full time range
      for (let k = 0; k < samples.length / 2; k++) samples[k] = samples[2 * k];
      samples.length = Math.floor(samples.length / 2);
    }
  }
  drawPlot();
}

const plot = document.getElementById('plot');
const pctx = plot.getContext('2d');
const PLOT_SERIES = [
  { idx: 1, color: '#8c9600' },   // darker than the grid's neon so the line shows on white
  { idx: 2, color: '#2f6fdb' },
  { idx: 3, color: '#f22828' },
  { idx: 5, color: '#2e9e4f', v5: true },
  { idx: 6, color: '#f28c28', v5: true },
  { idx: 7, color: '#8a4fc7', v5: true },
  { idx: 4, color: '#555b66' },
];
function drawPlot() {
  const W = plot.width, H = plot.height, pad = 6;
  pctx.clearRect(0, 0, W, H);
  if (samples.length < 2) return;
  const t0 = samples[0][0], t1 = samples[samples.length - 1][0] || 1;
  let ymax = 0;
  for (const h of samples) ymax = Math.max(ymax, h[4]);
  ymax = Math.max(0.05, Math.ceil(ymax * 10) / 10);
  const sx = t => pad + ((t - t0) / (t1 - t0 || 1)) * (W - 2 * pad);
  const sy = v => H - pad - (v / ymax) * (H - 2 * pad);

  pctx.fillStyle = '#6b7380';
  pctx.font = '18px system-ui';
  pctx.fillText(ymax.toFixed(1), pad, 20);
  pctx.textAlign = 'right';
  pctx.fillText(`τ ${t1.toFixed(0)}`, W - pad, H - pad - 4);
  pctx.textAlign = 'left';

  pctx.lineWidth = 2;
  for (const s of PLOT_SERIES) {
    if (s.v5 && !isV5(state.variant)) continue;
    pctx.strokeStyle = s.color;
    pctx.beginPath();
    samples.forEach((h, k) => {
      const X = sx(h[0]), Y = sy(h[s.idx]);
      k ? pctx.lineTo(X, Y) : pctx.moveTo(X, Y);
    });
    pctx.stroke();
  }
}

// ---------- Main loop ----------
let lastTime = 0, owed = 0;
function loop(t) {
  if (state.running) {
    const dt = Math.min(250, t - lastTime);
    owed += (dt / 1000) * state.speed;
    let k = 0;
    while (owed >= 1 && k < 20) { step(); owed--; k++; }
    if (k === 20) owed = 0;   // can't keep up: drop the backlog
    if (k) render();
  }
  lastTime = t;
  requestAnimationFrame(loop);
}

// ---------- Painting on the grid ----------
let painting = false;
function paint(e) {
  const r = canvas.getBoundingClientRect(), n = state.N;
  const x = Math.floor(((e.clientX - r.left) / r.width) * n);
  const y = Math.floor(((e.clientY - r.top) / r.height) * n);
  if (x < 0 || y < 0 || x >= n || y >= n) return;
  const i = y * n + x;
  const v = +el.brush.value;
  if (v > C && !isV5(state.variant)) return;   // O, P, G only exist in v5 / v5.1
  state.cells[i] = state.variant === SEEDS ? (v ? 1 : 0) : v;
  state.fresh[i] = 0;
  render();
}
canvas.addEventListener('pointerdown', e => {
  painting = true;
  canvas.setPointerCapture(e.pointerId);
  paint(e);
});
canvas.addEventListener('pointermove', e => { if (painting) paint(e); });
canvas.addEventListener('pointerup', () => { painting = false; });

// ---------- Triangle picker ----------
// Vertices: A top, B bottom-left, C bottom-right (spec section 7).
const tri = document.getElementById('tri');
const handle = document.getElementById('triHandle');
const V = { a: [110, 12], b: [10, 185], c: [210, 185] };
const SNAP = 0.01;   // weights below this snap to exactly 0 so edges/vertices are reachable

function barycentric(px, py) {
  const [ax, ay] = V.a, [bx, by] = V.b, [cx, cy] = V.c;
  const det = (by - cy) * (ax - cx) + (cx - bx) * (ay - cy);
  let a = ((by - cy) * (px - cx) + (cx - bx) * (py - cy)) / det;
  let b = ((cy - ay) * (px - cx) + (ax - cx) * (py - cy)) / det;
  let c = 1 - a - b;
  a = a < SNAP ? 0 : a; b = b < SNAP ? 0 : b; c = c < SNAP ? 0 : c;
  const s = a + b + c;
  return [a / s, b / s, c / s];
}

// v6 picker filter. r = 1 - 3*min(pick) is how far the pick is from the centre,
// as a fraction of the way to the edge along the line through the centre
// (0 at the centre, 1 on any edge). The weights are pushed out along the same
// line to r' = r^gamma. With gamma < 1 a small move away from the centre gives a
// large change in the weights, so the near-equal region is small. Edges and
// corners are unchanged (r = 1), so a zero weight stays exactly zero.
function squeezeWeights([a, b, c], gamma) {
  const r = 1 - 3 * Math.min(a, b, c);
  if (r <= 1e-12) return [1 / 3, 1 / 3, 1 / 3];
  const k = Math.pow(r, gamma) / r;
  const out = [a, b, c].map(x => 1 / 3 + k * (x - 1 / 3));
  return out.map(x => Math.max(0, x));   // guard against rounding just below 0
}

// Set the handle to a picked point; the rules use that point, filtered in v6.
function setWeights([a, b, c]) {
  state.pick = [a, b, c];
  handle.setAttribute('cx', a * V.a[0] + b * V.b[0] + c * V.c[0]);
  handle.setAttribute('cy', a * V.a[1] + b * V.b[1] + c * V.c[1]);
  [a, b, c] = state.variant === V6 ? squeezeWeights([a, b, c], state.squeeze) : [a, b, c];
  state.w[A] = a; state.w[B] = b; state.w[C] = c;
  el.wA.textContent = a.toFixed(3);
  el.wB.textContent = b.toFixed(3);
  el.wC.textContent = c.toFixed(3);
  const [pA, pB, pC] = attackProbs();
  el.pA.textContent = pA.toFixed(2);
  el.pB.textContent = pB.toFixed(2);
  el.pC.textContent = pC.toFixed(2);
}

function triFromEvent(e) {
  const pt = tri.createSVGPoint();
  pt.x = e.clientX; pt.y = e.clientY;
  const p = pt.matrixTransform(tri.getScreenCTM().inverse());
  setWeights(barycentric(p.x, p.y));
}
let draggingTri = false;
tri.addEventListener('pointerdown', e => {
  draggingTri = true;
  tri.setPointerCapture(e.pointerId);
  triFromEvent(e);
});
tri.addEventListener('pointermove', e => { if (draggingTri) triFromEvent(e); });
tri.addEventListener('pointerup', () => { draggingTri = false; });

// ---------- Controls ----------
const el = {};
for (const id of ['steps', 'tau', 'dA', 'dB', 'dC', 'dL', 'wA', 'wB', 'wC', 'brush',
                  'pA', 'pB', 'pC', 'xA', 'xB', 'xC', 'triLegend', 'dG', 'dO', 'dP']) {
  el[id] = document.getElementById(id);
}

const playBtn = document.getElementById('play');
playBtn.addEventListener('click', () => {
  state.running = !state.running;
  playBtn.textContent = state.running ? 'Pause' : 'Play';
});
document.getElementById('step').addEventListener('click', () => { step(); render(); });
document.getElementById('reset').addEventListener('click', randomize);
document.getElementById('clear').addEventListener('click', clearGrid);
document.getElementById('reseed').addEventListener('click', reseedMissing);

// Sprinkle small random clumps of every species that has died out. Not part of
// the rule (spec section 6); a lone cell would just die, so clumps are 3x3.
function reseedMissing() {
  const n = state.N, c = state.cells;
  const present = new Array(NTYPES).fill(false);
  for (let i = 0; i < c.length; i++) present[c[i]] = true;
  const clumps = Math.max(6, Math.round((n * n) / 1500));
  for (let s = A; s <= C; s++) {
    if (present[s]) continue;
    for (let k = 0; k < clumps; k++) {
      const cx = Math.floor(Math.random() * n), cy = Math.floor(Math.random() * n);
      for (let dy = -1; dy <= 1; dy++) for (let dx = -1; dx <= 1; dx++) {
        if (Math.random() < 0.6) {
          const i = ((cy + dy + n) % n) * n + (cx + dx + n) % n;
          c[i] = s;
          state.fresh[i] = 0;
        }
      }
    }
  }
  render();
}
document.getElementById('size').addEventListener('change', e => {
  resize(+e.target.value);
  randomize();
});
// Rules with their own default alpha / delta. Selecting one sets the sliders;
// leaving it restores the general defaults. Other rule changes keep the sliders as they are.
const BASE_DEFAULTS = { alpha: 0.65, decay: 0.05 };
const VARIANT_DEFAULTS = { [V74]: { alpha: 0.7, decay: 0 }, [V12]: { alpha: 0.7, decay: 0 } };
function setSlider(id, v) {
  const input = document.getElementById(id);
  input.value = v;
  input.dispatchEvent(new Event('input'));
}
document.getElementById('variant').addEventListener('change', e => {
  const prev = state.variant;
  state.variant = +e.target.value;
  if (e.isTrusted && prev !== state.variant && (VARIANT_DEFAULTS[prev] || VARIANT_DEFAULTS[state.variant])) {
    const d = VARIANT_DEFAULTS[state.variant] || BASE_DEFAULTS;
    setSlider('alpha', d.alpha);
    setSlider('decay', d.decay);
  }
  const seeds = state.variant === SEEDS;
  document.body.classList.toggle('seeds-mode', seeds);
  const weightedAttacks = state.variant === V3 || state.variant === V41 || isV5(state.variant);
  document.body.classList.toggle('v5-mode', isV5(state.variant));
  document.body.classList.toggle('v3-mode', weightedAttacks);
  el.triLegend.textContent = state.variant === V6 ? 'Attack + birth weights (squeezed)'
    : certainAttacks(state.variant) ? 'Birth weights (attacks always land)'
    : weightedBirthRule(state.variant) ? 'Attack + birth weights'
    : weightedAttacks ? 'Attack strengths' : 'Birth weights';
  if (plainPincerRule(state.variant)) state.fresh.fill(0);   // v5.2 / v5.3 keep no fresh-C marks
  document.body.classList.toggle('v53-mode', hasDecay(state.variant));
  document.body.classList.toggle('v6-mode', state.variant === V6);
  document.body.classList.toggle('lab-mode', isLab(state.variant));
  document.body.classList.toggle('v9-mode', hasPalette(state.variant));
  document.body.classList.toggle('v12-mode', state.variant === V12);
  document.getElementById('alphaName').textContent = birthOnlyAlpha(state.variant) ? 'Birth rate' : 'Synchrony';
  applyPalette(hasPalette(state.variant) ? document.getElementById('palette').value : 'primary');
  setWeights(state.pick);   // re-apply (or remove) the v6 filter; refreshes the p_S shown
  document.getElementById('decayName').textContent =
    allDecay(state.variant) ? 'A, B, C' : state.variant === V532 ? 'Red (C)' : isLab(state.variant) ? 'Family' : (state.variant === V73 || state.variant === V74 || state.variant === V12) ? 'Yellow (A), scaled by w_A,' : scaledRoles(state.variant) ? 'Yellow + green (A, G), scaled by w_A,' : state.variant === V7 ? 'Yellow + green (A, G)' : 'Yellow (A)';
  document.getElementById('decayNote').textContent =
    allDecay(state.variant) ? 'an A, B or C' : isLab(state.variant) ? 'an original of a family whose decay switch is on,' : state.variant === V532 ? 'a C' : greenDecays(state.variant) ? 'an A or G' : 'an A';
  if (!isV5(state.variant)) {
    // Only v5 has rules for O, P, G: clear any left over from a v5 run
    const c = state.cells;
    for (let i = 0; i < c.length; i++) if (c[i] > C) c[i] = EMPTY;
  }
  render();
  if (seeds) {
    // Seeds-Life has one species: fold every live cell into state 1
    const c = state.cells;
    for (let i = 0; i < c.length; i++) if (c[i]) c[i] = 1;
    state.fresh.fill(0);
    render();
  }
});
document.getElementById('showFresh').addEventListener('change', e => {
  showFresh = e.target.checked;
  render();
});

function bindSlider(id, fmt, apply) {
  const input = document.getElementById(id), out = document.getElementById(id + 'Out');
  input.addEventListener('input', () => {
    out.textContent = fmt(+input.value);
    apply(+input.value);
  });
}
bindSlider('alpha', v => v.toFixed(2), v => { state.alpha = v; });
bindSlider('seedsMix', v => v.toFixed(2), v => { state.seedsMix = v; });
// v5 product options. Keep survive-min <= survive-max by moving the other slider.
const prodLoIn = document.getElementById('prodLo'), prodHiIn = document.getElementById('prodHi');
function syncProdRange(changed) {
  let lo = +prodLoIn.value, hi = +prodHiIn.value;
  if (lo > hi) { if (changed === 'lo') hi = lo; else lo = hi; }
  prodLoIn.value = lo; prodHiIn.value = hi;
  state.prodLo = lo; state.prodHi = hi;
  document.getElementById('prodLoOut').textContent = lo;
  document.getElementById('prodHiOut').textContent = hi;
}
prodLoIn.addEventListener('input', () => syncProdRange('lo'));
prodHiIn.addEventListener('input', () => syncProdRange('hi'));
bindSlider('decay', v => v.toFixed(3), v => { state.decay = v; });
bindSlider('squeeze', v => v.toFixed(2), v => { state.squeeze = v; setWeights(state.pick); });
bindSlider('prodKill', v => String(v), v => { state.prodKill = v; });
document.getElementById('prodBirth').addEventListener('change', e => { state.prodBirth = e.target.checked; });
bindSlider('speed', v => String(v), v => { state.speed = v; });
bindSlider('density', v => String(v), v => { state.density = v / 100; });
// Seed box: a whole number makes Reset reproducible (blank = a new random seed each Reset)
const seedIn = document.getElementById('seed');
function readSeed() {
  const v = seedIn.value.trim();
  state.seed = v !== '' && /^\d+$/.test(v) ? Number(v) : null;
  seedIn.classList.toggle('bad', v !== '' && state.seed === null);
}
seedIn.addEventListener('change', () => { readSeed(); randomize(); });
readSeed();

// ---------- Init ----------
resize(state.N);
setWeights([1 / 3, 1 / 3, 1 / 3]);
// Browsers may restore form values on reload; sync state to the controls
syncProdRange('lo');
state.prodKill = +document.getElementById('prodKill').value;
document.getElementById('prodKillOut').textContent = state.prodKill;
state.prodBirth = document.getElementById('prodBirth').checked;
state.squeeze = +document.getElementById('squeeze').value;
document.getElementById('squeezeOut').textContent = state.squeeze.toFixed(2);
state.decay = +document.getElementById('decay').value;
document.getElementById('decayOut').textContent = state.decay.toFixed(3);
// v12 roll switches
for (const key of Object.keys(state.rolls)) {
  const box = document.getElementById('roll-' + key);
  state.rolls[key] = box.checked;
  box.addEventListener('change', () => { state.rolls[key] = box.checked; setWeights(state.pick); });   // refresh the p shown
}
document.getElementById('palette').addEventListener('change', e => {
  applyPalette(e.target.value);
  render();
  drawPlot();
});
document.getElementById('variant').dispatchEvent(new Event('change'));
randomize();
requestAnimationFrame(loop);
