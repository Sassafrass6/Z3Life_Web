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
const isV5 = v => v === V5 || v === V51;   // v5 and v5.1 share all product rules

// ---------- State ----------
const state = {
  N: 128,
  cells: null,      // current grid (Uint8Array)
  next: null,       // scratch grid
  fresh: null,      // FRESH_C flags for current grid
  nextFresh: null,
  prodFlags: null,  // v5: per-cell product (G/P/O) status at the start of a step
  // v5 product options (adjustable in the panel)
  prodBirth: false, // can products be born from product parents? If not, a product
                    // parent counts as its own parent species (a G parent counts as A)
  prodLo: 1,        // a product survives with prodLo..prodHi neighbours of its parent or own type
  prodHi: 4,
  prodKill: 2,      // ...and dies with prodKill or more neighbours of its killers
  variant: 8,       // 2 = weighted births (spec v2), 1 = per-species Life (spec v1), SEEDS = Seeds-Life
  alpha: 0.65,
  seedsMix: 0.5,    // Seeds-Life: probability a cell uses Seeds (B2/S) instead of Life (B3/S23)
  w: [0, 1 / 3, 1 / 3, 1 / 3], // indexed by species: w[A], w[B], w[C]
  running: false,
  speed: 30,        // steps per second
  density: 0.4,     // initial live fraction, split equally between A, B, C
  steps: 0,
  tau: 0,           // updates per cell = sum of alpha over steps
};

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
  if (fold) for (let s = O; s <= G; s++) { cnt[PARENT[s]] += cnt[s]; cnt[s] = 0; }
  if (state.variant === V51) {
    const t = weightedVote(cnt);
    if (t) return t;   // 0 only if every parent type has weight 0: fall back to majority
  }
  for (let s = 1; s < NTYPES; s++) if (cnt[s] >= 2) return s;
  let pick = Math.floor(Math.random() * 3);
  for (let k = 0; k < 8; k++) {
    const v = cur[nb[k]];
    if (v !== EMPTY && pick-- === 0) return fold && v > C ? PARENT[v] : v;
  }
  return EMPTY; // unreachable: called only with exactly 3 live neighbours
}

// v5.1 birth: each parent type scores (number of parents of that type) x
// (its weight; a product uses its parent's weight). The highest score wins,
// ties broken at random. With equal weights this is the ordinary majority rule.
function weightedVote(cnt) {
  const w = state.w;
  let best = 0, bestScore = 0, ties = 0;
  for (let t = 1; t < NTYPES; t++) {
    if (!cnt[t]) continue;
    const score = cnt[t] * w[t > C ? PARENT[t] : t];
    if (score > bestScore + 1e-12) { best = t; bestScore = score; ties = 1; }
    else if (score > 0 && Math.abs(score - bestScore) <= 1e-12 && Math.random() < 1 / ++ties) best = t;
  }
  return best;
}

// v3 attack probabilities p_S = w_S / max(w).
function attackProbs() {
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
const P_SURVIVES = 1;

// Status of every product cell, from the grid at the start of the step, so
// that neighbouring cells can read it.
const pcnt = new Int32Array(NTYPES);
function computeProductFlags(cur, flags, n) {
  const lo = state.prodLo, hi = state.prodHi, kill = state.prodKill;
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
      flags[i] = own >= lo && own <= hi && killers < kill ? P_SURVIVES : 0;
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
const cand = new Int32Array(2);
function proposeV5(i, s, p, cur, fr, flags, pA, pB, pC) {
  if (s > C) {                                              // product cell
    if (neighbourWith(cur, flags, REVERTER[s], P_SURVIVES)) return PARENT[s];  // reverted by its prey
    return (flags[i] & P_SURVIVES) ? s : EMPTY;
  }
  if (s === EMPTY) return p;
  // Every conversion this A/B/C cell qualifies for; one is picked at random.
  let k = 0;
  if (s === B) { if (cnt[A] >= 3 && (pA >= 1 || Math.random() < pA)) cand[k++] = G; }
  else if (s === C) { if (cnt[B] >= 3 && (pB >= 1 || Math.random() < pB)) cand[k++] = P; }
  else if (loosePincer(cur, fr) && (pC >= 1 || Math.random() < pC)) cand[k++] = O;
  if (neighbourWith(cur, flags, SURVIVOR_PRODUCT[s], P_SURVIVES)) cand[k++] = SURVIVOR_PRODUCT[s];
  if (k === 0) return p;
  return cand[k === 1 ? 0 : Math.floor(Math.random() * k)];
}

// One time step (spec section 5). Every count and the pincer test read the
// grid as it was at the start of the step; results go into separate arrays.
const cnt = new Int32Array(NTYPES);
const nb = new Int32Array(8);
function step() {
  if (state.variant === SEEDS) return stepSeedsLife();
  const n = state.N, cur = state.cells, nxt = state.next;
  const fr = state.fresh, nf = state.nextFresh;
  const variant = state.variant, alpha = state.alpha, v1 = variant === 1;
  const v5 = isV5(variant);
  // v3-style (inherited births, weighted attacks): v3, v4.1, v5
  const v3 = variant === V3 || variant === V41 || v5;
  // v4 changes (v4.0, v4.1): A kills B instead of converting it, and the
  // pincer needs only one fresh C opposite any C. (v5 handles attacks itself.)
  const v4 = variant === V40 || variant === V41;
  const pf = state.prodFlags;
  if (v5) computeProductFlags(cur, pf, n);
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
      if (alpha < 1 && Math.random() >= alpha) {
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

      nxt[i] = p;
      nf[i] = (p === C && s !== C) ? 1 : 0;           // 5.3
    }
  }

  // 5.4
  state.cells = nxt; state.next = cur;
  state.fresh = nf; state.nextFresh = fr;
  state.steps++;
  state.tau += alpha;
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

function randomize() {
  const c = state.cells, d = state.density;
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
  [230, 180, 0],    // A yellow #e6b400
  [47, 111, 219],   // B blue   #2f6fdb
  [217, 58, 58],    // C red    #d93a3a
  [242, 140, 40],   // O orange #f28c28
  [138, 79, 199],   // P purple #8a4fc7
  [46, 158, 79],    // G green  #2e9e4f
];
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
  { idx: 1, color: '#e6b400' },
  { idx: 2, color: '#2f6fdb' },
  { idx: 3, color: '#d93a3a' },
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

function setWeights([a, b, c]) {
  state.w[A] = a; state.w[B] = b; state.w[C] = c;
  handle.setAttribute('cx', a * V.a[0] + b * V.b[0] + c * V.c[0]);
  handle.setAttribute('cy', a * V.a[1] + b * V.b[1] + c * V.c[1]);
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
document.getElementById('variant').addEventListener('change', e => {
  state.variant = +e.target.value;
  const seeds = state.variant === SEEDS;
  document.body.classList.toggle('seeds-mode', seeds);
  const weightedAttacks = state.variant === V3 || state.variant === V41 || isV5(state.variant);
  document.body.classList.toggle('v5-mode', isV5(state.variant));
  document.body.classList.toggle('v3-mode', weightedAttacks);
  el.triLegend.textContent = state.variant === V51 ? 'Attack + birth weights'
    : weightedAttacks ? 'Attack strengths' : 'Birth weights';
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
bindSlider('prodKill', v => String(v), v => { state.prodKill = v; });
document.getElementById('prodBirth').addEventListener('change', e => { state.prodBirth = e.target.checked; });
bindSlider('speed', v => String(v), v => { state.speed = v; });
bindSlider('density', v => String(v), v => { state.density = v / 100; });

// ---------- Init ----------
resize(state.N);
setWeights([1 / 3, 1 / 3, 1 / 3]);
// Browsers may restore form values on reload; sync state to the controls
syncProdRange('lo');
state.prodKill = +document.getElementById('prodKill').value;
document.getElementById('prodKillOut').textContent = state.prodKill;
state.prodBirth = document.getElementById('prodBirth').checked;
document.getElementById('variant').dispatchEvent(new Event('change'));
randomize();
requestAnimationFrame(loop);
