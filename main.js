'use strict';

// Cell values
const EMPTY = 0, A = 1, B = 2, C = 3;
const SEEDS = 3;   // variant id for Seeds-Life (single species; live cells are stored as 1)
const V3 = 4;      // variant id for v3: inherited species, weighted attacks
const V40 = 5;     // v4.0: v2 + (A kills B, loose pincer)
const V41 = 6;     // v4.1: v3 + (A kills B, loose pincer)

// ---------- State ----------
const state = {
  N: 128,
  cells: null,      // current grid (Uint8Array)
  next: null,       // scratch grid
  fresh: null,      // FRESH_C flags for current grid
  nextFresh: null,
  variant: 4,       // 2 = weighted births (spec v2), 1 = per-species Life (spec v1), SEEDS = Seeds-Life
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

// v3 birth: the newborn copies the majority of its three live parents; a
// one-of-each tie is broken uniformly at random.
function inheritSpecies(cnt) {
  if (cnt[A] >= 2) return A;
  if (cnt[B] >= 2) return B;
  if (cnt[C] >= 2) return C;
  return 1 + Math.floor(Math.random() * 3);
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

// One time step (spec section 5). Every count and the pincer test read the
// grid as it was at the start of the step; results go into separate arrays.
const cnt = new Int32Array(4);
const nb = new Int32Array(8);
function step() {
  if (state.variant === SEEDS) return stepSeedsLife();
  const n = state.N, cur = state.cells, nxt = state.next;
  const fr = state.fresh, nf = state.nextFresh;
  const variant = state.variant, alpha = state.alpha, v1 = variant === 1;
  // v3-style (inherited births, weighted attacks): v3 and v4.1
  const v3 = variant === V3 || variant === V41;
  // v4 changes (both v4.0 and v4.1): A kills B instead of converting it, and
  // the pincer needs only one fresh C opposite any C.
  const v4 = variant === V40 || variant === V41;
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

      cnt[0] = cnt[1] = cnt[2] = cnt[3] = 0;
      for (let k = 0; k < 8; k++) cnt[cur[nb[k]]]++;
      const live = cnt[A] + cnt[B] + cnt[C];

      // Step 1: Life body
      let p;
      if (v1) {
        if (s === EMPTY) p = birthV1(cnt);
        else p = (cnt[s] === 2 || cnt[s] === 3) ? s : EMPTY;
      } else {
        if (s === EMPTY) p = live === 3 ? (v3 ? inheritSpecies(cnt) : drawSpecies()) : EMPTY;
        else p = (live === 2 || live === 3) ? s : EMPTY;
      }

      // Step 2: attacks, based on the cell's current species. In v3 each
      // succeeds with its probability (one draw; a cell faces at most one attack).
      if (s === B) {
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
  [37, 125, 224],   // A #257de0
  [244, 114, 48],   // B #f47230
  [0, 184, 148],    // C #00b894
];
const FRESH_COLOR = [0, 105, 84];
let showFresh = false;

const samples = [];   // [tau, dA, dB, dC, dLive]
const MAX_HISTORY = 1500;

function render() {
  const d = image.data, c = state.cells, f = state.fresh;
  const tally = [0, 0, 0, 0];
  for (let i = 0, p = 0; i < c.length; i++, p += 4) {
    const v = c[i];
    tally[v]++;
    const col = (showFresh && f[i]) ? FRESH_COLOR : COLORS[v];
    d[p] = col[0]; d[p + 1] = col[1]; d[p + 2] = col[2];
  }
  ctx.putImageData(image, 0, 0);

  const total = c.length;
  const dA = tally[A] / total, dB = tally[B] / total, dC = tally[C] / total;
  const dL = dA + dB + dC;
  el.steps.textContent = `Step ${state.steps}`;
  el.tau.textContent = `τ ${state.tau.toFixed(1)}`;
  el.dA.textContent = dA.toFixed(3);
  el.dB.textContent = dB.toFixed(3);
  el.dC.textContent = dC.toFixed(3);
  el.dL.textContent = dL.toFixed(3);
  // Extinction markers: a species is extinct as soon as its count is 0
  el.xA.hidden = tally[A] > 0;
  el.xB.hidden = tally[B] > 0;
  el.xC.hidden = tally[C] > 0;

  const last = samples[samples.length - 1];
  if (!last || last[0] !== state.tau) {
    samples.push([state.tau, dA, dB, dC, dL]);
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
  { idx: 1, color: '#257de0' },
  { idx: 2, color: '#f47230' },
  { idx: 3, color: '#00b894' },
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
                  'pA', 'pB', 'pC', 'xA', 'xB', 'xC', 'triLegend']) {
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
  const present = [false, false, false, false];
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
  const weightedAttacks = state.variant === V3 || state.variant === V41;
  document.body.classList.toggle('v3-mode', weightedAttacks);
  el.triLegend.textContent = weightedAttacks ? 'Attack strengths' : 'Birth weights';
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
bindSlider('speed', v => String(v), v => { state.speed = v; });
bindSlider('density', v => String(v), v => { state.density = v / 100; });

// ---------- Init ----------
resize(state.N);
setWeights([1 / 3, 1 / 3, 1 / 3]);
// Browsers may restore form values on reload; sync the rule mode to the drop-down
document.getElementById('variant').dispatchEvent(new Event('change'));
randomize();
requestAnimationFrame(loop);
