// Headless trajectory runner for the TriLife browser rules (main.js).
// traj_run_frames.js: a copy of traj_run.js with --snap-steps <file>: also snapshot at the listed
// step numbers (one per line, saved as snap_step%06d.png) and stop after the last of them.
//
//   node tools/traj_run.js <seed> <outdir> [--final-tau N]
//   (settings: CONFIG below, overridden by <outdir>/config.json if present;
//    an <outdir>/path.json from the app's Weight path box is played first, step by step)
//
// Runs one seed through a schedule of triangle weights. Each segment's duration
// (in tau = updates per cell) is drawn once per seed: base +/- jitter, uniform.
// Writes, under <outdir>/seedNN/:
//   schedule.json      the drawn durations and absolute tau boundaries
//   series.csv         every SAMPLE tau: counts of each cell type and the frozen fraction
//   snap_tau*.png      lossless 7-colour snapshots (pixel value = cell type)
//   checkpoint.*       grid + per-cell last-change times + RNG state, rewritten at
//                      every snapshot. Rerunning the same command resumes from it,
//                      bit-for-bit as if never stopped. --final-tau extends (or sets)
//                      the last segment's length, e.g. to continue a finished run.
//
// The rules are loaded from <outdir>/main.js, a copy taken at the first start, so
// later edits to the app do not change a run in progress.
'use strict';
const fs = require('fs'), path = require('path'), zlib = require('zlib');

const CONFIG = {
  variant: 21,                // v7.4
  N: 512, alpha: 0.7, decay: 0, density: 0.4,
  prod: { prodBirth: false, prodLo: 1, prodHi: 4, prodKill: 2 },
  segments: [                 // weights (A, B, C), base duration, +/- jitter
    { w: [1 / 3, 1 / 3, 1 / 3], base: 10, jitter: 5 },
    { w: [0.24, 0.57, 0.19], base: 40, jitter: 10 },
    { w: [0.45, 0.40, 0.15], base: 500, jitter: 100 },
    { w: [0.24, 0.53, 0.23], base: 50000, jitter: 0 },
  ],
  snapEvery: 250,             // tau between snapshots in the last segment
  sample: 10,                 // tau between rows of series.csv
  frozenAfter: 50,            // a cell is frozen if unchanged for this many tau
  init: 'mulberry',           // start grid: 'mulberry' (this runner's own) or 'rust' (the Rust simulator's, = the app's Seed box)
  initSeeds: {},              // 'rust' only: {run number: seed} to start a run from a given app seed (default: the run number)
};

const args = process.argv.slice(2);
const seed = +args[0], outRoot = args[1];
const fi = args.indexOf('--final-tau'), finalTau = fi >= 0 ? +args[fi + 1] : null;
const si = args.indexOf('--stop-at'), stopAt = si >= 0 ? +args[si + 1] : Infinity;
const ssi = args.indexOf('--snap-steps'), snapSteps = ssi >= 0 ? new Set(require('fs').readFileSync(args[ssi + 1], 'utf8').split(/\s+/).filter(Boolean).map(Number)) : null;
const lastSnapStep = snapSteps ? Math.max(...snapSteps) : Infinity;
const stopAG = args.includes('--stop-ag');   // stop once only A and G are left (no B, C, O, P)   // testing: stop after the first checkpoint past this tau
if (!(seed >= 0) || !outRoot) { console.error('usage: node traj_run.js <seed> <outdir> [--final-tau N]'); process.exit(1); }
const dir = path.join(outRoot, 'seed' + String(seed).padStart(2, '0'));
fs.mkdirSync(dir, { recursive: true });
// Settings: the defaults above, overridden by <outdir>/config.json if present. A
// seed that has already started always keeps the settings in its schedule.json.
const outCfg = path.join(outRoot, 'config.json'), seedSched = path.join(dir, 'schedule.json');
if (fs.existsSync(seedSched)) Object.assign(CONFIG, JSON.parse(fs.readFileSync(seedSched, 'utf8')).config);
else {
  if (fs.existsSync(outCfg)) Object.assign(CONFIG, JSON.parse(fs.readFileSync(outCfg, 'utf8')));
  // A hand-made weight path (path.json, saved from the app's Weight path box) is
  // played first: each [steps, wA, wB, wC] becomes a segment lasting exactly that
  // many steps, before the timed segments.
  const pathFile = path.join(outRoot, 'path.json');
  if (fs.existsSync(pathFile)) {
    const rows = JSON.parse(fs.readFileSync(pathFile, 'utf8')).path;
    CONFIG.segments = [...rows.map(([n, a, b, c]) => ({ w: [a, b, c], steps: n })), ...CONFIG.segments];
  }
}

// ---- rules: frozen copy of main.js ----
const rulesCopy = path.join(outRoot, 'main.js');
if (!fs.existsSync(rulesCopy)) fs.copyFileSync(path.join(__dirname, '..', 'main.js'), rulesCopy);
const src = fs.readFileSync(rulesCopy, 'utf8').replace(/\r\n/g, '\n');
const stub = () => new Proxy(function () {}, {
  get: (t, k) => k === 'createImageData' ? (w, h) => ({ data: new Uint8ClampedArray(w * h * 4) }) : k === 'value' ? '17' : stub(),
  apply: () => stub(), set: () => true,
});
global.document = { getElementById: () => stub(), body: { classList: { toggle() {} } } };
global.Event = class {}; global.requestAnimationFrame = () => {};
const { state, step, resize, setWeights, rustInitGrid } = new Function(src + '\nreturn { state, step, resize, setWeights, rustInitGrid: typeof rustInitGrid === "function" ? rustInitGrid : null };')();

// ---- seeded RNG (mulberry32); its whole state is one 32-bit integer ----
let rs = 0;
const rng = () => { rs = rs + 0x6D2B79F5 | 0; let t = Math.imul(rs ^ rs >>> 15, 1 | rs); t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t; return ((t ^ t >>> 14) >>> 0) / 4294967296; };
Math.random = rng;

// ---- PNG (8-bit indexed, palette = app colours) ----
const PALETTE = [[246, 247, 249], [238, 255, 0], [47, 111, 219], [242, 40, 40], [242, 140, 40], [138, 79, 199], [46, 158, 79]];
const CRC = new Int32Array(256).map((_, n) => { let c = n; for (let k = 0; k < 8; k++) c = c & 1 ? 0xEDB88320 ^ (c >>> 1) : c >>> 1; return c; });
const crc32 = b => { let c = -1; for (const x of b) c = CRC[(c ^ x) & 255] ^ (c >>> 8); return (c ^ -1) >>> 0; };
const chunk = (type, data) => { const len = Buffer.alloc(4), td = Buffer.concat([Buffer.from(type), data]), cr = Buffer.alloc(4); len.writeUInt32BE(data.length); cr.writeUInt32BE(crc32(td)); return Buffer.concat([len, td, cr]); };
function writePng(file, cells, n) {
  const ihdr = Buffer.alloc(13); ihdr.writeUInt32BE(n, 0); ihdr.writeUInt32BE(n, 4); ihdr[8] = 8; ihdr[9] = 3;
  const raw = Buffer.alloc((n + 1) * n);
  for (let y = 0; y < n; y++) Buffer.from(cells.buffer, cells.byteOffset + y * n, n).copy(raw, y * (n + 1) + 1);
  const png = Buffer.concat([Buffer.from([137, 80, 78, 71, 13, 10, 26, 10]), chunk('IHDR', ihdr),
    chunk('PLTE', Buffer.from(PALETTE.flat())), chunk('IDAT', zlib.deflateSync(raw, { level: 9 })), chunk('IEND', Buffer.alloc(0))]);
  fs.writeFileSync(file, png);
}
const atomic = (file, data) => { fs.writeFileSync(file + '.tmp', data); fs.renameSync(file + '.tmp', file); };

// ---- set up or resume ----
const N = CONFIG.N, NN = N * N;
resize(N);
state.variant = CONFIG.variant; state.alpha = CONFIG.alpha; state.decay = CONFIG.decay;
Object.assign(state, CONFIG.prod);
const lastChange = new Float64Array(NN);
const ckJson = path.join(dir, 'checkpoint.json');
let sched, ck;
if (fs.existsSync(ckJson)) {
  ck = JSON.parse(fs.readFileSync(ckJson, 'utf8'));
  sched = JSON.parse(fs.readFileSync(path.join(dir, 'schedule.json'), 'utf8'));
  state.cells.set(fs.readFileSync(path.join(dir, 'checkpoint.cells')));
  lastChange.set(new Float64Array(new Uint8Array(fs.readFileSync(path.join(dir, 'checkpoint.last'))).buffer));
  rs = ck.rng; state.tau = ck.tau; state.steps = ck.steps;
  // drop series rows written after the checkpoint (they will be written again)
  const csvFile = path.join(dir, 'series.csv');
  const lines = fs.readFileSync(csvFile, 'utf8').split(/\n/).filter(l => l);
  const keep = lines.filter((l, i) => i === 0 || +l.split(',')[0] < ck.nextSample - CONFIG.sample / 2);
  fs.writeFileSync(csvFile, keep.join(String.fromCharCode(10)) + String.fromCharCode(10));
  console.log(`seed ${seed}: resuming at tau ${ck.tau.toFixed(2)}`);
} else {
  const gridSeed = CONFIG.initSeeds && CONFIG.initSeeds[seed] != null ? CONFIG.initSeeds[seed] : seed;
  // a run started from a given app seed also draws its steps from that seed, like the app's Reset
  rs = CONFIG.init === 'rust' && gridSeed !== seed ? gridSeed | 0 : (seed * 0x9E3779B1) | 0;
  // duration in tau: a path segment lasts a whole number of steps; a timed one is base +/- jitter
  // a path segment lasts whole steps (with "jitter": a fraction, steps * (1 +/- jitter), rounded, at least 1);
  // a timed segment lasts base +/- jitter tau
  const dur = CONFIG.segments.map(s => s.steps ? (s.jitter ? Math.max(1, Math.round(s.steps * (1 + (2 * rng() - 1) * s.jitter))) : s.steps) * CONFIG.alpha : s.base + (2 * rng() - 1) * s.jitter);
  const ends = []; dur.reduce((a, d) => (ends.push(a + d), a + d), 0);
  sched = { seed, gridSeed: CONFIG.init === 'rust' ? gridSeed : null, config: CONFIG, durations: dur, ends };
  if (CONFIG.init === 'rust') rustInitGrid(state.cells, CONFIG.density, gridSeed);   // the Rust simulator's start grid for this seed
  else for (let i = 0; i < NN; i++) { const q = rng(); state.cells[i] = q < CONFIG.density ? 1 + Math.floor(q / CONFIG.density * 3) : 0; }
  // optional: start with only A and B (every C becomes A or B with equal chance), for the A/B field line
  if (CONFIG.initAB) for (let i = 0; i < NN; i++) if (state.cells[i] === 3) state.cells[i] = rng() < 0.5 ? 1 : 2;
  // optional: a droplet test - every live cell inside a centred disc of radius initDisc.r is
  // initDisc.inside (species 1-3), every live cell outside is initDisc.outside
  if (CONFIG.initDisc) {
    const { r, inside, outside } = CONFIG.initDisc, c0 = (N - 1) / 2;
    for (let y = 0; y < N; y++) for (let x = 0; x < N; x++) {
      const i = y * N + x;
      if (state.cells[i]) state.cells[i] = (x - c0) ** 2 + (y - c0) ** 2 <= r * r ? inside : outside;
    }
  }
  state.tau = 0; state.steps = 0;
  ck = { tau: 0, steps: 0, seg: 0, nextSnap: null, nextSample: 0 };
  fs.writeFileSync(path.join(dir, 'series.csv'), 'tau,segment,wA,wB,wC,empty,A,B,C,O,P,G,frozen\n');
}
if (finalTau !== null) {   // set the last segment's length (e.g. to extend a finished run)
  const k = sched.durations.length - 1;
  sched.durations[k] = finalTau;
  sched.ends[k] = (k ? sched.ends[k - 1] : 0) + finalTau;
}
atomic(path.join(dir, 'schedule.json'), JSON.stringify(sched, null, 1));
state.fresh.fill(0);

const segOf = tau => { let k = 0; while (k < sched.ends.length - 1 && tau >= sched.ends[k] - 1e-6) k++; return k; };   // tolerance: path segments end on exact step multiples
const lastSeg = sched.ends.length - 1, lastStart = lastSeg ? sched.ends[lastSeg - 1] : 0;
if (ck.nextSnap === null) ck.nextSnap = lastStart;   // first snapshot at the start of the last segment
const series = fs.openSync(path.join(dir, 'series.csv'), 'a');

function sampleRow() {
  const c = new Array(7).fill(0); let live = 0, fz = 0;
  for (let i = 0; i < NN; i++) { const v = state.cells[i]; c[v]++; if (v) { live++; if (state.tau - lastChange[i] > CONFIG.frozenAfter) fz++; } }
  const w = state.w;
  fs.writeSync(series, `${state.tau.toFixed(2)},${segOf(state.tau)},${w[1].toFixed(4)},${w[2].toFixed(4)},${w[3].toFixed(4)},${c.join(',')},${live ? (fz / live).toFixed(4) : 0}\n`);
  if (stopAG && c[2] + c[3] + c[4] + c[5] === 0) { snapshot('_onlyAG'); checkpoint(segOf(state.tau)); fs.closeSync(series); console.log(`seed ${seed}: only A and G left at step ${state.steps}, tau ${state.tau.toFixed(2)}`); process.exit(0); }
}
function snapshot(tag) {
  writePng(path.join(dir, `snap_tau${String(Math.round(state.tau)).padStart(6, '0')}${tag}.png`), state.cells, N);
}
function checkpoint(seg) {
  fs.writeFileSync(path.join(dir, 'checkpoint.cells.tmp'), state.cells);
  fs.writeFileSync(path.join(dir, 'checkpoint.last.tmp'), new Uint8Array(lastChange.buffer));
  fs.renameSync(path.join(dir, 'checkpoint.cells.tmp'), path.join(dir, 'checkpoint.cells'));
  fs.renameSync(path.join(dir, 'checkpoint.last.tmp'), path.join(dir, 'checkpoint.last'));
  atomic(ckJson, JSON.stringify({ tau: state.tau, steps: state.steps, rng: rs, seg, nextSnap: ck.nextSnap, nextSample: ck.nextSample }));
}

// ---- run ----
const tEnd = sched.ends[lastSeg];
const prev = new Uint8Array(NN);
const t0 = Date.now();
let seg = segOf(state.tau);
setWeights(sched.config.segments[seg].w);
if (state.tau === 0) { sampleRow(); ck.nextSample = CONFIG.sample; snapshot('_start'); }
const stepSnap = () => writePng(path.join(dir, `snap_step${String(state.steps).padStart(6, '0')}.png`), state.cells, N);
if (snapSteps && state.steps === 0 && snapSteps.has(0)) stepSnap();
while (state.tau < tEnd - 1e-9) {
  prev.set(state.cells);
  step();
  const cur = state.cells;
  for (let i = 0; i < NN; i++) if (cur[i] !== prev[i]) lastChange[i] = state.tau;
  if (snapSteps && snapSteps.has(state.steps)) stepSnap();
  if (state.steps >= lastSnapStep) { fs.closeSync(series); console.log(`seed ${seed}: stopped after step ${state.steps} (last listed frame)`); process.exit(0); }
  if (state.tau >= ck.nextSample - 1e-9) { sampleRow(); ck.nextSample += CONFIG.sample; }
  const k = segOf(state.tau);
  if (k !== seg) {               // segment boundary: snapshot the end of the old one, switch weights
    snapshot(`_end_seg${seg + 1}`);
    seg = k; setWeights(sched.config.segments[seg].w);
    checkpoint(seg);
  }
  if (seg === lastSeg && state.tau >= ck.nextSnap - 1e-9) {
    snapshot('');
    ck.nextSnap += CONFIG.snapEvery;
    checkpoint(seg);
    const el = (Date.now() - t0) / 1000;
    console.log(`seed ${seed}: tau ${state.tau.toFixed(0)} / ${tEnd.toFixed(0)}  (${el.toFixed(0)} s)`);
    if (state.tau >= stopAt) { fs.closeSync(series); console.log('stopped (--stop-at)'); process.exit(0); }
  }
}
snapshot('_final');
checkpoint(seg);
fs.closeSync(series);
console.log(`seed ${seed}: done at tau ${state.tau.toFixed(2)} in ${((Date.now() - t0) / 1000).toFixed(0)} s`);
