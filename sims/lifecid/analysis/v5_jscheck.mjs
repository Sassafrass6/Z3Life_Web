// Runs the browser app's own rule code (TriLife/main.js, variant V5) headless under node, with DOM
// stubs, and prints mean type densities at checkpoints over many random starts. Used to check the
// lifecid v5 port statistically (lifecid v5trace prints the same table).
//
//   node analysis/v5_jscheck.mjs <main.js> <L> <alpha> <wA,wB,wC> <seeds> <tau_max> <n_checkpoints> [variant: 7 = v5, 8 = v5.1]
import fs from 'node:fs';
import vm from 'node:vm';

const [file, L, alpha, w, seeds, tauMax, nck, variant = '7'] = process.argv.slice(2);
const src = fs.readFileSync(file, 'utf8');

const values = { prodLo: '1', prodHi: '4', prodKill: '2', size: String(L) };
function element(id) {
  const ctx2d = new Proxy({}, {
    get: (_, k) => k === 'createImageData' ? (w, h) => ({ data: new Uint8ClampedArray(w * h * 4) }) : () => {},
  });
  return new Proxy({ textContent: '', width: 0, height: 0 }, {
    get(t, k) {
      if (k in t) return t[k];
      if (k === 'value') return values[id] ?? '0';
      if (k === 'checked') return false;
      if (k === 'getContext') return () => ctx2d;
      if (k === 'classList') return { toggle() {}, add() {}, remove() {} };
      return () => {};
    },
    set(t, k, v) { t[k] = v; return true; },
  });
}
const sandbox = {
  document: { getElementById: element, body: element('body') },
  requestAnimationFrame: () => {},
  Event: class { constructor(t) { this.type = t; } },
  Math, console,
};
vm.createContext(sandbox);
vm.runInContext(src + '\n;globalThis.__v5 = { state, step, resize, randomize, setWeights };', sandbox);
const { state, step, resize, randomize, setWeights } = sandbox.__v5;

const n = +L;
resize(n);
state.variant = +variant;    // 7 = V5, 8 = V5.1, 9 = V5.2, 20 = V7.3
state.prodBirth = false; state.prodLo = 1; state.prodHi = 4; state.prodKill = 2;
state.density = 0.4;
state.decay = 0;              // v7.x: decay off (sweeps run at delta = 0)
state.alpha = +alpha;
setWeights(w.split(',').map(Number));
const nsteps = Math.ceil(+tauMax / +alpha);
const cks = [];
for (let k = 1; k <= +nck; k++) cks.push(Math.round(nsteps * k / +nck));
const sums = cks.map(() => new Float64Array(7)), sq = cks.map(() => new Float64Array(7));
for (let s = 0; s < +seeds; s++) {
  randomize();
  let ci = 0;
  for (let t = 1; t <= nsteps; t++) {
    step();
    if (t === cks[ci]) {
      const c = new Float64Array(7);
      for (const v of state.cells) c[v]++;
      for (let q = 0; q < 7; q++) { const d = c[q] / (n * n); sums[ci][q] += d; sq[ci][q] += d * d; }
      ci++;
    }
  }
}
const out = cks.map((t, i) => ({
  step: t,
  mean: Array.from(sums[i], v => v / +seeds),
  se: Array.from(sq[i], (v, q) => Math.sqrt(Math.max(0, v / +seeds - (sums[i][q] / +seeds) ** 2) / +seeds)),
}));
console.log(JSON.stringify(out));
