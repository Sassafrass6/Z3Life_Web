'use strict';
// Weight path: record the triangle weights step by step, or play a list back.
// The list is plain text, one line per stretch of steps:  <steps> <wA> <wB> <wC>
// Steps count from Reset (state.steps). main.js calls state.onStep() before every step.

const pathText = document.getElementById('pathText');
const pathStatus = document.getElementById('pathStatus');
let pathMode = 'off';
let pathRows = [];   // [[steps, wA, wB, wC], ...]

const fmtW = w => w.map(x => x.toFixed(4)).join(' ');
function pathToText(rows) {
  return rows.map(([n, a, b, c]) => `${String(n).padStart(4)}  ${fmtW([a, b, c])}`).join('\n');
}
// Parse the text box. Lines starting with # are comments. Returns rows, or throws.
function parsePath(text) {
  const rows = [];
  text.split('\n').forEach((line, k) => {
    const t = line.replace(/#.*/, '').trim();
    if (!t) return;
    const v = t.split(/[\s,;]+/).map(Number);
    if (v.length !== 4 || v.some(x => !isFinite(x)) || v[0] < 1 || !Number.isInteger(v[0]) || v.slice(1).some(x => x < 0))
      throw new Error(`line ${k + 1}: expected "steps wA wB wC" (whole number of steps, weights >= 0)`);
    const s = v[1] + v[2] + v[3];
    if (s <= 0) throw new Error(`line ${k + 1}: weights are all 0`);
    rows.push([v[0], v[1] / s, v[2] / s, v[3] / s]);
  });
  return rows;
}
const totalSteps = rows => rows.reduce((a, r) => a + r[0], 0);
// Weights for step k (0-based), or null past the end of the list
function weightsAt(rows, k) {
  for (const r of rows) { if (k < r[0]) return r.slice(1); k -= r[0]; }
  return null;
}

function showStatus(msg, ok = true) {
  pathStatus.textContent = msg;
  pathStatus.classList.toggle('sym', ok);
  pathStatus.style.color = ok ? '' : '#c0392b';
}
function refreshStatus() {
  const sd = state.seedInUse !== null ? `Seed ${state.seedInUse}. ` : '';
  if (pathMode === 'record') showStatus(`${sd}Recording: ${pathRows.length} line(s), ${totalSteps(pathRows)} step(s)`);
  else if (pathMode === 'follow') {
    const n = totalSteps(pathRows), k = state.steps;
    showStatus(sd + (k < n ? `Following: step ${k} of ${n}` : `Path finished at step ${n}; weights stay where they are`));
  } else {
    try { const r = parsePath(pathText.value); showStatus(sd + (r.length ? `${r.length} line(s), ${totalSteps(r)} step(s)` : '')); }
    catch (e) { showStatus(e.message, false); }
  }
}

state.onStep = () => {
  if (pathMode === 'record') {
    const w = [state.pick[0], state.pick[1], state.pick[2]];
    const last = pathRows[pathRows.length - 1];
    if (last && fmtW(last.slice(1)) === fmtW(w)) last[0]++;
    else pathRows.push([1, ...w]);
    pathText.value = pathToText(pathRows);
    pathText.scrollTop = pathText.scrollHeight;
    refreshStatus();
  } else if (pathMode === 'follow') {
    const w = weightsAt(pathRows, state.steps);
    if (w) setWeights(w);
    refreshStatus();
  }
};

function setMode(mode) {
  if (mode === 'follow') {
    try { pathRows = parsePath(pathText.value); }
    catch (e) { showStatus(e.message, false); document.querySelector('input[name=pathMode][value=off]').checked = true; pathMode = 'off'; return; }
    if (!pathRows.length) { showStatus('The list is empty', false); document.querySelector('input[name=pathMode][value=off]').checked = true; pathMode = 'off'; return; }
    const w = weightsAt(pathRows, state.steps);   // show the first weights straight away
    if (w) setWeights(w);
  } else if (mode === 'record') {
    try { pathRows = parsePath(pathText.value); } catch (e) { pathRows = []; }   // keep appending to a valid list
  }
  pathMode = mode;
  pathText.readOnly = mode !== 'off';
  refreshStatus();
}
document.querySelectorAll('input[name=pathMode]').forEach(r => r.addEventListener('change', () => setMode(r.value)));
pathText.addEventListener('input', refreshStatus);
document.getElementById('reset').addEventListener('click', refreshStatus);
document.getElementById('pathClear').addEventListener('click', () => { pathRows = []; pathText.value = ''; refreshStatus(); });
document.getElementById('pathSave').addEventListener('click', () => {
  let rows;
  try { rows = pathMode === 'off' ? parsePath(pathText.value) : pathRows; } catch (e) { showStatus(e.message, false); return; }
  const json = '{\n' + (state.seedInUse !== null ? '  "seed": ' + state.seedInUse + ',\n' : '') + '  "path": [\n' + rows.map(r => '    [' + r[0] + ', ' + r.slice(1).map(x => +x.toFixed(6)).join(', ') + ']').join(',\n') + '\n  ]\n}\n';
  const a = document.createElement('a');
  a.href = URL.createObjectURL(new Blob([json], { type: 'application/json' }));
  a.download = 'path.json';
  a.click();
  URL.revokeObjectURL(a.href);
});
refreshStatus();
