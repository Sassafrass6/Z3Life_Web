'use strict';
// v8 symmetry lab: the switch table, presets, symmetry indicator and the
// "Rotate everything" button. The rules themselves are in main.js (proposeLab,
// computeProductFlags, inheritSpecies), which read state.lab every step.

const LAB_LABELS = {
  parent: 'Product is a parent',
  pincer: 'Attack',
  liquid: 'Liquid product',
  cannibal: 'Cannibalism',
  decay: 'Decay',
};
const LAB_TIPS = {
  parent: "The family's product counts as its parent in births (off: it counts toward the 3 live neighbours but never votes)",
  pincer: 'How the family attacks the next species: count = 3+ of its originals around the victim, or two on opposite sides (pincer)',
  liquid: "The product survives only on 2–3 parent-or-own neighbours where the family's weight is above 1/3",
  cannibal: "An original next to a surviving product of its own family becomes that product, with probability ramp(own weight)",
  decay: 'The original dies at δ × (1 − ramp(own weight)) each time it updates',
};
const FAM_CLASS = ['fa', 'fb', 'fc'];

const labBody = document.getElementById('labBody');
const labStatus = document.getElementById('labStatus');
const labInputs = {};   // row -> [3 inputs or buttons]

for (const row of LAB_ROWS) {
  const tr = document.createElement('tr');
  tr.id = 'labRow-' + row;
  const th = document.createElement('td');
  th.textContent = LAB_LABELS[row];
  th.title = LAB_TIPS[row];
  tr.appendChild(th);
  labInputs[row] = [];
  for (let f = 0; f < 3; f++) {
    const td = document.createElement('td');
    td.className = FAM_CLASS[f];
    let ctl;
    if (row === 'pincer') {
      ctl = document.createElement('button');
      ctl.type = 'button';
      ctl.addEventListener('click', () => { state.lab.pincer[f] = !state.lab.pincer[f]; labSync(); });
    } else {
      ctl = document.createElement('input');
      ctl.type = 'checkbox';
      ctl.addEventListener('change', () => { state.lab[row][f] = ctl.checked; labSync(); });
    }
    ctl.title = LAB_TIPS[row];
    td.appendChild(ctl);
    tr.appendChild(td);
    labInputs[row].push(ctl);
  }
  labBody.appendChild(tr);
}

// Push state.lab into the controls and update the symmetry indicator and decay slider.
function labSync() {
  const broken = [];
  for (const row of LAB_ROWS) {
    const v = state.lab[row];
    labInputs[row].forEach((ctl, f) => {
      if (row === 'pincer') {
        ctl.textContent = v[f] ? 'pincer' : 'count';
        ctl.classList.toggle('on', v[f]);
      } else ctl.checked = v[f];
    });
    const sym = v[0] === v[1] && v[1] === v[2];
    document.getElementById('labRow-' + row).classList.toggle('broken', !sym);
    if (!sym) broken.push(LAB_LABELS[row].toLowerCase());
  }
  labStatus.textContent = broken.length ? 'Broken: ' + broken.join(', ') : 'Symmetric';
  labStatus.classList.toggle('sym', !broken.length);
  if (isLab(state.variant)) document.body.classList.toggle('v53-mode', hasDecay(state.variant));
}

function labApply(table) { state.lab = labCopy(table); labSync(); }
document.getElementById('labCore').addEventListener('click', () => labApply(LAB_PRESETS.core));
document.getElementById('labV73').addEventListener('click', () => labApply(LAB_PRESETS.v73));
document.getElementById('labV74').addEventListener('click', () => labApply(LAB_PRESETS.v74));
document.getElementById('labOneBreak').addEventListener('click', () => {
  const [row, f, val] = document.getElementById('labBreak').value.split(',');
  const t = labCopy(LAB_PRESETS.core);
  t[row][+f] = val === '1';
  labApply(t);
});

// Rotate everything: the same game with the families renamed A->B->C->A
// (G->P->O->G). Switches move one column right, the weights follow, and every
// cell and the density history are relabelled.
const LAB_SIGMA = [EMPTY, B, C, A, G, O, P];   // indexed by old value: O->G, P->O, G->P
document.getElementById('labRotate').addEventListener('click', () => {
  for (const row of LAB_ROWS) { const v = state.lab[row]; state.lab[row] = [v[2], v[0], v[1]]; }
  const [a, b, c] = state.pick;
  setWeights([c, a, b]);
  const cells = state.cells;
  for (let i = 0; i < cells.length; i++) cells[i] = LAB_SIGMA[cells[i]];
  state.fresh.fill(0);
  // samples: [tau, dA, dB, dC, dLive, dG, dO, dP]
  for (const s of samples) {
    const [t, dA, dB, dC, dL, dG, dO, dP] = s;
    s[1] = dC; s[2] = dA; s[3] = dB; s[5] = dO; s[6] = dP; s[7] = dG;
  }
  labSync();
  render();
});

document.getElementById('variant').addEventListener('change', labSync);
labSync();
