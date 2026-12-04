#!/bin/sh
# TriLife v7.3 (decay 0), alpha = 0.58: cut across the A-gas / C+O boundary at w_B = 0.55, w_A = 0.25 ... 0.35
# (step 0.0025, plus 0.299, 0.2995, 0.3005, 0.301 around the vote line w_A = 2 w_C at w_A = 0.30); 64 seeds, L = 256,
# cap 25000 steps, loose stop rule. C+O clusters tracked every 20 steps: per-check counts of clusters, cells and the
# largest cluster (the fragment population as the gas eats the crystal), plus lineages of >= 30 cells.
set -e
# on hold while runs/HOLD_cut exists (delete it to run the cut)
[ -f runs/HOLD_cut ] && { echo "cut on hold (runs/HOLD_cut), not run"; exit 0; }
BIN=${BIN:-./target-dev/release/lifecid.exe}
OUT=${OUT:-runs/v73/cut_AC.jsonl}
$BIN v5sweep --rule v7.3 --weights-file runs/v73/cut_AC_pts.txt --alphas 0.58 --seeds 64 --l 256 \
  --tau-max 14499.999999 --snaps 0 --late-snaps 0 --bins 40 --est lz77,ctx4,ctx12 \
  --settle-window 100 --settle-frac 0.001 --stop-mono --track C --track-every 20 --out "$OUT"
