#!/bin/sh
# TriLife v7.3 (decay 0), alpha = 0.58: rerun to a 25000-step cap (tau = 14500) every dense-map run that was
# still moving at the 4000-step cap (runs/v73/cap_pts_s{0,1}.txt, one list per seed). Same seeds and noise,
# so each run repeats its first 4000 steps exactly. Same stop rules and final-frame measurements as dense058.
set -e
BIN=${BIN:-./target/release/lifecid.exe}
OUT=${OUT:-runs/v73/dense058_25k.jsonl}
for s in 0 1; do
  $BIN v5sweep --rule v7.3 --weights-file runs/v73/cap_pts_s$s.txt --alphas 0.58 --seeds $s..$((s+1)) --l 256 \
    --tau-max 14499.999999 --snaps 0 --late-snaps 0 --bins 30 --est lz77,ctx4,ctx12 --no-shuffle \
    --settle-window 100 --settle-frac 0 --stop-mono --out "$OUT"
done
