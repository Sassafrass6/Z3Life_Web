#!/bin/sh
# TriLife v7.3 (decay 0), alpha = 0.58: seeds 2..17 at the 2673 dense-map points not in the 16-seed rerun
# (runs/v73/fill_pts.txt: both original seeds halted before 4000 steps), so every dense point has 18 seeds.
# Same settings as stage 1 of the rerun (cap 25000, loose stop rule); anything still moving at 25000 then goes
# through stages 2 and 3 with analysis/v73_stage.py as before.
set -e
BIN=${BIN:-./target-dev/release/lifecid.exe}
OUT=${OUT:-runs/v73/fill_s1.jsonl}
$BIN v5sweep --rule v7.3 --weights-file runs/v73/fill_pts.txt --alphas 0.58 --seeds 2..18 --l 256 \
  --tau-max 14499.999999 --snaps 0 --late-snaps 0 --bins 40 --est lz77,ctx4,ctx12 \
  --settle-window 100 --settle-frac 0.001 --stop-mono --out "$OUT"
