#!/bin/sh
# TriLife v7.3 (decay 0), alpha = 0.58: the dense-map runs still moving at 25000 steps under the strict stop rule
# (runs/v73/moving25k_pts_s{0,1}.txt), rerun to the same 25000-step cap with a looser stop rule: a run stops once
# at most 0.1% of its cells (65 of 65536) differ between states 100 steps apart. This catches lattices that are
# frozen except for a few flickering cells. Freezing and the monoculture stop are unchanged.
set -e
BIN=${BIN:-./target/release/lifecid.exe}
OUT=${OUT:-runs/v73/dense058_loose.jsonl}
for s in 0 1; do
  $BIN v5sweep --rule v7.3 --weights-file runs/v73/moving25k_pts_s$s.txt --alphas 0.58 --seeds $s..$((s+1)) --l 256 \
    --tau-max 14499.999999 --snaps 0 --late-snaps 0 --bins 30 --est lz77,ctx4,ctx12 --no-shuffle \
    --settle-window 100 --settle-frac 0.001 --stop-mono --out "$OUT"
done
