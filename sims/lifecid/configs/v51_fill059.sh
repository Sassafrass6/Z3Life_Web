#!/bin/sh
# TriLife v5.1, alpha = 0.59: fill-in of the emergent boundaries of the dense map (analysis/v51_edges.py):
# 400-division triangle points within L1 distance 0.02 of an emergent boundary pair (runs/v51/fill_pts.txt),
# 2 seeds, L = 256, same stop rule as configs/v51_dense059.sh.
set -e
BIN=${BIN:-./target/release/lifecid.exe}
OUT=${OUT:-runs/v51/fill059.jsonl}
$BIN v5sweep --rule v5.1 --weights-file runs/v51/fill_pts.txt --alphas 0.59 --seeds 2 --l 256 --tau-max 3540 \
  --snaps 0 --late-snaps 0 --bins 30 --est lz77,ctx4,ctx12 --no-shuffle \
  --settle-window 100 --settle-frac 0.1 --out "$OUT"
