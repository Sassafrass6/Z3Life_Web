#!/bin/sh
# TriLife v5.1, alpha = 0.59: many more seeds where the final colour varies between seeds.
# Points: runs/v51/var_pts.txt (551 points; seed sd of the final mean colour averaged within 2 coarse
# steps > 8, or the point's own > 14; from the dense + fill runs). Seeds 2..33 (0 and 1 are in the
# dense/fill runs), L = 256, same stop rule, cap 8000 steps (tau = 4720).
set -e
BIN=${BIN:-./target/release/lifecid.exe}
OUT=${OUT:-runs/v51/var059.jsonl}
$BIN v5sweep --rule v5.1 --weights-file runs/v51/var_pts.txt --alphas 0.59 --seeds 2..34 --l 256 --tau-max 4720 \
  --snaps 0 --late-snaps 0 --bins 30 --est lz77,ctx4,ctx12 --no-shuffle \
  --settle-window 100 --settle-frac 0.1 --out "$OUT"
