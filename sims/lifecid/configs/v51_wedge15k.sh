#!/bin/sh
# TriLife v5.1, alpha = 0.59: interior gas wedge around w ~ (0.19, 0.50, 0.31), where up to a fifth of the
# runs crystallise only after 3000 steps. Same points as the many-seed run (runs/v51/wedge_pts.txt),
# seeds 2..33 again with the cap raised to 15000 steps (tau = 8850); same stop rule.
set -e
BIN=${BIN:-./target/release/lifecid.exe}
OUT=${OUT:-runs/v51/wedge15k.jsonl}
$BIN v5sweep --rule v5.1 --weights-file runs/v51/wedge_pts.txt --alphas 0.59 --seeds 2..34 --l 256 --tau-max 8850 \
  --snaps 0 --late-snaps 0 --bins 30 --est lz77,ctx4,ctx12 --no-shuffle \
  --settle-window 100 --settle-frac 0.1 --out "$OUT"
