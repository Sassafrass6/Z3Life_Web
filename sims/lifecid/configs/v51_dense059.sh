#!/bin/sh
# TriLife v5.1 at alpha = 0.59: dense triangle (100 divisions, 5151 points), 2 seeds, L = 256.
# A run stops when <= 10% of its cells differ between states 100 steps apart ("settled"), on true
# freezing, or at the 6000-step cap (tau = 3540). Final frame: LZ77, ctx4, ctx12, isolated blocks.
set -e
BIN=${BIN:-./target/release/lifecid.exe}
OUT=${OUT:-runs/v51/dense059.jsonl}
mkdir -p runs/v51
$BIN v5sweep --rule v5.1 --triangle 100 --alphas 0.59 --seeds 2 --l 256 --tau-max 3540 \
  --snaps 0 --late-snaps 0 --bins 30 --est lz77,ctx4,ctx12 --no-shuffle \
  --settle-window 100 --settle-frac 0.1 --out "$OUT"
