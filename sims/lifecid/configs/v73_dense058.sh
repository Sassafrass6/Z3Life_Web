#!/bin/sh
# TriLife v7.3 (decay 0) at alpha = 0.58: dense triangle (100 divisions, 5151 points), 2 seeds, L = 256.
# Same stop rules as the v7.3 alpha scan: no cell differs between states 100 steps apart (--settle-frac 0),
# true freezing, or a monoculture; otherwise the 4000-step cap (tau = 2320). Final frame: LZ77, ctx4,
# ctx12, isolated blocks. Rerun later with more seeds to refine.
set -e
BIN=${BIN:-./target/release/lifecid.exe}
OUT=${OUT:-runs/v73/dense058.jsonl}
mkdir -p runs/v73
$BIN v5sweep --rule v7.3 --triangle 100 --alphas 0.58 --seeds 2 --l 256 --tau-max 2319.999999 \
  --snaps 0 --late-snaps 0 --bins 30 --est lz77,ctx4,ctx12 --no-shuffle \
  --settle-window 100 --settle-frac 0 --stop-mono --out "$OUT"
