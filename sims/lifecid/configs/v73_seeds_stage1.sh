#!/bin/sh
# TriLife v7.3 (decay 0), alpha = 0.58: 16 new seeds (2..17) at the 2478 dense-map points where a seed was still
# moving at the 4000-step cap (runs/v73/raised_pts.txt). Stage 1 of an adaptive run: cap 25000 steps, loose stop
# rule (stop once at most 0.1% of cells differ between states 100 steps apart), freezing and monoculture stops.
# Runs still moving go on to stage 2 (80000) unless they are a stationary liquid; see analysis/v73_stage.py.
set -e
BIN=${BIN:-./target/release/lifecid.exe}
OUT=${OUT:-runs/v73/seeds_s1.jsonl}
$BIN v5sweep --rule v7.3 --weights-file runs/v73/raised_pts.txt --alphas 0.58 --seeds 2..18 --l 256 \
  --tau-max 14499.999999 --snaps 0 --late-snaps 0 --bins 40 --est lz77,ctx4,ctx12 \
  --settle-window 100 --settle-frac 0.001 --stop-mono --out "$OUT"
