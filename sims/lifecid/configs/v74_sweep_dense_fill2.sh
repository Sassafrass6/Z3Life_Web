#!/bin/sh
# Two more alphas near 1 for the dense whole-triangle map (user, 2026-12-04): 0.990 and 0.995.
# Settings identical to configs/v74_sweep_dense_crit.sh (231 points, 8 seeds, L 256, cap 25000 steps, tau = 25000 alpha);
# appends to the same jsonl so analysis/densecrit_map.py picks it up.
set -e
BIN=${BIN:-./target/release/lifecid.exe}
OUT=${OUT:-runs/v74/sweep_dense_crit.jsonl}
SER=${SER:-D:/TriLife/runs/v74/sweep_dense_fill2_series.bin}
for a in 0.990 0.995; do
  tau=$(python -c "print(25000*$a - 1e-6)")
  $BIN v5sweep --rule v7.4 --triangle 20 --seeds 8 --l 256 --alphas $a --tau-max $tau --late-from 0.9 \
    --settle-window 100 --settle-frac 0 --stop-mono --out "$OUT" --series-out "$SER" 2>&1 | tail -1
done
